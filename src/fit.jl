function _apply_lsqfit_weight!(values::AbstractVector, sigma, factor, operator, scratch)
    if sigma !== nothing
        @inbounds for i in eachindex(values, sigma)
            values[i] /= sigma[i]
        end
    elseif factor !== nothing
        copyto!(values, _whiten_with_factor(factor, values))
    elseif operator !== nothing
        _whiten_with_operator!(scratch, operator, values)
        copyto!(values, scratch)
    end
    return values
end

function _apply_lsqfit_weight!(values::AbstractMatrix, sigma, factor, operator, scratch)
    if sigma !== nothing
        @inbounds for j in axes(values, 2), i in axes(values, 1)
            values[i, j] /= sigma[i]
        end
    elseif factor !== nothing
        copyto!(values, _whiten_with_factor(factor, values))
    elseif operator !== nothing
        _whiten_with_operator!(scratch, operator, values)
        copyto!(values, scratch)
    end
    return values
end

function _fit_with_lsqfit(problem::FitProblem, options::FitOptions)
    free_p0 = _free_p0(problem)
    # Translate our controls once for every allocating/in-place solver path.
    solver_kwargs = (; maxIter=options.maxiters, x_tol=options.tol, g_tol=options.tol)
    sigma = problem.sigma_y
    factor = problem.cov_y === nothing ? nothing : _stable_cholesky(problem.cov_y)
    operator = problem.whitening
    weighted_y = sigma !== nothing ? problem.y ./ sigma :
                 factor !== nothing ? _whiten_with_factor(factor, problem.y) :
                 operator !== nothing ? _whiten_with_operator(operator, problem.y) : problem.y
    model_whitening_scratch = operator === nothing ? nothing : similar(problem.y)

    fit_result = if problem.model isa _InPlaceModel
        weighted_model! = function (out, x, q)
            problem.model(out, x, _expand_free_parameters(problem, q))
            _apply_lsqfit_weight!(out, sigma, factor, operator, model_whitening_scratch)
            return nothing
        end

        if problem.jacobian === nothing
            LsqFit.curve_fit(weighted_model!, problem.x, weighted_y, free_p0;
                inplace=true, solver_kwargs...)
        else
            free_idx = _free_indices(problem)
            full_jacobian = length(free_idx) == length(problem.p0) ? nothing :
                            Matrix{Float64}(undef, length(problem.x), length(problem.p0))
            jacobian_whitening_scratch = operator === nothing ? nothing :
                                         Matrix{Float64}(undef, length(problem.x), length(free_idx))
            weighted_jacobian! = function (out, x, q)
                params = _expand_free_parameters(problem, q)
                if full_jacobian === nothing
                    problem.jacobian(out, x, params)
                else
                    problem.jacobian(full_jacobian, x, params)
                    copyto!(out, view(full_jacobian, :, free_idx))
                end
                _apply_lsqfit_weight!(out, sigma, factor, operator, jacobian_whitening_scratch)
                return nothing
            end
            LsqFit.curve_fit(
                weighted_model!,
                weighted_jacobian!,
                problem.x,
                weighted_y,
                free_p0;
                inplace=true,
                solver_kwargs...,
            )
        end
    else
        weighted_model = (x, q) -> begin
            values = problem.model(x, _expand_free_parameters(problem, q))
            sigma !== nothing && return values ./ sigma
            factor !== nothing && return _whiten_with_factor(factor, values)
            operator !== nothing && return _whiten_with_operator(operator, values)
            return values
        end
        weighted_jacobian = problem.jacobian === nothing ? nothing : (x, q) -> begin
            full = problem.jacobian(x, _expand_free_parameters(problem, q))
            values = _free_jacobian_from_full(problem, full)
            sigma !== nothing && return values ./ reshape(sigma, :, 1)
            factor !== nothing && return _whiten_with_factor(factor, values)
            operator !== nothing && return _whiten_with_operator(operator, values)
            return values
        end

        if weighted_jacobian === nothing
            LsqFit.curve_fit(weighted_model, problem.x, weighted_y, free_p0; solver_kwargs...)
        else
            LsqFit.curve_fit(weighted_model, weighted_jacobian, problem.x, weighted_y, free_p0;
                solver_kwargs...)
        end
    end
    params = _expand_free_parameters(problem, LsqFit.coef(fit_result))

    converged = LsqFit.isconverged(fit_result)
    iterations = hasproperty(fit_result, :iterations) ?
                 Int(getproperty(fit_result, :iterations)) : missing
    message = converged ? "Converged with LsqFit" :
              "LsqFit did not converge (check tolerances and iteration limit)"

    # LsqFit stores the weighted model Jacobian. ScientificFitting stores residual
    # Jacobians, hence the sign flip at result construction.
    return params, converged, iterations, message, Matrix{Float64}(fit_result.jacobian)
end

function _fit_scalar_problem(problem::FitProblem, options::FitOptions; maxiters=options.maxiters)
    if _static_effective_covariance_available(problem)
        cov = _effective_covariance(problem, problem.p0)
        # Finite differences perturb Float64 parameters outside the sparse solve.
        if cov isa SparseMatrixCSC && _derivative_mode(problem) != :finite
            throw(ArgumentError(
                "sparse covariance with the general optimizer requires derivatives=:finite " *
                "or an AD-compatible WhiteningOperator; CHOLMOD cannot propagate dual numbers",
            ))
        end
    end

    cache = _prepare_fit_cache(problem)
    # Keep the model type in the objective: sharing a precompiled AD tag across
    # unseen models can invert the tag order of their nested x derivatives.
    objective = (q, cache) -> _cost_value(cache, _expand_free_parameters(problem, q), options.cost)

    return _minimize_scalar(problem, options, objective, cache; maxiters)
end

function _build_fit_result(
    problem::FitProblem,
    options::FitOptions,
    backend::Symbol,
    params::Vector{Float64},
    converged::Bool,
    iterations::Union{Int, Missing},
    message::String,
    backend_jacobian=nothing,
    solver_result=nothing,
)
    cache = _prepare_fit_cache(problem)
    yhat = _model_values(problem, params)
    residuals = problem.y .- yhat
    weighted_residuals = _weighted_residual(cache, params)
    chi2 = _chi2_cost(cache, params)
    cost_min = Float64(_cost_value(cache, params, options.cost))
    minus2loglik_min = Float64(_gaussian_minus2loglik(cache, params))

    # Priors and correlated constraints act as one Gaussian pseudo-observation
    # per constrained component; they enter ndf, the p-value, and the BIC
    # sample size on the same footing as data points.
    nconstraint_obs = sum((length(c.indices) for c in problem.parameter_constraints); init=0)
    nobs = length(problem.y) + length(problem.parameter_priors) + nconstraint_obs
    npar = length(_free_indices(problem))
    ndf = nobs - npar
    chi2_ndf = ndf > 0 ? chi2 / ndf : NaN
    unweighted = _is_unweighted(problem)
    # Without observation uncertainties chi2 is a residual sum of squares in
    # y units^2; its chi-square tail probability would depend on the unit of y.
    pvalue = ndf > 0 && !unweighted ? ccdf(Chisq(ndf), chi2) : NaN
    # Without observation uncertainties the Gaussian scale sigma was profiled
    # out of minus2loglik_min and counts as one additional estimated parameter.
    npar_lik = npar + (unweighted ? 1 : 0)
    aic = ndf > 0 ? minus2loglik_min + 2.0 * npar_lik : NaN
    bic = ndf > 0 ? minus2loglik_min + log(nobs) * npar_lik : NaN

    Jw = if backend_jacobian === nothing
        _weighted_jacobian(cache, params)
    else
        # backend_jacobian is the weighted model Jacobian (LsqFit convention);
        # negate to the stored residual-Jacobian convention.
        _full_jacobian_from_free(problem, -backend_jacobian, length(weighted_residuals))
    end
    stats = FitStatistics(
        _resolve_cost(problem, options.cost),
        cost_min,
        minus2loglik_min,
        chi2,
        chi2_ndf,
        ndf,
        pvalue,
        aic,
        bic,
    )
    # The chi2/ndf factor applied to the covariance; profiles, contours, and
    # the stationarity check divide by the same value.
    scale = _covariance_scale(problem, options, stats)

    free_idx = _free_indices(problem)
    cov = if isempty(free_idx)
        _embed_free_covariance(problem, zeros(Float64, 0, 0))
    elseif stats.cost == :gaussian_likelihood
        _covariance_from_cost_hessian(cache, params, options.cost)
    else
        _embed_free_covariance(problem, _covariance_from_weighted_jacobian(Jw[:, free_idx], scale))
    end
    stderr = _standard_errors_from_covariance(cov)
    corr = _correlation_from_covariance(cov)

    hessian = if _resolve_cost(problem, options.cost) == :gaussian_likelihood && !isempty(free_idx)
        _derivative_hessian(problem, q -> _cost_value(cache, _expand_free_parameters(problem, q), options.cost), params[free_idx])
    else
        nothing
    end
    diagnostics = _fit_diagnostics(problem, params, cov, converged, ndf; hessian=hessian, gof=chi2)

    # Validate scalar solvers with fresh fit geometry, not only their success flag.
    # The EDM compares against the raw objective, so undo the covariance scaling.
    stationarity = converged && solver_result !== nothing ?
        _stationarity_finding(problem, options, params, cov ./ scale, cost_min,
            q -> _cost_value(cache, _expand_free_parameters(problem, q), options.cost)) : nothing
    _record_stationarity!(diagnostics, stationarity)
    if stationarity !== nothing
        converged = false
        message *= "; " * stationarity.evidence
    end

    return FitResult(
        problem,
        options,
        backend,
        converged,
        iterations,
        message,
        params,
        stderr,
        cov,
        corr,
        yhat,
        residuals,
        weighted_residuals,
        Jw,
        stats,
        diagnostics,
        solver_result,
    )
end

function _build_scalar_result(problem::FitProblem, options, answer)
    params = _expand_free_parameters(problem, answer.params)
    return _build_fit_result(problem, options, answer.backend, params, answer.converged,
                            answer.iterations, answer.message, nothing, answer)
end

"""Prefer the lowest finite cost; convergence status only breaks exact ties.

A converged stop at a worse minimum must not displace a better minimum whose
solver stopped without a formal convergence code: the cost is the fitted
quantity, and a non-converged winner is reported as such instead of being
silently replaced.
"""
function _prefer_fit(candidate, incumbent)
    isfinite(candidate.stats.cost_min) || return false
    incumbent === nothing && return true
    candidate.stats.cost_min != incumbent.stats.cost_min &&
        return candidate.stats.cost_min < incumbent.stats.cost_min
    return candidate.converged && !incumbent.converged
end

"""
    fit(problem::FitProblem; cost=:auto, maxiters=500, tol=nothing,
        scale_covariance=:auto, initial_guesses=nothing, multistart=1,
        solver=nothing) -> FitResult

Fit a validated Gaussian `FitProblem`.

Keyword contracts:
- `cost`: `:auto`, `:chi2`, or `:gaussian_likelihood`. `:auto` selects `:chi2`
  for a static covariance, and the normalized Gaussian `-2 log(L)` cost when
  the effective covariance depends on the parameters (x uncertainties, or
  error components with `mode=:model_relative`).
- `maxiters`: positive solver budget used for every candidate.
- `tol`: positive stopping tolerance; `nothing` selects
  [`default_fit_tolerance`](@ref) for the solver and derivative mode.
- `scale_covariance`: `:auto`, `:never`, or `:always`. `:auto` multiplies the
  parameter covariance by `chi2/ndf`, and only when neither y nor x
  observation uncertainty was supplied; `:never` reports the unscaled
  covariance and `:always` forces the factor. When the factor is required
  for a fit without observation uncertainties but `chi2/ndf` is undefined
  (`ndf <= 0` or `chi2 == 0`), the free-parameter covariance and
  `param_stderr` are `NaN`; a weighted fit under `:always` keeps its unscaled
  covariance instead. Profile intervals and the stationarity check use the
  same scale, so they stay consistent with `param_stderr`. For
  `cost=:gaussian_likelihood` the covariance comes from the cost Hessian:
  `:always` is rejected, and so is `:never` without observation
  uncertainties, where the profiled scale `RSS/n` is part of that Hessian.

Without observation uncertainties (no `sigma_y`, `cov_y`, `sigma_x`, `cov_x`,
`whitening`, or active error component) `stats.chi2` is the residual sum of
squares in units of `y`^2 and `stats.pvalue` is `NaN`.
- `initial_guesses`: additional complete parameter vectors in `p0` order.
  Explicit guesses are always tried; the candidate budget grows to cover them.
- `multistart`: total candidate budget, including `problem.p0` and every
  explicit guess. Values beyond that add generated candidates. Generated
  candidates are deterministic: interval points when finite bounds exist,
  otherwise fixed rescalings of `p0`. No random number generation is involved.
- `solver`: `nothing` keeps the automatic choice: LsqFit exactly when static
  chi-square least squares represents the complete problem, the scalar solver
  otherwise. Pass `OptimizationSolver(algorithm)`, `NativeMinuitSolver()`, or
  one of the shorthands `:lbfgs`, `:ipnewton`, `:nelder_mead` for an explicit
  choice. The same solver and settings are used for multistart and profile
  refits; `result.backend` records what actually solved the fit.

The candidate with the lowest finite cost is returned; convergence status only
breaks exact cost ties. A non-converged winner is returned with
`converged == false` even when another candidate converged at a higher cost —
run `diagnostic_dashboard(result)` before interpreting such a result. If no
candidate produces a finite result, the last model, validation, or solver error
is rethrown.
"""
function fit(
    problem::FitProblem;
    cost::Symbol=:auto,
    maxiters::Int=500,
    tol::Union{Nothing,Real}=nothing,
    scale_covariance=:auto,
    initial_guesses=nothing,
    multistart::Int=1,
    solver=nothing,
)
    solver = _resolve_solver_shorthand(solver)
    scale_covariance isa Symbol || throw(ArgumentError(
        "scale_covariance must be :auto, :always, or :never; the Bool spelling was removed in v0.3",
    ))
    if _resolve_cost(problem, cost) == :gaussian_likelihood
        scale_covariance == :always && throw(ArgumentError(
            "scale_covariance=:always is not available for cost=:gaussian_likelihood: " *
            "the parameter covariance comes from the cost Hessian there, not from " *
            "chi2/ndf scaling of a weighted Jacobian",
        ))
        scale_covariance == :never && _is_unweighted(problem) && throw(ArgumentError(
            "scale_covariance=:never is not available for cost=:gaussian_likelihood " *
            "without observation uncertainties: the profiled likelihood estimates " *
            "sigma^2 = RSS/n, so its Hessian always carries that residual scale and " *
            "no unscaled covariance exists. Use scale_covariance=:auto, or supply " *
            "sigma_y, cov_y, or x uncertainties",
        ))
    end
    options = FitOptions(
        cost=_resolve_cost(problem, cost),
        maxiters=maxiters,
        tol=tol === nothing ? default_fit_tolerance(solver, problem.derivatives) : tol,
        scale_covariance=scale_covariance,
        multistart=multistart,
        solver=solver,
    )

    return _fit_over_candidates(problem, initial_guesses, multistart) do candidate_problem
        if isempty(_free_indices(candidate_problem))
            params = _expand_free_parameters(candidate_problem, Float64[])
            return _build_fit_result(candidate_problem, options, :fixed, params, true, 0, "All parameters fixed", nothing)
        end
        chosen_backend = solver === nothing ?
            _solve_backend(candidate_problem, options.cost) : :optimization
        if chosen_backend == :lsqfit
            params, converged, iterations, message, jacobian = _fit_with_lsqfit(candidate_problem, options)
            return _build_fit_result(candidate_problem, options, :lsqfit, params,
                                     converged, iterations, message, jacobian)
        end
        return _fit_scalar_candidate(candidate_problem, options)
    end
end

"""
    fit_model(model, x, y; p0, kwargs...) -> FitResult

Fit scalar observations `y` measured at `x` with a model satisfying
`model(x, p) -> yhat`. `x`, `y`, and `p0` are copied to finite `Float64`
storage; `length(x)` must equal `length(y)` and the model must return one finite
prediction per observation.

Observation uncertainty: supply at most one of `sigma_y`/`cov_y` and at most
one of `sigma_x`/`cov_x`; y- and x-uncertainties and named `error_components`
may be combined. A `whitening` operator supplies the complete covariance and
excludes every other observation-uncertainty keyword. With no uncertainty,
unweighted least squares is used.

For fits with x uncertainty, `x_derivative=(x, p) -> dy_dx` supplies a
vectorized model derivative with respect to x. This avoids the default
point-by-point AD path and is the preferred route for large datasets.

For large static correlated datasets, `whitening=WhiteningOperator(...)`
supplies the complete covariance through a matrix-free operation. The operator
must accept generic `AbstractVector` inputs and AD element types when the
general optimizer is used.

An optional analytic `jacobian(x, p)` receives the full parameter vector
(fixed values filled in) and returns the `length(x) × length(p0)` matrix
`J[i, j] = ∂ŷᵢ/∂pⱼ`, including columns for fixed parameters; the free columns
are selected internally. Prediction bands evaluate it on their own `x` grid,
so it must accept any coordinate vector.

Set `inplace=true` for `model!(out, x, p)`. The unbounded least-squares backend
uses LsqFit's native in-place model interface; generic optimizer paths preserve
the same contract with a type-correct output buffer. With `inplace=true`, an
analytic Jacobian instead uses `jacobian!(J, x, p)` with the same shape.

Parameter control uses `bounds` (a `(lower, upper)` tuple of vectors with one
entry per parameter, `-Inf`/`Inf` for unbounded sides), `constraints`,
`parameter_priors`, `parameter_constraints`, and `fixed_parameters`; the
accepted forms for the latter four are documented under [`FitProblem`](@ref).
Solver keywords are forwarded to `fit(::FitProblem)` with defaults
`cost=:auto`, `maxiters=500`, `tol=nothing`, `scale_covariance=:auto`,
`initial_guesses=nothing`, `multistart=1`, and `solver=nothing`.
Omitting `tol` selects the solver-specific [`default_fit_tolerance`](@ref).

Use `derivatives=:finite` for models implemented outside Julia or restricted to
ordinary floating-point inputs. The policy also controls covariance, profiles,
and predictions; see [`FitProblem`](@ref) for its numerical assumptions.
With LsqFit/Optimization this changes the default tolerance to `1e-6` to account
for differenced-gradient noise. NativeMinuit retains its native EDM (estimated distance to minimum) stopping
criterion.
An explicitly supplied tolerance is never relaxed.

Returns a `FitResult`. Invalid inputs raise an error before a result is
constructed: `DimensionMismatch` for length mismatches (`x` vs. `y`, sigma
vectors, bounds), `DomainError` for out-of-range values (non-positive standard
deviations, reversed bounds), and `ArgumentError` for all remaining invalid
inputs (non-finite values, contradictory uncertainty inputs, invalid
covariance matrices, malformed parameter controls).

# Example

```julia
model(x, p) = @. p[1] * x + p[2]
result = fit_model(model, [0.0, 1.0, 2.0], [0.1, 1.2, 1.9];
    p0=[1.0, 0.0], sigma_y=fill(0.2, 3))
```
"""
function fit_model(
    model,
    x::AbstractVector,
    y::AbstractVector;
    p0::AbstractVector,
    sigma_y=nothing,
    sigma_x=nothing,
    cov_y=nothing,
    cov_x=nothing,
    whitening=nothing,
    error_components=nothing,
    bounds=nothing,
    constraints=nothing,
    parameter_priors=nothing,
    parameter_constraints=nothing,
    fixed_parameters=nothing,
    jacobian=nothing,
    x_derivative=nothing,
    inplace::Bool=false,
    derivatives::Symbol=:auto,
    cost::Symbol=:auto,
    maxiters::Int=500,
    tol::Union{Nothing,Real}=nothing,
    scale_covariance=:auto,
    initial_guesses=nothing,
    multistart::Int=1,
    solver=nothing,
)
    inplace || (model = _finite_model_boundary(model, derivatives))
    problem = FitProblem(
        model,
        x,
        y;
        p0=p0,
        sigma_y=sigma_y,
        sigma_x=sigma_x,
        cov_y=cov_y,
        cov_x=cov_x,
        whitening=whitening,
        error_components=error_components,
        bounds=bounds,
        constraints=constraints,
        parameter_priors=parameter_priors,
        parameter_constraints=parameter_constraints,
        fixed_parameters=fixed_parameters,
        jacobian=jacobian,
        x_derivative=x_derivative,
        inplace=inplace,
        derivatives=derivatives,
    )

    return fit(
        problem;
        cost=cost,
        maxiters=maxiters,
        tol=tol,
        scale_covariance=scale_covariance,
        initial_guesses=initial_guesses,
        multistart=multistart,
        solver=solver,
    )
end
