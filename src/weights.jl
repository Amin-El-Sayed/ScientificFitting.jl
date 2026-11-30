has_x_uncertainty(problem::FitProblem) = !(problem.sigma_x === nothing && problem.cov_x === nothing) || any(c -> c.active && c.target == :x, problem.error_components)
has_y_uncertainty(problem::FitProblem) = problem.whitening !== nothing || !(problem.sigma_y === nothing && problem.cov_y === nothing) || any(c -> c.active && c.target == :y, problem.error_components)

"""
    _is_unweighted(problem::FitProblem) -> Bool

`true` when the problem carries no observation scale at all: no `sigma_y`,
`cov_y`, `sigma_x`, `cov_x`, `WhiteningOperator`, or active error component.
Its residuals are then in the unit of `y`, so every quantity that needs an
absolute scale (p-value, unscaled covariance, pull magnitudes, a prior's
weight against the data) is undefined.
"""
_is_unweighted(problem::FitProblem) = !has_y_uncertainty(problem) && !has_x_uncertainty(problem)

has_parameter_priors(problem) = !isempty(problem.parameter_priors)
has_parameter_constraints(problem) = !isempty(problem.parameter_constraints)

abstract type PreparedCovariance end

# Effective covariance depends on the fitted parameters (x-uncertainties or
# model-relative components): it is refactorized inside every objective call.
struct DynamicPreparedCovariance <: PreparedCovariance end
# No uncertainties given: residuals pass through unwhitened.
struct NoPreparedCovariance <: PreparedCovariance end

struct DiagonalPreparedCovariance{V<:Vector{Float64}} <: PreparedCovariance
    variances::V
    invsqrt::V
    logdet::Float64
end

struct DensePreparedCovariance{F} <: PreparedCovariance
    factor::F
    logdet::Float64
end

struct OperatorPreparedCovariance{W} <: PreparedCovariance
    operator::W
    logdet::Float64
end

"""
    PreparedParameterConstraint

Internal cached representation of a correlated Gaussian parameter constraint.
The covariance factorization and log determinant are independent of the fitted
parameters, so they are prepared once instead of being recomputed inside every
objective call.
"""
struct PreparedParameterConstraint{F}
    indices::Vector{Int}
    mean::Vector{Float64}
    factor::F
    logdet::Float64
end

struct FitEvaluationCache{C<:PreparedCovariance, P}
    problem::FitProblem
    covariance::C
    parameter_constraints::P
end

# Validation checks need plain values, but numerical paths must keep Duals.
_finite_value(x) = x
_finite_value(x::ForwardDiff.Dual) = _finite_value(ForwardDiff.value(x))

function _has_model_relative_y_uncertainty(problem::FitProblem)
    return any(c -> c.active && c.target == :y && c.mode == :model_relative, problem.error_components)
end

function _static_effective_covariance_available(problem::FitProblem)
    has_x_uncertainty(problem) && return false
    _has_model_relative_y_uncertainty(problem) && return false
    return true
end

function _prepare_covariance(cov, n::Int)
    cov === nothing && return NoPreparedCovariance()

    if cov isa AbstractVector
        variances = collect(Float64, cov)
        length(variances) == n || throw(DimensionMismatch("covariance vector length must match observations"))
        any(variances .<= 0.0) && throw(DomainError(variances, "all effective variances must be positive"))
        return DiagonalPreparedCovariance(variances, inv.(sqrt.(variances)), sum(log, variances))
    end

    F = _stable_cholesky(cov)
    logdet = _cholesky_logdet(F)
    return DensePreparedCovariance(F, logdet)
end

function _prepare_parameter_constraint(constraint::ParameterConstraint)
    factor = _stable_cholesky(constraint.covariance)
    logdet = _cholesky_logdet(factor)
    return PreparedParameterConstraint(constraint.indices, constraint.mean, factor, logdet)
end

function _prepare_parameter_constraints(problem)
    isempty(problem.parameter_constraints) && return PreparedParameterConstraint[]
    return [_prepare_parameter_constraint(constraint) for constraint in problem.parameter_constraints]
end

function _prepare_fit_cache(problem::FitProblem)
    prepared_constraints = _prepare_parameter_constraints(problem)
    if problem.whitening !== nothing
        prepared = OperatorPreparedCovariance(
            problem.whitening,
            problem.whitening.logdet_covariance,
        )
        return FitEvaluationCache(problem, prepared, prepared_constraints)
    end
    if !_static_effective_covariance_available(problem)
        return FitEvaluationCache(problem, DynamicPreparedCovariance(), prepared_constraints)
    end
    cov = _effective_covariance(problem, problem.p0)
    return FitEvaluationCache(problem, _prepare_covariance(cov, length(problem.y)), prepared_constraints)
end

function _validated_model_values(values::AbstractVector, n::Int)
    length(values) == n || throw(DimensionMismatch("model output length must match x length"))
    all(value -> isfinite(_finite_value(value)), values) ||
        throw(ArgumentError("model output must contain only finite values"))
    return values
end

function _model_values(problem::FitProblem, p::AbstractVector; x::AbstractVector=problem.x)
    values = problem.model(x, p)
    return _validated_model_values(collect(values), length(x))
end

function _model_values(problem::FitProblem{<:_InPlaceModel}, p::AbstractVector; x::AbstractVector=problem.x)
    return _validated_model_values(problem.model(x, p), length(x))
end

function _model_scalar(problem::FitProblem, x::Real, p::AbstractVector)
    y = problem.model([x], p)
    length(y) == 1 || throw(ArgumentError("model([x], p) must return exactly one value"))
    return y[1]
end

function _model_dydx(problem::FitProblem, p::AbstractVector; x::AbstractVector=problem.x)
    if problem.x_derivative !== nothing
        values = problem.x_derivative(x, p)
        length(values) == length(x) || throw(DimensionMismatch("x_derivative output length must match x length"))
        collected = collect(values)
        finite_values = _finite_value.(collected)
        all(isfinite, finite_values) || throw(ArgumentError("x_derivative output must contain only finite values"))
        return collected
    end

    if _derivative_mode(problem) == :finite
        # Each prediction depends on its own x coordinate, as in _model_scalar.
        # Fourth order permits a larger step, reducing roundoff when the outer
        # likelihood gradient differentiates this estimate again. Calls stay batched.
        step = eps(Float64)^(1 / 5) .* max.(abs.(x), 1.0)
        above = _model_values(problem, p; x=x .+ step)
        below = _model_values(problem, p; x=x .- step)
        far_above = _model_values(problem, p; x=x .+ 2 .* step)
        far_below = _model_values(problem, p; x=x .- 2 .* step)
        return (8 .* (above .- below) .- (far_above .- far_below)) ./ (12 .* step)
    end
    return [ForwardDiff.derivative(t -> _model_scalar(problem, t, p), xi) for xi in x]
end

function _component_scale(values, n::Int)
    values isa Number && return fill(values, n)
    return values
end

function _component_covariance(component::ErrorComponent, problem::FitProblem, p::AbstractVector, target::Symbol)
    component.active || return nothing
    component.target == target || return nothing

    n = length(problem.y)
    values = component.values
    if component.mode == :covariance
        if values isa AbstractVector
            return values .^ 2
        end
        return values
    elseif component.mode == :absolute
        sigma = _component_scale(values, n)
        return sigma .^ 2
    elseif component.mode == :relative
        scale = _component_scale(values, n)
        reference = target == :y ? abs.(problem.y) : abs.(problem.x)
        return (scale .* reference) .^ 2
    elseif component.mode == :model_relative
        scale = _component_scale(values, n)
        yhat = _model_values(problem, p)
        return (scale .* abs.(yhat)) .^ 2
    end

    throw(ArgumentError("unsupported error component mode: $(component.mode)"))
end

function _component_covariance_sum(problem::FitProblem, p::AbstractVector, target::Symbol)
    total = nothing
    for component in problem.error_components
        cov = _component_covariance(component, problem, p, target)
        total = _combine_covariances(total, cov)
    end
    return total
end

function _base_y_covariance(problem::FitProblem, p::AbstractVector)
    base = nothing
    if problem.cov_y !== nothing
        base = problem.cov_y
    end
    if problem.sigma_y !== nothing
        base = _combine_covariances(base, problem.sigma_y .^ 2)
    end
    return _combine_covariances(base, _component_covariance_sum(problem, p, :y))
end

function _base_x_covariance(problem::FitProblem, p::AbstractVector)
    base = nothing
    if problem.cov_x !== nothing
        base = problem.cov_x
    end
    if problem.sigma_x !== nothing
        base = _combine_covariances(base, problem.sigma_x .^ 2)
    end
    return _combine_covariances(base, _component_covariance_sum(problem, p, :x))
end

function _x_covariance_term(problem::FitProblem, p::AbstractVector)
    has_x_uncertainty(problem) || return nothing

    dydx = _model_dydx(problem, p)
    base_x = _base_x_covariance(problem, p)
    base_x === nothing && return nothing

    if base_x isa AbstractVector
        return (dydx .^ 2) .* base_x
    end

    diag_dydx = Diagonal(dydx)
    return diag_dydx * base_x * diag_dydx
end

function _combine_covariances(base_cov, x_cov_term)
    if base_cov === nothing
        return x_cov_term
    end
    if x_cov_term === nothing
        return base_cov
    end

    if base_cov isa AbstractVector && x_cov_term isa AbstractVector
        return base_cov .+ x_cov_term
    end

    base_mat = base_cov isa AbstractVector ? Diagonal(base_cov) : base_cov
    x_mat = x_cov_term isa AbstractVector ? Diagonal(x_cov_term) : x_cov_term
    return base_mat + x_mat
end

function _effective_covariance(problem::FitProblem, p::AbstractVector)
    base_cov = _base_y_covariance(problem, p)
    x_cov_term = _x_covariance_term(problem, p)
    return _combine_covariances(base_cov, x_cov_term)
end

function _stable_cholesky(cov::AbstractMatrix)
    cov_values = Matrix{Float64}(_finite_value.(cov))
    all(isfinite, cov_values) || throw(ArgumentError("covariance matrix must contain only finite values"))
    isapprox(cov_values, cov_values'; rtol=1e-12, atol=0.0) ||
        throw(ArgumentError("covariance matrix must be symmetric"))
    cov_sym = Symmetric(Matrix(cov))
    try
        return cholesky(cov_sym)
    catch
        throw(ArgumentError("covariance matrix must be symmetric positive definite"))
    end
end

function _stable_cholesky(cov::SparseMatrixCSC{Float64, Int})
    all(isfinite, nonzeros(cov)) || throw(ArgumentError("covariance matrix must contain only finite values"))
    isapprox(cov, cov'; rtol=1e-12, atol=0.0) ||
        throw(ArgumentError("covariance matrix must be symmetric"))
    try
        return cholesky(Symmetric(cov))
    catch
        throw(ArgumentError("covariance matrix must be symmetric positive definite"))
    end
end

_cholesky_logdet(factor) = logdet(factor)

function _whiten_with_factor(factor, residual::AbstractVecOrMat)
    return collect(factor.L \ residual)
end

# CHOLMOD factorizes with a fill-reducing permutation, P*A*P' = L*L', so `factor.L`
# is the Cholesky factor of the *permuted* covariance. `factor.PtL` (= P'*L) satisfies
# (P'*L)*(P'*L)' = A, so `PtL \ residual` whitens the residual in its original order.
# Solving with `factor.L` would drop the permutation and give a wrong squared norm
# (residual'*P*A^-1*P'*residual instead of residual'*A^-1*residual). The whitened
# vector differs element-wise from the dense-factor result but has the same norm.
function _whiten_with_factor(factor::SparseArrays.CHOLMOD.Factor, residual::AbstractVecOrMat)
    return collect(factor.PtL \ residual)
end

function _whiten_with_operator!(out::AbstractVector, operator::WhiteningOperator, residual::AbstractVector)
    operator(out, residual)
    all(value -> isfinite(_finite_value(value)), out) || throw(ArgumentError(
        "whitening output must contain only finite values",
    ))
    return out
end

function _whiten_with_operator!(out::AbstractMatrix, operator::WhiteningOperator, values::AbstractMatrix)
    size(out) == size(values) || throw(ArgumentError(
        "whitening matrix input and output must have equal size",
    ))
    @inbounds for j in axes(values, 2)
        _whiten_with_operator!(view(out, :, j), operator, view(values, :, j))
    end
    return out
end

function _whiten_with_operator(operator::WhiteningOperator, values::AbstractVecOrMat)
    out = similar(values)
    return _whiten_with_operator!(out, operator, values)
end

"""
    exponential_whitening(x, sigma, correlation_length) -> WhiteningOperator

Return a [`WhiteningOperator`](@ref) for the exponential observation covariance
`C[i, j] = sigma^2 * exp(-abs(x[i] - x[j]) / correlation_length)` on the strictly
increasing coordinates `x`, which need not be equally spaced. Residuals are
whitened in the order of `x`, so the data must be sorted by `x`. Construction and
each application cost O(n) time and memory; `C` is never formed. The operator's
`marginal_sigma` is `sigma`.

This is the covariance of an Ornstein-Uhlenbeck process sampled at `x`, or, for
uniform spacing `dx`, of a stationary AR(1) process with lag-one correlation
`exp(-dx / correlation_length)`.

Empty or non-finite `x` raises `ArgumentError`. `x` that is not strictly
increasing, and `sigma` or `correlation_length` that is not finite and positive,
raise `DomainError`. Applying the operator to a residual whose length differs
from `length(x)` raises `DimensionMismatch`.
"""
function exponential_whitening(x::AbstractVector{<:Real}, sigma::Real, correlation_length::Real)
    grid = _float_vector(x)
    isempty(grid) && throw(ArgumentError("x must not be empty"))
    _assert_finite_vector("x", grid)
    gap = diff(grid)
    all(>(0.0), gap) || throw(DomainError(x, "x must be strictly increasing"))
    isfinite(sigma) && sigma > 0 || throw(DomainError(sigma, "sigma must be finite and positive"))
    isfinite(correlation_length) && correlation_length > 0 ||
        throw(DomainError(correlation_length, "correlation_length must be finite and positive"))

    n = length(grid)
    marginal_sigma = Float64(sigma)
    scaled_gap = gap ./ Float64(correlation_length)
    rho = exp.(-scaled_gap)
    # 1 - rho^2 via expm1: avoids cancellation when gaps are much shorter than the correlation length.
    innovation_variance = -expm1.(-2 .* scaled_gap)
    innovation_scale = 1 ./ (marginal_sigma .* sqrt.(innovation_variance))
    logdet_covariance = 2n * log(marginal_sigma) + sum(log, innovation_variance; init=0.0)

    function whiten!(out, residual)
        length(residual) == n || throw(DimensionMismatch(
            "residual length $(length(residual)) does not match length(x) = $n",
        ))
        out[1] = residual[1] / marginal_sigma
        for i in 2:n
            out[i] = (residual[i] - rho[i - 1] * residual[i - 1]) * innovation_scale[i - 1]
        end
        return nothing
    end
    return WhiteningOperator(whiten!; logdet_covariance, marginal_sigma)
end

function _whiten_residual(problem::FitProblem, p::AbstractVector, residual::AbstractVector)
    problem.whitening !== nothing && return _whiten_with_operator(problem.whitening, residual)
    cov = _effective_covariance(problem, p)
    if cov === nothing
        return collect(residual)
    end

    if cov isa AbstractVector
        cov_values = _finite_value.(cov)
        any(cov_values .<= 0.0) && throw(DomainError(cov_values, "all effective variances must be positive"))
        return collect(residual ./ sqrt.(cov))
    end

    F = _stable_cholesky(cov)
    return _whiten_with_factor(F, residual)
end

function _whiten_residual(cache::FitEvaluationCache{NoPreparedCovariance}, p::AbstractVector, residual::AbstractVector)
    return collect(residual)
end

function _whiten_residual(cache::FitEvaluationCache{<:DiagonalPreparedCovariance}, p::AbstractVector, residual::AbstractVector)
    invsqrt = cache.covariance.invsqrt
    out = Vector{promote_type(eltype(residual), Float64)}(undef, length(residual))
    @inbounds for i in eachindex(residual)
        out[i] = residual[i] * invsqrt[i]
    end
    return out
end

function _whiten_residual(cache::FitEvaluationCache{<:DensePreparedCovariance}, p::AbstractVector, residual::AbstractVector)
    return _whiten_with_factor(cache.covariance.factor, residual)
end

function _whiten_residual(cache::FitEvaluationCache{<:OperatorPreparedCovariance}, p::AbstractVector, residual::AbstractVector)
    return _whiten_with_operator(cache.covariance.operator, residual)
end

function _whiten_residual(cache::FitEvaluationCache{DynamicPreparedCovariance}, p::AbstractVector, residual::AbstractVector)
    return _whiten_residual(cache.problem, p, residual)
end

function _residual(problem::FitProblem, p::AbstractVector)
    yhat = _model_values(problem, p)
    return problem.y .- yhat
end

function _weighted_residual(cache::FitEvaluationCache, p::AbstractVector)
    problem = cache.problem
    r = _residual(problem, p)
    rw_data = _whiten_residual(cache, p, r)
    if !has_parameter_priors(problem) && isempty(cache.parameter_constraints)
        return rw_data
    end

    T = eltype(rw_data)
    n_constraint_terms = sum((length(c.indices) for c in cache.parameter_constraints); init=0)
    rw_priors = Vector{T}(undef, length(problem.parameter_priors) + n_constraint_terms)
    cursor = 1
    @inbounds for prior in problem.parameter_priors
        sigma = _asymmetric_sigma(p[prior.index], prior.mean, prior.sigma_minus, prior.sigma_plus)
        rw_priors[cursor] = (p[prior.index] - prior.mean) / sigma
        cursor += 1
    end
    @inbounds for constraint in cache.parameter_constraints
        delta = p[constraint.indices] .- constraint.mean
        z = constraint.factor.L \ delta
        rw_priors[cursor:(cursor + length(z) - 1)] .= z
        cursor += length(z)
    end
    return vcat(rw_data, rw_priors)
end

function _parameter_jacobian(problem::FitProblem, p::AbstractVector; x::AbstractVector=problem.x)
    if problem.jacobian !== nothing
        J = problem.jacobian(x, p)
        size(J, 1) == length(x) || throw(DimensionMismatch("jacobian row count must match x length"))
        size(J, 2) == length(p) || throw(DimensionMismatch("jacobian column count must match parameter count"))
        return Matrix{Float64}(J)
    end

    jac = _derivative_jacobian(problem, pp -> _model_values(problem, pp; x=x), p)
    return Matrix{Float64}(jac)
end

function _weighted_jacobian(cache::FitEvaluationCache, p::AbstractVector)
    jac = _derivative_jacobian(cache.problem, pp -> _weighted_residual(cache, pp), p)
    return Matrix{Float64}(jac)
end

"""Gauss-Newton covariance `inv(Jw' * Jw)` times the factor from `_covariance_scale`."""
function _covariance_from_weighted_jacobian(Jw::AbstractMatrix, scale::Float64)
    return _stable_symmetric_inverse(Symmetric(Jw' * Jw)) .* scale
end

"""
    _chi2_ndf_scale(chi2, ndf, unweighted::Bool) -> Float64

Guarded chi2/ndf covariance factor for a ratio that is undefined or
non-positive (ndf <= 0, chi2 = 0, or non-finite). A weighted fit has an
absolute covariance, so the factor falls back to 1.0 and the unscaled
covariance is reported. An unweighted fit has no scale besides chi2/ndf, so
the factor is `NaN` and the covariance, errors, and profile cuts that use it
are `NaN` instead of silently assuming `sigma = 1` in the unit of y.
"""
function _chi2_ndf_scale(chi2, ndf, unweighted::Bool)
    scale = ndf > 0 ? chi2 / ndf : NaN
    isfinite(scale) && scale > 0 && return Float64(scale)
    return unweighted ? NaN : 1.0
end

function _should_scale_covariance(problem::FitProblem, policy::Symbol)
    if policy == :always
        return true
    elseif policy == :never
        return false
    elseif policy == :auto
        # :auto scales only unweighted fits: with user-supplied uncertainties
        # the covariance is absolute and chi2/ndf rescaling would double-count
        # the observed scatter; without them the residual scatter is the only
        # available scale.
        return _is_unweighted(problem)
    end
    throw(ArgumentError("unsupported covariance scaling policy: $policy"))
end

"""
    _covariance_scale(problem, options, stats) -> Float64
    _covariance_scale(result) -> Float64

The chi2/ndf factor that was applied to this result's parameter covariance, or
1.0 when no scaling was applied. The factor comes from `_chi2_ndf_scale`; the
fit path multiplies the Gauss-Newton covariance by this same value, so the two
always agree. It is `NaN` for an unweighted fit whose chi2/ndf is undefined
(for example a perfect fit, chi2 = 0). This is the single source of the
cost-function scale: profiles and contours divide raw cost differences by it,
and the stationarity check divides the scaled covariance by it, so that their
thresholds stay consistent with `param_stderr`.
"""
function _covariance_scale(problem, options, stats)
    problem isa FitProblem || return 1.0
    stats.cost == :chi2 || return 1.0
    _should_scale_covariance(problem, options.scale_covariance) || return 1.0
    return _chi2_ndf_scale(stats.chi2, stats.ndf, _is_unweighted(problem))
end

_covariance_scale(result) = _covariance_scale(result.problem, result.options, result.stats)

function _covariance_from_cost_hessian(cache::FitEvaluationCache, p::AbstractVector, cost::Symbol)
    problem = cache.problem
    free_idx = _free_indices(problem)
    q = p[free_idx]
    H = _derivative_hessian(problem, qq -> _cost_value(cache, _expand_free_parameters(problem, qq), cost), q)
    # The cost is on the chi-square / -2 log L scale, so Cov = 2 * H^(-1)
    # (H is the full second-derivative matrix of the cost).
    cov = 2.0 .* _stable_symmetric_inverse(H)
    return _embed_free_covariance(problem, cov)
end

function _standard_errors_from_covariance(cov::AbstractMatrix)
    variances = diag(cov)
    # An infinite variance (unidentified parameter) gives Inf and NaN gives NaN.
    # Rounding in a computed covariance scales with its largest finite variance,
    # not with the variance of each parameter: a negative variance within 1e-10
    # of that scale is rounding and gives 0, a larger one gives NaN.
    tolerance = 1e-10 * maximum(v -> isfinite(v) ? abs(v) : 0.0, variances; init=0.0)
    return map(variances) do variance
        isnan(variance) || variance < -tolerance ? NaN : sqrt(max(variance, 0.0))
    end
end

function _correlation_from_covariance(cov::AbstractMatrix)
    sigma = _standard_errors_from_covariance(cov)
    corr = zeros(Float64, size(cov))
    for i in axes(cov, 1), j in axes(cov, 2)
        if !isfinite(sigma[i]) || !isfinite(sigma[j])
            corr[i, j] = NaN
            continue
        end
        denom = sigma[i] * sigma[j]
        # Zero variance (a fixed parameter) still has unit self-correlation.
        corr[i, j] = denom > 0 ? cov[i, j] / denom : (i == j ? 1.0 : 0.0)
    end
    return corr
end

function _lsqfit_incompatibility(problem::FitProblem, cost::Symbol)
    if _resolve_cost(problem, cost) != :chi2
        return "the selected cost is not static chi-square"
    end

    if has_parameter_priors(problem) || has_parameter_constraints(problem)
        return "parameter priors or correlated parameter constraints add cost terms"
    end

    if has_constraints(problem.constraints)
        return "nonlinear parameter constraints require the constrained optimizer"
    end

    if problem.bounds !== nothing
        return "active parameter bounds require the general optimizer"
    end

    if any(c -> c.active, problem.error_components)
        return "active error components are evaluated by the general objective"
    end

    if _has_parameter_dependent_covariance(problem)
        return "the effective covariance depends on fitted parameters"
    end

    return nothing
end

function _solve_backend(problem::FitProblem, cost::Symbol)
    return _lsqfit_incompatibility(problem, cost) === nothing ? :lsqfit : :optimization
end

function _constraint_vectors(spec::ConstraintSpec, p::AbstractVector)
    if spec.eq === nothing
        eq_vals = Vector{eltype(p)}()
    else
        raw = spec.eq(p)
        eq_vals = raw isa Number ? [raw] : collect(raw)
    end

    if spec.ineq === nothing
        ineq_vals = Vector{eltype(p)}()
    else
        raw = spec.ineq(p)
        ineq_vals = raw isa Number ? [raw] : collect(raw)
    end

    return eq_vals, ineq_vals
end

function _build_constraint_system(spec::ConstraintSpec, problem)
    eq0, ineq0 = _constraint_vectors(spec, _free_p0(problem))
    neq = length(eq0)
    nineq = length(ineq0)

    lcons = vcat(zeros(Float64, neq), fill(-Inf, nineq))
    ucons = vcat(zeros(Float64, neq), zeros(Float64, nineq))

    function cons!(res, p, data)
        eq_vals, ineq_vals = _constraint_vectors(spec, p)
        if neq > 0
            res[1:neq] .= eq_vals
        end
        if nineq > 0
            res[(neq + 1):(neq + nineq)] .= ineq_vals
        end
        return nothing
    end

    return cons!, lcons, ucons
end

function _diag_error(cov)
    cov === nothing && return nothing
    if cov isa AbstractVector
        return sqrt.(clamp.(cov, 0.0, Inf))
    end
    return sqrt.(clamp.(diag(Matrix(cov)), 0.0, Inf))
end

function _diag_error(cov::SparseMatrixCSC)
    return sqrt.(clamp.(diag(cov), 0.0, Inf))
end

function _yerror_for_plot(problem::FitProblem, p::AbstractVector=problem.p0)
    if problem.whitening !== nothing
        marginal_sigma = problem.whitening.marginal_sigma
        marginal_sigma === nothing && return nothing
        marginal_sigma isa Real && return fill(marginal_sigma, length(problem.y))
        return marginal_sigma
    end
    return _diag_error(_base_y_covariance(problem, p))
end

function _xerror_for_plot(problem::FitProblem, p::AbstractVector=problem.p0)
    return _diag_error(_base_x_covariance(problem, p))
end
