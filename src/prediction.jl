"""
    predict(result::FitResult, x=result.problem.x; uncertainty=false)

Evaluate the fitted model on finite 1D coordinates `x`, without a plotting
backend. With `uncertainty=true`, return `(mean, sigma)`, where `sigma` is the
local standard uncertainty of the fitted mean: `sqrt(diag(J * Cov(p) * J'))`.
It excludes new-observation noise and is not a predictive interval for future
measurements. Nonlinear/asymmetric uncertainty may require profile inference.

The external uncertainty of a fixed parameter `b` enters through the total
derivative `∂f/∂b + (∂f/∂p_free) * S[:, b]`, where `S = -H_ff \\ H_fb` is the
first-order shift of the refitted free parameters per unit change of `b` and
`H` is the cost Hessian the reported covariance is built from (Gauss-Newton
`Jw' * Jw` for chi-square, the full cost Hessian for `:gaussian_likelihood`).

The model Jacobian follows `result.problem.derivatives`; an explicitly supplied
analytic Jacobian takes precedence. Invalid local covariance raises an error
instead of silently drawing a zero-width band.
"""
function predict(result::FitResult, x::AbstractVector=result.problem.x; uncertainty::Bool=false)
    grid = _float_vector(x)
    _assert_finite_vector("prediction coordinates", grid)
    mean = _model_values(result.problem, result.params; x=grid)
    return uncertainty ? (mean=mean, sigma=_prediction_band_sigma(result, grid)) : mean
end

"""Propagate parameter covariance for every renderer using one numerical implementation."""
function _prediction_band_sigma(result::FitResult, xgrid::AbstractVector)
    J = _parameter_jacobian(result.problem, result.params; x=xgrid)
    cov = result.param_covariance
    all(isfinite, cov) || throw(ArgumentError("prediction uncertainty requires finite parameter covariance"))
    J = _refit_adjusted_jacobian(result, J)
    terms = (J * cov) .* J
    variances = vec(sum(terms; dims=2))
    # Only absorb rounding-scale cancellation, not negative inferred variances.
    tolerance = 100eps(Float64) .* vec(sum(abs, terms; dims=2))
    all(isfinite, variances) && all(variances .>= -tolerance) || throw(ArgumentError(
        "prediction uncertainty requires a valid local parameter covariance",
    ))
    return sqrt.(max.(variances, 0.0))
end

# Fixed parameters carry their external variance on the covariance diagonal with
# zero cross terms. Shifting a fixed parameter b moves the refitted free
# parameters by S[:, b] = -H_ff \ H_fb (implicit function theorem at the cost
# minimum), so its column becomes the total derivative J_b + J_f * S[:, b]. The
# free columns are unchanged, which leaves the free-block propagation as before.
function _refit_adjusted_jacobian(result::FitResult, J::AbstractMatrix)
    problem = result.problem
    free_idx = _free_indices(problem)
    fixed_idx = [i for i in eachindex(result.params) if !(i in free_idx) && result.param_covariance[i, i] > 0]
    (isempty(free_idx) || isempty(fixed_idx)) && return J

    H = _refit_cost_hessian(result)
    factor = cholesky(Symmetric(H[free_idx, free_idx]); check=false)
    issuccess(factor) || throw(ArgumentError(
        "prediction uncertainty requires a valid local parameter covariance",
    ))
    sensitivity = -(factor \ H[free_idx, fixed_idx])
    adjusted = copy(J)
    adjusted[:, fixed_idx] .+= J[:, free_idx] * sensitivity
    return adjusted
end

# The same curvature the reported covariance is built from (see _build_fit_result),
# over all parameters including the fixed ones; its overall scale cancels in S.
function _refit_cost_hessian(result::FitResult)
    problem = result.problem
    cache = _prepare_fit_cache(problem)
    cost = result.options.cost
    if _resolve_cost(problem, cost) == :gaussian_likelihood
        return Matrix{Float64}(_derivative_hessian(problem, p -> _cost_value(cache, p, cost), result.params))
    end
    # Recompute the weighted Jacobian: backend Jacobians may hold zero fixed columns.
    Jw = _weighted_jacobian(cache, result.params)
    return Matrix{Float64}(Jw' * Jw)
end
