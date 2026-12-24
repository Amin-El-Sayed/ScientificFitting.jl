"""
    confint(result; level=0.95, method=:profile)
    confint(result, name; level=0.95, method=:profile) -> (lower, upper)

Confidence intervals of all parameters, in the form of `p0`, or of one.

`:profile` contains all values at which `-2 log L`, minimized over the other
parameters, exceeds its minimum by less than the threshold: 1 at 68.3 %, 3.84 at 95 %.
It need not be symmetric. An end is infinite if the data give no limit on that side, and equal
to the bound if the parameter has one inside the interval. The search goes outwards from
the best fit and can step over a narrow excluded range; a time constant, which must not
become negative, therefore needs `bounds=(tau=(0, Inf),)`. `:hessian` is the symmetric
interval from `stderror`; it is the same for linear models with Gaussian errors
and an approximation for all others.

The other parameters are refitted starting from the neighbouring point. If they have a
second, separate minimum, as an exponential plus a constant can have with very noisy data,
the interval can be too narrow; the region `profile(result, :a, :tau)` shows this.

If the size of the errors was estimated from the scatter, `-2 log L` is replaced by the
sum of squares divided by the estimated scale, and both methods use the t distribution
with `dof_residual(result)` degrees of freedom. Held parameters have `(NaN, NaN)`.
"""
function confint(result::FitResult; level::Real=0.95, method::Symbol=:profile)
    return _each_parameter(j -> _confint(result, j, level, method), result.problem.parameters)
end
confint(result::FitResult, name::ParameterKey; level::Real=0.95, method::Symbol=:profile) =
    _confint(result, _free_index(result, name), level, method)

function _each_parameter(interval, parameters::Parameters)
    intervals = fill((NaN, NaN), length(parameters.names))
    intervals[parameters.free] = map(interval, eachindex(parameters.free))
    return parameters.shape(intervals)
end

function _confint(result::FitResult, j, level, method)
    method in (:profile, :hessian) || throw(ArgumentError(
        "method must be :profile or :hessian; the result of a bootstrap has its own confint"))
    _require_success(result)
    threshold = _threshold(result, level, 1)
    method === :profile && return _profile_interval(result, j, threshold)
    i = result.problem.parameters.free[j]
    width = sqrt(threshold * result.covariance[i, i])
    return (result.values[i] - width, result.values[i] + width)
end

"""
    predict(result, x; interval=nothing, level=0.95, dataset=1, sigma_y=nothing)

The fitted curve at `x`, one value or a vector.

With `interval=:confidence` the result is `(; prediction, lower, upper)`, where the
true curve lies between `lower` and `upper` with probability `level` at each `x`.
With `interval=:prediction` a new measurement does, for `XYData` only. Its error is
that of the fitted data. If these have different uncertainties, give `sigma_y` for the
new points, relative like theirs for `absolute_sigma=false`. Both intervals propagate the
covariance matrix linearly. They are `NaN` where the curve depends on a parameter that
rests on a bound, because that is not possible there; `confint` gives its limit.
"""
function predict(result::FitResult, x; interval::Union{Nothing, Symbol}=nothing, level::Real=0.95,
        dataset::Integer=1, sigma_y=nothing)
    interval in (nothing, :confidence, :prediction) ||
        throw(ArgumentError("interval must be nothing, :confidence, or :prediction"))
    sigma_y === nothing || interval === :prediction || throw(ArgumentError("sigma_y is used only with interval=:prediction"))
    curve = result(x; dataset)
    interval === nothing && return curve
    _require_success(result)
    points = x isa AbstractVector ? collect(x) : [x]
    prediction = x isa AbstractVector ? curve : [curve]
    problem, minimum = result.problem, result.minimum
    term = problem.terms[dataset]
    model = _model(term)
    J = _jacobian(problem.autodiff, z -> _evaluate(model, _expand(problem.parameters, z), points), minimum.q,
        _steps(problem, minimum.q, minimum.unit))
    variance = vec(sum((J * (2result.scale .* minimum.inverse)) .* J; dims=2))
    variance[vec(any(!=(0), J[:, minimum.active]; dims=2))] .= NaN
    interval === :prediction && (variance .+= _new_variance(result, term, points, prediction, sigma_y))
    width = sqrt.(_threshold(result, level, 1) .* variance)
    lower, upper = prediction .- width, prediction .+ width
    return x isa AbstractVector ? (; prediction, lower, upper) :
        (; prediction=only(prediction), lower=only(lower), upper=only(upper))
end

# Variance of a new measurement around the true curve.
_new_variance(result, term, x, f, sigma_y) =
    throw(ArgumentError("a prediction interval needs XYData; counts and events have only interval=:confidence"))
_new_variance(result, term::GaussianTerm, x, f, sigma_y) = _new_variance_y(result, term, x, sigma_y)
_new_variance(result, term::ErrorsInXTerm, x, f, sigma_y) =
    _new_variance_y(result, term, x, sigma_y) .+ _new_variance_x(result, term, x)
function _new_variance(result, term::RelativeNoiseTerm, x, f, sigma_y)
    absolute = sigma_y === nothing ? _common("sigma_y", sqrt.(term.variance_y)) : _sigmas("sigma_y", sigma_y, length(x))
    variance = @. absolute^2 + ($(_common("relative_sigma_y", term.relative)) * f)^2
    return term.variance_x === nothing ? variance : variance .+ _new_variance_x(result, term, x)
end

function _new_variance_y(result, term, x, sigma_y)
    scale = term.noise.scale === :unknown ? 1.0 : result.scale
    sigma_y === nothing || return scale .* _sigmas("sigma_y", sigma_y, length(x)) .^ 2
    return result.scale * _common("sigma_y", _marginal_sigma(term.noise.whitener))^2
end
function _new_variance_x(result, term, x)
    sigma_x = fill(_common("sigma_x", _sigma(term.variance_x)), length(x))
    x isa Vector{<:Real} || throw(ArgumentError("x must be real"))
    _, slope = _values_and_slopes(term.autodiff, z -> _evaluate(term.model, result.values, z), Float64.(x), sigma_x)
    # The scale applies to the uncertainties of x and y alike.
    return result.scale .* slope .^ 2 .* sigma_x .^ 2
end

function _marginal_sigma(operator::WhiteningOperator)
    operator.marginal_sigma === nothing && throw(ArgumentError("the WhiteningOperator has no marginal_sigma; give sigma_y"))
    return operator.marginal_sigma
end
_marginal_sigma(whitener) = _sigma(_variance(whitener))

_common(name, value::Real) = value
function _common(name, values)
    all(v -> isapprox(v, first(values); rtol=1e-8), values) && return first(values)
    throw(ArgumentError("the data have different values of $name, so the error of a new point is not known" *
        (name == "sigma_y" ? "; give sigma_y" : "")))
end
