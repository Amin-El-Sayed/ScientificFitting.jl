"""
    FitResult

Result of [`fit`](@ref) and [`solve`](@ref). `result[:tau]` is a fitted value and
`result(x)` evaluates the fitted curve. Fields:

  - `params`: fitted parameters in the form of `p0`.
  - `covariance`: covariance matrix of all parameters. Held parameters and
    parameters resting on a bound have `NaN`, undetermined ones `Inf` on the diagonal.
  - `chi2`, `ndf`: sum of the squared weighted residuals and degrees of freedom. For
    counts `chi2` is the Poisson deviance, without `sigma_y` it is in units of `y`
    squared. Each prior adds its squared deviation. `NaN` for events and custom costs.
  - `pvalue`: probability of a larger `chi2` if the model is right. `NaN` if there is
    no `chi2` or the size of the errors was estimated.
  - `scale`: 1, or `chi2/ndf` if the size of the errors was estimated. For exact data it does
    not fall below errors of about 1e-9 of the values, where rounding begins.
  - `minus2loglikelihood`: complete `-2 log L` at the minimum.
  - `retcode`: `ReturnCode.Success` or `ReturnCode.Failure`; `message` gives the reason.
"""
struct FitResult <: StatisticalModel
    problem::FitProblem
    params::Any
    values::Vector{Float64}
    covariance::Matrix{Float64}
    chi2::Float64
    ndf::Int
    pvalue::Float64
    scale::Float64
    minus2loglikelihood::Float64
    retcode::ReturnCode.T
    message::String
    minimum::Minimum
end

function FitResult(problem::FitProblem, minimum::Minimum, integrals_exact::Bool)
    parameters = problem.parameters
    values = _expand(parameters, minimum.q)
    n = sum(_nobs, problem.terms)
    k = length(minimum.q) - count(minimum.active)
    ndf = n - k
    testable = !any(term -> term isa Union{EventTerm, CustomTerm}, problem.terms)
    chi2 = testable ? sum(term -> sum(abs2, _pull(term, values)), problem.terms) : NaN
    scale = _scale(problem, minimum.cost, k)
    pvalue = testable && problem.scale_known && ndf > 0 ? _pvalue(problem, values, chi2, k) : NaN
    success = minimum.success && integrals_exact
    message = !minimum.success ? _message(problem, minimum) : success ? "converged" :
        "a peak is too narrow for the integration over the bins or the domain; the result is unreliable"
    return FitResult(problem, parameters.shape(values), values, _covariance(parameters, minimum, scale),
        chi2, ndf, pvalue, scale, _minus2loglikelihood(problem, minimum.cost, n),
        success ? ReturnCode.Success : ReturnCode.Failure, message, minimum)
end

# A scaled chi-square distribution with the right mean and variance. It is exactly
# chi-square with ndf degrees of freedom if all errors are Gaussian.
function _pvalue(problem::FitProblem, p, chi2, k)
    m, v = mapreduce(term -> _moments(term, p), .+, problem.terms)
    m, v = m - k, v - 2k
    return m > 0 && v > 0 ? ccdf(Chisq(2m^2 / v), 2m * chi2 / v) : NaN
end

# One standard error raises Q by the scale, hence the covariance 2 * scale * inverse.
function _covariance(parameters::Parameters, minimum::Minimum, scale)
    k = length(parameters.start)
    C = fill(NaN, k, k)
    block = 2scale .* minimum.inverse
    block[minimum.active, :] .= NaN
    block[:, minimum.active] .= NaN
    for i in findall(minimum.undetermined)
        block[i, :] .= NaN
        block[:, i] .= NaN
        block[i, i] = Inf
    end
    C[parameters.free, parameters.free] = block
    return C
end

function _minus2loglikelihood(problem::FitProblem, cost, n)
    constant = sum(_constant, problem.terms)
    !problem.scale_known && n <= length(problem.parameters.free) && return NaN
    return problem.scale_known ? cost + constant : constant + n * (log(cost / n) + 1)
end

function _message(problem::FitProblem, minimum::Minimum)
    !problem.scale_known && sum(_nobs, problem.terms) <= length(minimum.q) &&
        return "no more data points than parameters; without sigma_y the uncertainties cannot be estimated"
    names = problem.parameters.names[problem.parameters.free][minimum.undetermined]
    isempty(names) || return "the data do not determine $(join(names, ", ")) near the last point; try other starting values, or hold a parameter with fixed" *
        (any(term -> term isa EventTerm && term.total === nothing, problem.terms) ?
         "; without extended=true the density must be normalized" : "") *
        (any(term -> term isa CustomTerm, problem.terms) ? ", or the cost is not smooth at its minimum" : "")
    isfinite(minimum.distance) || return "the derivatives of the cost are not finite"
    return "no minimum found; the last point is about $(round(minimum.distance; sigdigits=2)) standard errors away from one; try other starting values"
end

Base.getindex(result::FitResult, key::ParameterKey) = result.values[_index(result.problem.parameters.names, key)]

function (result::FitResult)(x; dataset::Integer=1)
    1 <= dataset <= length(result.problem.data) || throw(ArgumentError("there is no data set number $dataset"))
    model = _model(result.problem.terms[dataset])
    return x isa AbstractVector ? _evaluate(model, result.values, collect(x)) : only(_evaluate(model, result.values, [x]))
end

_model(term::Term) = term.model
_model(term::PoissonTerm) = term.mean.model
_model(term::CustomTerm) = throw(ArgumentError("a CustomCost has no curve to evaluate"))

SciMLBase.successful_retcode(result::FitResult) = SciMLBase.successful_retcode(result.retcode)

coef(result::FitResult) = copy(result.values)
vcov(result::FitResult) = copy(result.covariance)

"""
    fitted(result) -> Vector

Expected value of every observation: the curve at the measured `x`, or the expected
count per bin. Several data sets follow one another.
"""
fitted(result::FitResult) = reduce(vcat, [_expected(term, result.values) for term in _observations(result)])

"""
    residuals(result; weighted=true) -> Vector

Data minus fit. Weighted residuals are the quantities whose squares add up to `chi2`,
apart from priors:
`(y - f) / sigma_y`, with the errors of `x` included if there are any, the whitened
residuals for a covariance matrix, and signed square
roots of the deviance for counts.
"""
function residuals(result::FitResult; weighted::Bool=true)
    return reduce(vcat, map(_observations(result)) do term
        weighted && return _pull(term, result.values)
        return (term isa PoissonTerm ? term.counts : term.y) .- _expected(term, result.values)
    end)
end

function _observations(result::FitResult)
    terms = [term for term in result.problem.terms if !(term isa Union{PriorTerm, EventTerm, CustomTerm})]
    isempty(terms) && throw(ArgumentError("fits to single events and custom costs have no residuals"))
    return terms
end

"""Number of observations, including one for each parameter value given by a prior."""
nobs(result::FitResult) = sum(_nobs, result.problem.terms)
"""Number of fitted quantities: free parameters, plus one if the size of the errors was estimated."""
dof(result::FitResult) = nobs(result) - result.ndf + !result.problem.scale_known
dof_residual(result::FitResult) = result.ndf
loglikelihood(result::FitResult) = -result.minus2loglikelihood / 2
"""Bayesian information criterion. For counts the sample size is the number of events, not of bins."""
bic(result::FitResult) = result.minus2loglikelihood + dof(result) * log(sum(_nevents, result.problem.terms))
"""AIC with the small-sample correction, which applies only if the size of the errors was estimated."""
function aicc(result::FitResult)
    result.problem.scale_known && return aic(result)
    k, n = dof(result), nobs(result)
    return n - k - 1 > 0 ? aic(result) + 2k * (k + 1) / (n - k - 1) : NaN
end
