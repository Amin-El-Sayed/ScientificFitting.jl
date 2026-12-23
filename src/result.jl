"""
    FitResult

Result of [`fit`](@ref) and [`solve`](@ref). `result[:tau]` is a fitted value and
`result(x)` evaluates the fitted curve. Fields:

  - `params`: fitted parameters in the form of `p0`.
  - `covariance`: covariance matrix of all parameters. Held parameters and
    parameters resting on a bound have `NaN`, undetermined ones `Inf` on the diagonal.
  - `chi2`, `ndf`, `pvalue`: goodness of fit; for counts `chi2` is the Poisson
    deviance. `NaN` where no such test exists.
  - `scale`: 1, or `chi2/ndf` if the size of the errors was estimated.
  - `minus2loglikelihood`: complete `-2 log L` at the minimum.
  - `retcode`: `ReturnCode.Success` or `ReturnCode.Failure`; `message` gives the reason.
"""
struct FitResult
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

function FitResult(problem::FitProblem, minimum::Minimum)
    parameters = problem.parameters
    values = _expand(parameters, minimum.q)
    n = sum(_nobs, problem.terms)
    k = length(minimum.q) - count(minimum.active)
    ndf = n - k
    testable = !any(term -> term isa Union{EventTerm, CustomTerm}, problem.terms)
    chi2 = testable ? sum(term -> sum(abs2, _pull(term, values)), problem.terms) : NaN
    scale = problem.scale_known ? 1.0 : ndf > 0 ? minimum.cost / ndf : NaN
    pvalue = testable && problem.scale_known && ndf > 0 && _enough_counts(problem, values) ?
        ccdf(Chisq(ndf), chi2) : NaN
    return FitResult(problem, parameters.shape(values), values, _covariance(parameters, minimum, scale),
        chi2, ndf, pvalue, scale, _minus2loglikelihood(problem, minimum.cost, n),
        minimum.success ? ReturnCode.Success : ReturnCode.Failure, _message(parameters, minimum), minimum)
end

# The deviance follows a chi-square distribution only for large enough expected counts.
_enough_counts(problem, p) = all(problem.terms) do term
    !(term isa PoissonTerm) || all(>=(5), _mean(term, p))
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
    return problem.scale_known ? cost + constant : constant + n * (log(cost / n) + 1)
end

function _message(parameters::Parameters, minimum::Minimum)
    minimum.success && return "converged"
    names = parameters.names[parameters.free][minimum.undetermined]
    isempty(names) || return "the data do not determine $(join(names, ", ")), or the cost is not smooth there"
    isfinite(minimum.distance) || return "the derivatives of the cost are not finite"
    return "no minimum found; the last point is about $(round(minimum.distance; sigdigits=2)) standard errors away from one"
end

Base.getindex(result::FitResult, key::ParameterKey) = result.values[_index(result.problem.parameters.names, key)]

function (result::FitResult)(x; dataset::Integer=1)
    1 <= dataset <= length(result.problem.data) || throw(ArgumentError("there is no data set number $dataset"))
    term = result.problem.terms[dataset]
    term isa CustomTerm && throw(ArgumentError("a CustomCost has no curve to evaluate"))
    model = term isa PoissonTerm ? term.mean.model : term.model
    return x isa AbstractVector ? model(result.values, collect(x)) : only(model(result.values, [x]))
end

SciMLBase.successful_retcode(result::FitResult) = SciMLBase.successful_retcode(result.retcode)

coef(result::FitResult) = copy(result.values)
vcov(result::FitResult) = copy(result.covariance)
stderror(result::FitResult) = [sqrt(max(v, 0.0)) for v in diag(result.covariance)]

"""
    fitted(result) -> Vector

Expected value of every observation: the curve at the measured `x`, or the expected
count per bin. Several data sets follow one another.
"""
fitted(result::FitResult) = reduce(vcat, [_expected(term, result.values) for term in _observations(result)])

"""
    residuals(result; weighted=true) -> Vector

Data minus fit. Weighted residuals are the quantities whose squares add up to `chi2`:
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
aic(result::FitResult) = result.minus2loglikelihood + 2dof(result)
"""Bayesian information criterion. For counts the sample size is the number of events, not of bins."""
bic(result::FitResult) = result.minus2loglikelihood + dof(result) * log(sum(_nevents, result.problem.terms))
function aicc(result::FitResult)
    k, n = dof(result), nobs(result)
    return n - k - 1 > 0 ? aic(result) + 2k * (k + 1) / (n - k - 1) : NaN
end
