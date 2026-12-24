"""
    FitProblem(model, p0, data; bounds=(;), fixed=(), priors=(), autodiff=AutoForwardDiff())
    FitProblem(models, p0, datasets; ...)
    FitProblem(cost::CustomCost, p0; ...)

A model, starting values, and data, ready for [`solve`](@ref).

  - `model(p, x)` takes the parameters first and returns one value per element of
    `x`. `p` has the form of `p0`: with `p0 = (A=1.0, tau=2.0)` the model reads
    `p.A` and `p.tau`; with `p0 = [1.0, 2.0]` it reads `p[1]` and `p[2]`.
  - Several models and data sets are fitted together. They share all parameters, and
    one common error scale if all have `absolute_sigma=false`.
  - `bounds`: limits per parameter, `(tau=(0, Inf),)`.
  - `fixed`: names of parameters held at their value in `p0`, `(:A,)`.
  - `priors`: one [`Prior`](@ref) or several.
  - `autodiff=AutoFiniteDiff()` is needed for models that accept only `Float64`.

If `p0` is a vector, use positions instead of names, for example `bounds=[2 => (0, Inf)]`.
"""
struct FitProblem
    parameters::Parameters
    data::Vector{FitData}
    terms::Vector{Term}
    scale_known::Bool
    autodiff::AbstractADType
end

FitProblem(model, p0, data::FitData; kwargs...) = FitProblem([model], p0, [data]; kwargs...)
FitProblem(cost::CustomCost, p0; kwargs...) = FitProblem([nothing], p0, [cost]; kwargs...)

function FitProblem(models::AbstractVector, p0, datasets::AbstractVector;
        bounds=(;), fixed=(), priors=(), autodiff=AutoForwardDiff())
    autodiff in (AutoForwardDiff(), AutoFiniteDiff()) ||
        throw(ArgumentError("autodiff must be AutoForwardDiff() or AutoFiniteDiff(), without options"))
    length(models) == length(datasets) && !isempty(datasets) ||
        throw(DimensionMismatch("got $(length(models)) models for $(length(datasets)) data sets"))
    all(d -> d isa FitData, datasets) || throw(ArgumentError(
        "data must be XYData, CountData, HistogramData, or EventData, for example XYData(x, y; sigma_y=0.1)"))
    parameters = Parameters(p0, bounds, fixed)
    isempty(parameters.free) && throw(ArgumentError("all parameters are fixed; there is nothing to fit"))
    terms = Term[_term(Model(model, parameters.shape), data, autodiff) for (model, data) in zip(models, datasets)]
    priors isa Prior && (priors = (priors,))
    priors isa Union{Tuple, AbstractVector} && all(prior -> prior isa Prior, priors) ||
        throw(ArgumentError("priors must be Prior(:tau, 2.0, 0.1) or several of them"))
    for prior in priors
        push!(terms, PriorTerm([_index(parameters.names, key) for key in prior.keys], prior))
    end
    problem = FitProblem(parameters, collect(FitData, datasets), terms, _scale_known(terms), autodiff)
    _check_start(problem, parameters.start[parameters.free])
    return problem
end

# A scale taken from the scatter is one number in the unit of y. Priors and counts have
# their own scale, and data sets share one only if the user says so.
function _scale_known(terms)
    scales = [term isa Union{GaussianTerm, ErrorsInXTerm} ? term.noise.scale : :absolute for term in terms]
    all(==(:absolute), scales) && return true
    length(terms) == 1 || all(==(:relative), scales) || throw(ArgumentError(
        "without uncertainties of y the result of a fit with priors or several data sets would depend on the unit of y; give sigma_y. If only the ratio of the errors of several data sets is known, give that with absolute_sigma=false, for example sigma_y=1 for all of them"))
    return false
end

function _check_start(problem::FitProblem, q)
    custom = problem.data[1] isa CustomCost
    cost = try
        _objective(problem, q)
    catch error
        error isa Union{DimensionMismatch, ArgumentError} && rethrow()
        call = custom ? "It is called as cost(p)." :
            "It is called as f(p, x) with all x at once; use broadcasting, for example @. p.a * x + p.b."
        throw(ArgumentError("the model failed at the starting values: $(first(split(sprint(showerror, error), '\n')))\n$call"))
    end
    isfinite(cost) || throw(DomainError(_expand(problem.parameters, q),
        "the model gives no usable values at the starting values; they must be finite, expected counts must not be negative, and densities must be positive"))
    problem.autodiff isa AutoForwardDiff && try
        _curvatures(problem, q, _steps(problem, q, _guess(q)))
    catch error
        error isa MethodError || rethrow()
        throw(ArgumentError("the model works only with Float64 numbers. Either pass autodiff=AutoFiniteDiff(), or create arrays inside the model with the number type of the parameters, for example similar(x, typeof(p.a))"))
    end
    return nothing
end

"""Cost Q at the free parameters; `Inf` where the model gives no usable value."""
function _objective(problem::FitProblem, q::Vector{Float64})
    p = _expand(problem.parameters, q)
    cost = 0.0
    for term in problem.terms
        cost += (term isa CostTerm ? _cost(term, p) : sum(abs2, _residual(term, _mean(term, p))))::Float64
    end
    return isfinite(cost) ? cost : Inf
end

"""Gradient and curvature of Q with respect to the free parameters."""
function _curvatures(problem::FitProblem, q::Vector{Float64}, steps::Steps)
    k = length(q)
    g, H = zeros(k), zeros(k, k)
    for term in problem.terms
        if term isa ResidualTerm
            mean = z -> _mean(term, _expand(problem.parameters, z))
            gi, Hi = _curvature(term, mean(q), _jacobian(problem.autodiff, mean, q, steps),
                () -> _second_derivatives(problem.autodiff, mean, q, steps))
        else
            cost = z -> [_cost(term, _expand(problem.parameters, z))]
            gi = vec(_jacobian(problem.autodiff, cost, q, steps))
            Hi = reshape(_second_derivatives(problem.autodiff, cost, q, steps), k, k)
        end
        g .+= gi
        H .+= Hi
    end
    return g, H
end

"""
    objective(problem::FitProblem) -> function

The cost as a function of all parameters, in the form of `p0` or as a vector. It equals
`-2 log L` up to a constant, or the sum of squares if the size of the errors is estimated.
Use it to search for good starting values with a derivative-free global optimizer, and
finish with `solve(problem; start)`.
"""
function objective(problem::FitProblem)
    parameters = problem.parameters
    return p -> _objective(problem, _parameter_values(parameters, p)[parameters.free])
end
