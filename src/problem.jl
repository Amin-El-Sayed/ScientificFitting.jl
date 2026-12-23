"""
    FitProblem(model, p0, data; bounds=(;), fixed=(), priors=(), autodiff=AutoForwardDiff())
    FitProblem(models, p0, datasets; ...)
    FitProblem(cost::CustomCost, p0; ...)

A model, starting values, and data, ready for [`solve`](@ref).

  - `model(p, x)` takes the parameters first and returns one value per element of
    `x`. `p` has the form of `p0`: with `p0 = (A=1.0, tau=2.0)` the model reads
    `p.A` and `p.tau`; with `p0 = [1.0, 2.0]` it reads `p[1]` and `p[2]`.
  - Several models and data sets are fitted together. They share all parameters.
  - `bounds`: limits per parameter, `(tau=(0, Inf),)`.
  - `fixed`: names of parameters held at their value in `p0`, `(:A,)`.
  - `priors`: one [`Prior`](@ref) or several.
  - `autodiff=AutoFiniteDiff()` is needed for models that accept only `Float64`.

If `p0` is a vector, `bounds`, `fixed` and `priors` use indices, for example
`bounds=[2 => (0, Inf)]`.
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
        bounds=(;), fixed=(), priors=(), autodiff::Union{AutoForwardDiff, AutoFiniteDiff}=AutoForwardDiff())
    length(models) == length(datasets) && !isempty(datasets) ||
        throw(DimensionMismatch("got $(length(models)) models for $(length(datasets)) data sets"))
    all(d -> d isa FitData, datasets) || throw(ArgumentError(
        "data must be XYData, CountData, HistogramData, or EventData, for example XYData(x, y; sigma_y=0.1)"))
    parameters = Parameters(p0, bounds, fixed)
    isempty(parameters.free) && throw(ArgumentError("all parameters are fixed; there is nothing to fit"))
    terms = Term[data isa CustomCost ? CustomTerm(data.cost, parameters.shape, data.nobs) :
                 _term(Model(model, parameters.shape), data) for (model, data) in zip(models, datasets)]
    for prior in (priors isa Prior ? (priors,) : priors)
        push!(terms, PriorTerm(parameters.names, prior))
    end
    problem = FitProblem(parameters, collect(FitData, datasets), terms, _scale_known(terms), autodiff)
    _check_start(problem)
    return problem
end

# A scale taken from the scatter is a single number in the unit of y. It cannot be
# weighed against anything that has an absolute scale of its own.
function _scale_known(terms)
    unknown = [term isa GaussianTerm && !term.noise.absolute for term in terms]
    any(unknown) || return true
    all(unknown) || throw(ArgumentError(
        "without absolute uncertainties of y the fit cannot be combined with priors, counts, or data sets that have them, because the result would depend on the unit of y; give sigma_y"))
    return false
end

function _check_start(problem::FitProblem)
    q = problem.parameters.start[problem.parameters.free]
    cost = try
        _objective(problem, q)
    catch error
        error isa Union{DimensionMismatch, ArgumentError} && rethrow()
        throw(ArgumentError(
            "the model failed at the starting values p0 with $(typeof(error)); models take the parameters first, f(p, x)"))
    end
    isfinite(cost) || throw(DomainError(problem.parameters.start,
        "the cost is not finite at the starting values p0; choose p0 so that the model is finite, expected counts are not negative, and densities are positive at the data"))
    return nothing
end

_residuals(problem) = Iterators.filter(term -> term isa ResidualTerm, problem.terms)
_costs(problem) = Iterators.filter(term -> term isa CostTerm, problem.terms)

"""Cost Q at the free parameters; `Inf` where the model gives no usable value."""
function _objective(problem::FitProblem, q::AbstractVector{T}) where {T}
    p = _expand(problem.parameters, q)
    cost = zero(T)
    for term in problem.terms
        cost += (term isa CostTerm ? _cost(term, p) : sum(abs2, _residual(term, _mean(term, p))))::T
    end
    return isfinite(cost) ? cost : T(Inf)
end

"""Gradient and curvature of Q with respect to the free parameters."""
function _curvatures(problem::FitProblem, q::Vector{Float64}, sigma::Vector{Float64})
    k = length(q)
    g, H = zeros(k), zeros(k, k)
    for term in problem.terms
        if term isa ResidualTerm
            mean = z -> _mean(term, _expand(problem.parameters, z))
            gi, Hi = _curvature(term, mean(q), _jacobian(problem.autodiff, mean, q, sigma),
                () -> _second_derivatives(problem.autodiff, mean, q, sigma))
        else
            cost = z -> [_cost(term, _expand(problem.parameters, z))]
            gi = vec(_jacobian(problem.autodiff, cost, q, sigma))
            Hi = reshape(_second_derivatives(problem.autodiff, cost, q, sigma), k, k)
        end
        g .+= gi
        H .+= Hi
    end
    return g, H
end

"""
    objective(problem::FitProblem) -> function

The minimized cost as a function of the free parameters, for use with other
minimizers. It equals `-2 log L` up to a constant.
"""
objective(problem::FitProblem) = q -> _objective(problem, collect(float(eltype(q)), q))
