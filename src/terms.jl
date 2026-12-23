# The cost is Q(p) = sum of squared residuals + sum of cost terms. On the scale of
# -2 log L, so that one standard error raises Q by one. Q omits constants;
# `_constant` supplies them for the complete -2 log L.
#
# A ResidualTerm has a mean m(p), the only part that calls the model, and a residual
# r(m), so whitening always runs on Float64. `_curvature` returns the gradient of Q and
# the matrix whose inverse gives the covariance. For Gaussian errors that is the Fisher
# information 2J'J, as in every regression program. For counts and events it is the
# Hessian, as in Minuit; `D()` supplies the second derivatives of m for it.
abstract type Term end
abstract type ResidualTerm <: Term end
abstract type CostTerm <: Term end

"""
The user's model behind an untyped field. Every fit shares one compiled solver; a new
model costs one dynamic call per evaluation instead of a recompilation.
"""
struct Model
    f::Any
    shape::Any
end

_call(f, shape, p, x) = f(shape(p), x)

function (model::Model)(p::AbstractVector{T}, x::Vector{X}) where {T, X}
    values = _call(model.f, model.shape, p, x)
    values isa AbstractVector || throw(ArgumentError(
        "the model must return one value per element of x, but returned a $(typeof(values)); use broadcasting, for example @. p.a * x + p.b"))
    length(values) == length(x) ||
        throw(DimensionMismatch("the model returned $(length(values)) values for $(length(x)) values of x"))
    return convert(Vector{T}, values)::Vector{T}
end

struct GaussianTerm <: ResidualTerm
    model::Model
    x::Vector
    y::Vector{Float64}
    noise::Noise
end
_mean(term::GaussianTerm, p) = term.model(p, term.x)
_residual(term::GaussianTerm, m) = _whiten(term.noise, term.y .- m)
_residual_jacobian(term::GaussianTerm, m, J) = -_whiten(term.noise, J)
function _curvature(term::GaussianTerm, m, J, D)
    Jr = _whiten(term.noise, J)
    return -2 .* (Jr' * _residual(term, m)), 2 .* (Jr' * Jr)
end
_constant(term::GaussianTerm) = length(term.y) * log(2π) + term.noise.logdet
_nobs(term::GaussianTerm) = length(term.y)
_nevents(term::GaussianTerm) = length(term.y)

# Poisson counts as squared residuals: r = sign(n - m) * sqrt(deviance). With
# t = (m - n) / n the deviance is 2n * (t - log(1 + t)), evaluated without
# cancellation for m close to n.
struct PoissonTerm <: ResidualTerm
    mean::Any
    counts::Vector{Float64}
end
_mean(term::PoissonTerm, p::AbstractVector{T}) where {T} = term.mean(p)::Vector{T}
_deviance(n, m) = m < 0 ? Inf : n == 0 ? 2m : m == 0 ? Inf : -2n * log1pmx((m - n) / n)
_residual(term::PoissonTerm, m) = @. copysign(sqrt(_deviance(term.counts, m)), term.counts - m)
function _residual_derivative(n, m)
    # The slope is infinite only at m = 0; 1e-10 expected events are zero in practice.
    n == 0 && return -inv(sqrt(2max(m, 1e-10)))
    t = (m - n) / n
    abs(t) < 1e-6 && return -inv(sqrt(n)) * (1 - 2t / 3)
    return -abs(1 - n / m) / sqrt(_deviance(n, m))
end
_residual_jacobian(term::PoissonTerm, m, J) = _residual_derivative.(term.counts, m) .* J
function _curvature(term::PoissonTerm, m, J, D)
    n, k = term.counts, size(J, 2)
    slope = @. ifelse(n == 0, 2.0, 2 * (1 - n / m))
    bend = @. ifelse(n == 0, 0.0, 2n / m^2)
    return J' * slope, J' * (bend .* J) .+ reshape(reshape(D(), length(m), :)' * slope, k, k)
end
_constant(term::PoissonTerm) = 2sum(n -> n - xlogy(n, n) + loggamma(n + 1), term.counts)
_nobs(term::PoissonTerm) = length(term.counts)
_nevents(term::PoissonTerm) = sum(term.counts)

struct CountMean
    model::Model
    x::Vector
end
(mean::CountMean)(p) = mean.model(p, mean.x)

# Integral of the model over consecutive intervals, by Gauss-Legendre quadrature with
# all nodes in one model call.
struct IntervalMean
    model::Model
    nodes::Vector{Float64}
    weights::Matrix{Float64}      # (node, interval)
end
function IntervalMean(model::Model, edges::Vector{Float64}, order::Int)
    t, w = gauss(order)
    half = diff(edges) ./ 2
    center = @views (edges[1:(end - 1)] .+ edges[2:end]) ./ 2
    return IntervalMean(model, vec(center' .+ t .* half'), w .* half')
end
function (mean::IntervalMean)(p)
    density = reshape(mean.model(p, mean.nodes), size(mean.weights))
    return vec(sum(mean.weights .* density; dims=1))
end

struct PriorTerm <: ResidualTerm
    indices::Vector{Int}
    prior::Prior
    factor::Union{Nothing, Cholesky{Float64, Matrix{Float64}}}
end
function PriorTerm(names::Vector{Symbol}, prior::Prior)
    indices = [_index(names, key) for key in prior.keys]
    prior.covariance === nothing && return PriorTerm(indices, prior, nothing)
    issymmetric(prior.covariance) || throw(ArgumentError("the covariance of a prior must be symmetric"))
    factor = cholesky(Symmetric(prior.covariance); check=false)
    issuccess(factor) || throw(ArgumentError("the covariance of a prior must be positive definite"))
    return PriorTerm(indices, prior, factor)
end
_mean(term::PriorTerm, p) = p[term.indices]
function _prior_whiten(term::PriorTerm, m, r)
    term.factor === nothing || return term.factor.L \ r
    return r ./ (m[1] < term.prior.mean[1] ? term.prior.minus[1] : term.prior.plus[1])
end
_residual(term::PriorTerm, m) = _prior_whiten(term, m, term.prior.mean .- m)
_residual_jacobian(term::PriorTerm, m, J) = -_prior_whiten(term, m, J)
function _curvature(term::PriorTerm, m, J, D)
    Jr = _prior_whiten(term, m, J)
    return -2 .* (Jr' * _residual(term, m)), 2 .* (Jr' * Jr)
end
_constant(term::PriorTerm) = length(term.indices) * log(2π) + (term.factor === nothing ?
    2log((term.prior.minus[1] + term.prior.plus[1]) / 2) : logdet(term.factor))
_nobs(term::PriorTerm) = length(term.indices)
_nevents(term::PriorTerm) = length(term.indices)

# -2 log L of single events. A density that is not positive at an event is impossible,
# so the cost is infinite there and the solver turns back.
struct EventTerm <: CostTerm
    model::Model
    events::Vector
    total::Union{Nothing, IntervalMean}
end
function _cost(term::EventTerm, p::AbstractVector{T}) where {T}
    cost = zero(T)
    for density in term.model(p, term.events)
        density > 0 || return T(Inf)
        cost -= 2log(density)
    end
    return term.total === nothing ? cost : cost + 2sum(term.total(p))
end
_constant(term::EventTerm) = 0.0
_nobs(term::EventTerm) = length(term.events)
_nevents(term::EventTerm) = length(term.events)

struct CustomTerm <: CostTerm
    cost::Any
    shape::Any
    nobs::Int
end
_cost(term::CustomTerm, p::AbstractVector{T}) where {T} = convert(T, term.cost(term.shape(p)))::T
_constant(term::CustomTerm) = 0.0
_nobs(term::CustomTerm) = term.nobs
_nevents(term::CustomTerm) = term.nobs

const HISTOGRAM_ORDER = 10
const DOMAIN_INTERVALS = 64

_term(model, data::XYData) = GaussianTerm(model, data.x, data.y, data.noise)
_term(model, data::CountData) = PoissonTerm(CountMean(model, data.x), data.counts)
_term(model, data::HistogramData) = PoissonTerm(IntervalMean(model, data.edges, HISTOGRAM_ORDER), data.counts)
function _term(model, data::EventData)
    data.domain === nothing && return EventTerm(model, data.events, nothing)
    edges = collect(range(data.domain...; length=DOMAIN_INTERVALS + 1))
    return EventTerm(model, data.events, IntervalMean(model, edges, HISTOGRAM_ORDER))
end
