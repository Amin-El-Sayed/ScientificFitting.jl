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

function _curvature(term::ResidualTerm, m, J, D)
    Jr = _residual_jacobian(term, m, J)
    return 2 .* (Jr' * _residual(term, m)), 2 .* (Jr' * Jr)
end

"""
The user's model behind an untyped field. Every fit shares one compiled solver; a new
model costs one dynamic call per evaluation instead of a recompilation.
"""
struct Model
    f::Any
    shape::Any
end

# The solver may try parameters outside the domain of a log or sqrt. NaN makes it turn back.
function _call(f, shape, arguments...)
    try
        return f(shape(first(arguments)), Base.tail(arguments)...)
    catch error
        error isa DomainError ? NaN : rethrow()
    end
end

function (model::Model)(p::AbstractVector{T}, x::Vector{X}) where {T, X}
    V = X <: Real ? promote_type(T, X) : T
    # Copies protect data and results from models that change or reuse arrays.
    values = _call(model.f, model.shape, p, copy(x))
    values === NaN && return fill(V(NaN), length(x))
    values isa AbstractVector || throw(ArgumentError(
        "the model must return one value per element of x, but returned a $(typeof(values)); use broadcasting, for example @. p.a * x + p.b"))
    length(values) == length(x) ||
        throw(DimensionMismatch("the model returned $(length(values)) values for $(length(x)) values of x; it is called as f(p, x)"))
    return collect(V, values)::Vector{V}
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
_constant(term::GaussianTerm) = length(term.y) * log(2π) + term.noise.logdet
_nobs(term::GaussianTerm) = length(term.y)
_nevents(term::GaussianTerm) = length(term.y)

# Errors in x and y. The unknown true x are eliminated to first order in the errors,
# which leaves the covariance V = V_y + S V_x S with the slopes S = diag(df/dx). What
# remains of the normalization is log det V_y + log det V_x and does not depend on the
# parameters; adding log det V would bias the slope towards zero. Here `m` holds the
# model values followed by the slopes.
struct ErrorsInXTerm{A <: Union{Vector{Float64}, Matrix{Float64}}} <: ResidualTerm
    model::Model
    x::Vector{Float64}
    y::Vector{Float64}
    noise::Noise
    variance_y::A
    variance_x::A
    autodiff::AbstractADType
end
function ErrorsInXTerm(model, data::XYData, autodiff)
    vy, vx = _variance(data.noise.whitener), data.variance_x
    vy isa Vector && vx isa Vector || ((vy, vx) = (_matrix(vy), _matrix(vx)))
    return ErrorsInXTerm(model, data.x, data.y, data.noise, vy, vx, autodiff)
end
_matrix(v::Vector) = Matrix(Diagonal(v))
_matrix(V::Matrix) = V
_sigma(v::Vector) = sqrt.(v)
_sigma(V::Matrix) = sqrt.(diag(V))

function _mean(term::ErrorsInXTerm, p)
    f, slope = _values_and_slopes(term.autodiff, x -> term.model(p, x), term.x, _sigma(term.variance_x))
    return [f; slope]
end
_split(term::ErrorsInXTerm, M) = (n = length(term.y); (selectdim(M, 1, 1:n), selectdim(M, 1, (n + 1):2n)))
_residual(term::ErrorsInXTerm, m) = ((f, slope) = _split(term, m); _factor(term, slope) \ (term.y .- f))
_factor(term::ErrorsInXTerm{Vector{Float64}}, slope) = Diagonal(sqrt.(term.variance_y .+ slope .^ 2 .* term.variance_x))
_factor(term::ErrorsInXTerm{Matrix{Float64}}, slope) =
    cholesky(Symmetric(term.variance_y .+ slope .* term.variance_x .* slope')).L

function _residual_jacobian(term::ErrorsInXTerm{Vector{Float64}}, m, J)
    (_, slope), (Jf, Js) = _split(term, m), _split(term, J)
    L, r = _factor(term, slope).diag, _residual(term, m)
    return -Jf ./ L .- r .* slope .* term.variance_x ./ L .^ 2 .* Js
end
# From V = L L': dL = L * P(inv(L) dV inv(L)'), where P keeps the lower triangle and half the diagonal.
function _residual_jacobian(term::ErrorsInXTerm{Matrix{Float64}}, m, J)
    (_, slope), (Jf, Js) = _split(term, m), _split(term, J)
    L, r = _factor(term, slope), _residual(term, m)
    Jr = -(L \ Jf)
    for j in axes(J, 2)
        half = Js[:, j] .* term.variance_x .* slope'
        A = L \ (half .+ half') / L'
        Jr[:, j] .-= LowerTriangular(A) * r .- diag(A) .* r ./ 2
    end
    return Jr
end
_constant(term::ErrorsInXTerm) = 2length(term.y) * log(2π) + term.noise.logdet + _logdet(term.variance_x)
_logdet(v::Vector) = sum(log, v)
_logdet(V::Matrix) = logdet(cholesky(Symmetric(V)))
_nobs(term::ErrorsInXTerm) = length(term.y)
_nevents(term::ErrorsInXTerm) = length(term.y)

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

# Integrals of the model over bins, by Gauss-Legendre quadrature with all nodes in one
# model call. A bin may consist of several intervals; `bin[i]` is the bin of interval i.
struct IntegralMean
    model::Model
    edges::Vector{Float64}
    bin::Vector{Int}
    nodes::Vector{Float64}
    weights::Matrix{Float64}      # (node, interval)
end
function IntegralMean(model::Model, edges::Vector{Float64}, bin::Vector{Int}, order::Int=QUADRATURE_ORDER)
    t, w = gauss(order)
    half = diff(edges) ./ 2
    center = @views (edges[1:(end - 1)] .+ edges[2:end]) ./ 2
    return IntegralMean(model, edges, bin, vec(center' .+ t .* half'), w .* half')
end
function _interval_integrals(mean::IntegralMean, p)
    density = reshape(mean.model(p, mean.nodes), size(mean.weights))
    all(>=(0), density) || return fill(eltype(density)(NaN), size(density, 2))
    return vec(sum(mean.weights .* density; dims=1))
end
function _per_bin(mean::IntegralMean, integrals)
    total = zeros(eltype(integrals), last(mean.bin))
    for (bin, integral) in zip(mean.bin, integrals)
        total[bin] += integral
    end
    return total
end
(mean::IntegralMean)(p) = _per_bin(mean, _interval_integrals(mean, p))

"""
The same integrals with every interval halved whose error matters, that is, exceeds a
thousandth of the counting error of its bin. Returns `mean` itself if there is none.
"""
function _refine(mean::IntegralMean, p)
    fine = _interval_integrals(IntegralMean(mean.model, mean.edges, mean.bin, 2QUADRATURE_ORDER), p)
    counting_error = sqrt.(max.(_per_bin(mean, fine), 1))[mean.bin]
    poor = findall(abs.(fine .- _interval_integrals(mean, p)) .> 1e-3 .* counting_error)
    isempty(poor) && return mean
    middle = (mean.edges[poor] .+ mean.edges[poor .+ 1]) ./ 2
    return IntegralMean(mean.model, sort([mean.edges; middle]), sort([mean.bin; mean.bin[poor]]))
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
_constant(term::PriorTerm) = length(term.indices) * log(2π) + (term.factor === nothing ?
    2log((term.prior.minus[1] + term.prior.plus[1]) / 2) : logdet(term.factor))
_nobs(term::PriorTerm) = length(term.indices)
_nevents(term::PriorTerm) = length(term.indices)

# -2 log L of single events. A density that is not positive at an event, or negative
# anywhere in the domain, is impossible. The cost is infinite there and the solver turns back.
struct EventTerm <: CostTerm
    model::Model
    events::Vector
    total::Union{Nothing, IntegralMean}
end
function _cost(term::EventTerm, p::AbstractVector{T}) where {T}
    cost = zero(T)
    for density in term.model(p, term.events)
        density > 0 || return T(Inf)
        cost -= 2log(density)
    end
    term.total === nothing && return cost
    total = term.total(p)
    return only(total) >= 0 ? cost + 2only(total) : T(Inf)
end
_constant(term::EventTerm) = 0.0
_nobs(term::EventTerm) = length(term.events)
_nevents(term::EventTerm) = length(term.events)

# The uncertainty of y grows with the model value. The normalization log det V_y then
# depends on the parameters, so the cost is no sum of squares.
struct RelativeNoiseTerm <: CostTerm
    model::Model
    x::Vector
    y::Vector{Float64}
    variance_y::Vector{Float64}
    relative::Vector{Float64}
    variance_x::Union{Nothing, Vector{Float64}}
    autodiff::AbstractADType
end
function _values_and_variances(term::RelativeNoiseTerm, p::AbstractVector{T}) where {T}
    if term.variance_x === nothing
        f = term.model(p, term.x)
        vy = @. term.variance_y + (term.relative * f)^2
        return f, vy, vy
    end
    f, slope = _values_and_slopes(term.autodiff, x -> term.model(p, x), term.x, sqrt.(term.variance_x))
    vy = @. term.variance_y + (term.relative * f)^2
    return f, vy, vy .+ slope .^ 2 .* term.variance_x
end
function _cost(term::RelativeNoiseTerm, p)
    f, vy, v = _values_and_variances(term, p)
    return sum(@. (term.y - f)^2 / v + log(vy))
end
function _constant(term::RelativeNoiseTerm)
    n = length(term.y)
    return term.variance_x === nothing ? n * log(2π) : 2n * log(2π) + sum(log, term.variance_x)
end
_nobs(term::RelativeNoiseTerm) = length(term.y)
_nevents(term::RelativeNoiseTerm) = length(term.y)

struct CustomTerm <: CostTerm
    cost::Any
    shape::Any
    nobs::Int
end
_cost(term::CustomTerm, p::AbstractVector{T}) where {T} = convert(T, _call(term.cost, term.shape, p))::T
_constant(term::CustomTerm) = 0.0
_nobs(term::CustomTerm) = term.nobs
_nevents(term::CustomTerm) = term.nobs

const QUADRATURE_ORDER = 10
const DOMAIN_INTERVALS = 64

function _term(model, data::XYData, autodiff)
    if data.relative !== nothing
        absolute = data.noise.scale == :unknown ? zeros(length(data.y)) : _variance(data.noise.whitener)
        return RelativeNoiseTerm(model, data.x, data.y, absolute, data.relative, data.variance_x, autodiff)
    end
    data.variance_x === nothing && return GaussianTerm(model, data.x, data.y, data.noise)
    return ErrorsInXTerm(model, data, autodiff)
end
_term(model, data::CountData, _) = PoissonTerm(CountMean(model, data.x), data.counts)
_term(model, data::HistogramData, _) = PoissonTerm(IntegralMean(model, data.edges, collect(eachindex(data.counts))), data.counts)
function _term(model, data::EventData, _)
    data.domain === nothing && return EventTerm(model, data.events, nothing)
    # Half of the intervals follow the events, so that they are fine where a peak is.
    even = range(data.domain...; length=DOMAIN_INTERVALS ÷ 2 + 1)
    dense = sort(data.events)[round.(Int, range(1, length(data.events); length=DOMAIN_INTERVALS ÷ 2))]
    edges = sort!(unique([even; dense]))
    return EventTerm(model, data.events, IntegralMean(model, edges, ones(Int, length(edges) - 1)))
end

_refine(term::Term, p) = term
function _refine(term::PoissonTerm, p)
    term.mean isa IntegralMean || return term
    mean = _refine(term.mean, p)
    return mean === term.mean ? term : PoissonTerm(mean, term.counts)
end
function _refine(term::EventTerm, p)
    term.total === nothing && return term
    total = _refine(term.total, p)
    return total === term.total ? term : EventTerm(term.model, term.events, total)
end

# Mean and variance of a term's squared residuals if the fit is right. They are 1 and 2
# per Gaussian observation. The Poisson deviance differs for small expected counts.
_moments(term::Term, p) = (_nobs(term), 2_nobs(term))
_moments(term::PoissonTerm, p) = mapreduce(_deviance_moments, .+, _mean(term, p))
function _deviance_moments(m)
    m > 500 && return (1 + 1 / 6m, 2 + 2 / 3m)
    probability = exp(-m)
    first, second = probability * 2m, probability * (2m)^2
    for n in 1:ceil(Int, m + 12sqrt(m) + 30)
        probability *= m / n
        deviance = _deviance(n, m)
        first += probability * deviance
        second += probability * deviance^2
    end
    return (first, second - first^2)
end

# What a result reports per observation: the expected value and the weighted residual.
_expected(term::Term, p) = _mean(term, p)
_expected(term::Union{ErrorsInXTerm, RelativeNoiseTerm}, p) = term.model(p, term.x)
_pull(term::ResidualTerm, p) = _residual(term, _mean(term, p))
_pull(term::RelativeNoiseTerm, p) = ((f, _, v) = _values_and_variances(term, p); (term.y .- f) ./ sqrt.(v))

# Errors in x and relative errors can produce side minima far from the data. The fit
# with constant errors in y alone leads into the right valley.
_simplified(term::Term) = term
_simplified(term::ErrorsInXTerm) = GaussianTerm(term.model, term.x, term.y, term.noise)
function _simplified(term::RelativeNoiseTerm)
    variance = @. term.variance_y + term.relative^2 * $(sum(abs2, term.y) / length(term.y))
    return GaussianTerm(term.model, term.x, term.y, Noise(1 ./ sqrt.(variance), sum(log, variance), :absolute))
end
