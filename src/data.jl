abstract type FitData end

function _coordinates(x, n::Int, name)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    length(x) == n || throw(DimensionMismatch("x has $(length(x)) values, $name has $n"))
    return eltype(x) <: Real ? _float_vector("x", x) : collect(x)
end

"""
    XYData(x, y; sigma_y, cov_y, whitening, absolute_sigma=true)

Measured points with Gaussian errors in `y`.

  - `sigma_y`: standard uncertainty of `y`, one number or one per point.
  - `cov_y`: covariance matrix of `y`, dense or sparse. Together with `sigma_y`
    the two are independent contributions and add up.
  - `whitening`: a [`WhiteningOperator`](@ref) instead of a matrix.
  - `absolute_sigma=false`: only the ratios of the uncertainties are known.

Without uncertainties, or with `absolute_sigma=false`, the common size of the
errors is estimated from the scatter around the fitted curve. There is then no
goodness-of-fit test.
"""
struct XYData <: FitData
    x::Vector
    y::Vector{Float64}
    noise::Noise
end

function XYData(x, y; sigma_y=nothing, cov_y=nothing, whitening=nothing, absolute_sigma::Bool=true)
    values = _float_vector("y", y)
    noise = Noise(length(values); sigma=sigma_y, covariance=cov_y, whitening, absolute=absolute_sigma)
    return XYData(_coordinates(x, length(values), "y"), values, noise)
end

"""
    CountData(x, counts)

Independent Poisson counts. The model returns the expected count at each `x`.
"""
struct CountData <: FitData
    x::Vector
    counts::Vector{Float64}
    function CountData(x, counts)
        values = _counts(counts)
        return new(_coordinates(x, length(values), "counts"), values)
    end
end

function _counts(counts)
    values = _float_vector("counts", counts)
    all(>=(0), values) || throw(DomainError(counts, "counts must not be negative"))
    return values
end

"""
    HistogramData(edges, counts)

Poisson counts in bins. The model returns the expected number of events per unit
of `x`; it is integrated over each bin.
"""
struct HistogramData <: FitData
    edges::Vector{Float64}
    counts::Vector{Float64}
    function HistogramData(edges, counts)
        limits, values = _float_vector("edges", edges), _counts(counts)
        length(limits) == length(values) + 1 ||
            throw(DimensionMismatch("$(length(values)) bins need $(length(values) + 1) edges, got $(length(limits))"))
        all(>(0), diff(limits)) || throw(DomainError(edges, "edges must be strictly increasing"))
        return new(limits, values)
    end
end

"""
    EventData(events)
    EventData(events; extended=true, domain=(a, b))

Individual events, not binned. The model returns the normalized probability
density at each event. With `extended=true` it returns the expected number of
events per unit of `x` instead, and the total over `domain` is fitted as well.
"""
struct EventData <: FitData
    events::Vector
    domain::Union{Nothing, Tuple{Float64, Float64}}
end

function EventData(events::AbstractVector; extended::Bool=false, domain=nothing)
    isempty(events) && throw(ArgumentError("events must not be empty"))
    values = eltype(events) <: Real ? _float_vector("events", events) : collect(events)
    extended == (domain !== nothing) ||
        throw(ArgumentError("extended=true and domain=(a, b) belong together"))
    extended || return EventData(values, nothing)
    a, b = Float64.(domain)
    isfinite(a) && isfinite(b) && a < b || throw(DomainError(domain, "domain must be a finite interval (a, b) with a < b"))
    all(v -> a <= v <= b, values) || throw(DomainError(domain, "domain does not contain all events"))
    return EventData(values, (a, b))
end

"""
    CustomCost(cost; nobs)

A complete `-2 log L`, given as `cost(p)`, for `nobs` observations. Outside the
allowed range of the parameters `cost` may return `Inf`. It must be smooth at
the minimum.
"""
struct CustomCost <: FitData
    cost::Any
    nobs::Int
    function CustomCost(cost; nobs::Integer)
        nobs > 0 || throw(DomainError(nobs, "nobs must be positive"))
        return new(cost, nobs)
    end
end
