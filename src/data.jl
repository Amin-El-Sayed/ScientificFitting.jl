abstract type FitData end

function _coordinates(x, n::Int, name)
    x isa AbstractVector ||
        throw(ArgumentError("x must be a vector; for several coordinates use a vector of tuples"))
    length(x) == n || throw(DimensionMismatch("x has $(length(x)) values, $name has $n"))
    return _points("x", x)
end

_points(name, x) = any(v -> v isa Union{Real, Missing}, x) ? _float_vector(name, x) : collect(x)

"""
    XYData(x, y; sigma_y, sigma_x, cov_y, cov_x, whitening, relative_sigma_y, absolute_sigma=true)

Measured points with Gaussian errors in `y` and, if given, in `x`.

  - `sigma_y`: standard uncertainty of `y`, one number or one per point.
  - `cov_y`: covariance matrix of `y`, dense or sparse. Together with `sigma_y`
    the two are independent contributions and add up.
  - `whitening`: a [`WhiteningOperator`](@ref) instead of a matrix.
  - `sigma_x`, `cov_x`: standard uncertainty or covariance matrix of the measured `x`.
    The errors act through the slope of the model, which must be nearly straight over
    `sigma_x`. They also need an uncertainty of `y`.
  - `relative_sigma_y`: standard uncertainty as a fraction of the model value, such as
    `0.03` for a 3 % calibration-type error of each point. Adds to `sigma_y`.
  - `absolute_sigma=false`: only the ratios of the uncertainties are known.

Without uncertainties, or with `absolute_sigma=false`, the common size of the
errors is estimated from the scatter around the fitted curve. There is then no
goodness-of-fit test, and priors are not possible.
"""
struct XYData <: FitData
    x::Vector
    y::Vector{Float64}
    noise::Noise
    variance_x::Union{Nothing, Vector{Float64}, Matrix{Float64}}
    relative::Union{Nothing, Vector{Float64}}
    XYData(x::Vector, y::Vector{Float64}, noise::Noise, variance_x, relative) = new(x, y, noise, variance_x, relative)
end

function XYData(x, y; sigma_y=nothing, sigma_x=nothing, cov_y=nothing, cov_x=nothing, whitening=nothing,
        relative_sigma_y=nothing, absolute_sigma::Bool=true)
    values = _float_vector("y", y)
    n = length(values)
    x = _coordinates(x, n, "y")
    noise = Noise(n; sigma=sigma_y, covariance=cov_y, whitening, absolute=absolute_sigma)
    variance_x = nothing
    if sigma_x !== nothing || cov_x !== nothing
        x isa Vector{Float64} || throw(ArgumentError("sigma_x and cov_x need real numbers as x"))
        whitening === nothing || throw(ArgumentError("whitening cannot be combined with sigma_x or cov_x; use cov_y"))
        sigma_y === cov_y === relative_sigma_y && throw(ArgumentError(
            "uncertainties of x need an uncertainty of y as well; if only x is uncertain, fit x as a function of y"))
        variance_x = sigma_x === nothing ? zeros(n) : _sigmas("the uncertainty of x", sigma_x, n) .^ 2
        cov_x === nothing || (variance_x = _covariance("the covariance of x", cov_x, n) + Diagonal(variance_x))
    end
    relative = nothing
    if relative_sigma_y !== nothing
        cov_y === cov_x === whitening && absolute_sigma || throw(ArgumentError(
            "relative_sigma_y can be combined with sigma_y and sigma_x, but not with cov_y, cov_x, whitening, or absolute_sigma=false"))
        relative = _sigmas("relative_sigma_y", relative_sigma_y, n)
    end
    return XYData(x, values, noise, variance_x, relative)
end

"""
    CountData(x, counts)

Independent Poisson counts. The model returns the expected count at each `x`.

`counts` are the numbers actually counted, not rates or background-subtracted
values: their statistical errors follow from the numbers themselves. Measuring times,
efficiencies and background belong into the model.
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
    all(v -> v >= 0 && isinteger(v), values) || throw(DomainError(counts,
        "counts must be the whole numbers actually counted; put measuring time, normalization, and background into the model"))
    return values
end

"""
    HistogramData(edges, counts)

Poisson counts in bins. The model returns the expected number of events per unit
of `x`; it is integrated over each bin. `counts` are raw counts, as for
[`CountData`](@ref).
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

A density that is not normalized for every value of the parameters gives a
meaningless fit without `extended=true`.
"""
struct EventData <: FitData
    events::Vector
    domain::Union{Nothing, Tuple{Float64, Float64}}
    EventData(events::Vector, domain::Union{Nothing, Tuple{Float64, Float64}}, ::Val{:checked}) = new(events, domain)
end

function EventData(events::AbstractVector; extended::Bool=false, domain=nothing)
    isempty(events) && throw(ArgumentError("events must not be empty"))
    values = _points("events", events)
    extended == (domain !== nothing) ||
        throw(ArgumentError("extended=true and domain=(a, b) belong together"))
    extended || return EventData(values, nothing, Val(:checked))
    a, b = Float64.(domain)
    isfinite(a) && isfinite(b) && a < b || throw(DomainError(domain, "domain must be a finite interval (a, b) with a < b"))
    all(v -> a <= v <= b, values) || throw(DomainError(domain, "domain does not contain all events"))
    return EventData(values, (a, b), Val(:checked))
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
