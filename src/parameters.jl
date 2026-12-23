const ParameterKey = Union{Symbol, Integer}

function _float_vector(name, v)
    values = v isa Real ? [v] : v
    values isa Union{AbstractVector, Tuple} && all(x -> x isa Real, values) ||
        throw(ArgumentError("$name must be a vector of real numbers without missing values"))
    all(isfinite, values) || throw(DomainError(v, "$name must contain only finite numbers"))
    return collect(Float64, values)
end

"""
    Prior(name, mean, sigma)
    Prior(name, mean, (minus, plus))
    Prior(names, means, covariance)

An independent earlier measurement of one or several parameters, added to the
fit as extra observations. The second form has different standard uncertainties
below and above `mean`; the third takes the covariance matrix of several
parameters. Parameters are given by name, or by index if `p0` is a vector.

The standard error of a parameter with an asymmetric prior uses the width of the side
on which the fitted value lies.
"""
struct Prior
    keys::Vector{ParameterKey}
    mean::Vector{Float64}
    below::Noise                  # applies to values below the mean
    above::Noise
end

Prior(key::ParameterKey, mean::Real, sigma::Real) = Prior(key, mean, (sigma, sigma))
function Prior(key::ParameterKey, mean::Real, (minus, plus)::Tuple{Real, Real})
    below, above = (Noise(1; sigma, name="the prior") for sigma in (minus, plus))
    return Prior(ParameterKey[key], _float_vector("mean", mean), below, above)
end
function Prior(keys, means::AbstractVector, covariance::AbstractMatrix)
    length(keys) == length(means) ||
        throw(DimensionMismatch("$(length(means)) means for $(length(keys)) parameters"))
    noise = Noise(length(keys); covariance, name="the prior")
    return Prior(collect(ParameterKey, keys), _float_vector("means", means), noise, noise)
end

# Gives the model its parameters in the form of `p0`.
struct AsVector end
struct AsNamedTuple{names} end
(::AsVector)(p::AbstractVector) = p
(::AsNamedTuple{names})(p::AbstractVector) where {names} =
    NamedTuple{names}(ntuple(i -> p[i], Val(length(names))))

struct Parameters
    names::Vector{Symbol}
    shape::Any
    start::Vector{Float64}
    free::Vector{Int}
    lower::Vector{Float64}        # bounds of the free parameters
    upper::Vector{Float64}
end

_names_and_shape(p0::NamedTuple) = collect(Symbol, keys(p0)), AsNamedTuple{keys(p0)}()
_names_and_shape(p0::AbstractVector) = [Symbol(:p, i) for i in eachindex(p0)], AsVector()

function Parameters(p0, bounds, fixed)
    p0 isa Union{NamedTuple, AbstractVector} || throw(ArgumentError(
        "p0 must be a NamedTuple such as (A=1.0, tau=2.0) or a vector, got $(typeof(p0))"))
    all(v -> v isa Real, values(p0)) || throw(ArgumentError("every value in p0 must be a real number"))
    isempty(p0) && throw(ArgumentError("p0 must contain at least one parameter"))
    names, shape = _names_and_shape(p0)
    start = _float_vector("p0", values(p0))
    lower, upper = fill(-Inf, length(start)), fill(Inf, length(start))
    entries = bounds isa Union{NamedTuple, AbstractDict} ? pairs(bounds) : bounds
    shape_ok = applicable(iterate, entries) && !(entries isa Pair) && all(_is_bound, entries)
    shape_ok || throw(ArgumentError(
        "bounds must look like (tau=(0, Inf),), with the comma at the end, or [2 => (0, Inf)] for a vector p0"))
    for (key, limits) in entries
        i = _index(names, shape, key)
        lo, hi = Float64.(limits)
        lo < hi || throw(DomainError(limits, "the lower bound of $(names[i]) must be below the upper bound"))
        lo <= start[i] <= hi || throw(DomainError(start[i], "p0 for $(names[i]) lies outside its bounds $limits"))
        lower[i], upper[i] = lo, hi
    end
    keys_held = fixed isa ParameterKey ? (fixed,) : fixed
    keys_held isa Union{Tuple, AbstractVector} && all(key -> key isa ParameterKey && !(key isa Bool), keys_held) ||
        throw(ArgumentError("fixed takes parameter names, for example fixed=(:tau,); the value is the one in p0"))
    held = [_index(names, shape, key) for key in keys_held]
    free = setdiff(eachindex(start), held)
    return Parameters(names, shape, start, free, lower[free], upper[free])
end

# Names for a NamedTuple p0, indices for a vector. A mix could silently mean another parameter.
_index(names, ::AsNamedTuple, key::Symbol) = _index(names, key)
_index(names, ::AsVector, key::Integer) = _index(names, key)
_index(names, shape, key) = throw(ArgumentError(shape isa AsVector ?
    "p0 is a vector, so parameters are given by index, not by $(repr(key))" :
    "p0 has names, so parameters are given by name, not by $(repr(key))"))

_is_bound(entry) = entry isa Pair && first(entry) isa ParameterKey &&
    last(entry) isa Union{Tuple, AbstractVector} && length(last(entry)) == 2 && all(v -> v isa Real, last(entry))

"""Parameter values given in the form of `p0`, as a vector."""
function _parameter_values(parameters::Parameters, values)
    if values isa NamedTuple
        issetequal(keys(values), parameters.names) || throw(ArgumentError(
            "start must have the parameters $(join(parameters.names, ", ")), got $(join(keys(values), ", "))"))
        values = [values[name] for name in parameters.names]
    end
    p = _float_vector("start", values)
    length(p) == length(parameters.start) ||
        throw(DimensionMismatch("start has $(length(p)) values for $(length(parameters.start)) parameters"))
    return p
end

function _index(names::Vector{Symbol}, key::Symbol)
    i = findfirst(==(key), names)
    i === nothing && throw(ArgumentError("no parameter named $key; the parameters are $(join(names, ", "))"))
    return i
end
function _index(names::Vector{Symbol}, key::Integer)
    checkbounds(Bool, names, key) || throw(ArgumentError("no parameter number $key; there are $(length(names))"))
    return Int(key)
end

"""Full parameter vector from the free ones; held parameters keep their start value."""
function _expand(parameters::Parameters, q::AbstractVector{T}) where {T}
    p = Vector{T}(parameters.start)
    p[parameters.free] .= q
    return p
end
