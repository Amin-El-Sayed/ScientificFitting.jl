# Derivatives with respect to the free parameters q, by dual numbers or by differences.

"""
Where and how far apart differences are taken. `unit` holds the standard error of each
parameter with the others fixed, so steps do not depend on the units of parameters.
`magnitude` is the largest ratio of a value to its error; rounding affects a difference
over one unit by about `eps() * magnitude`.
"""
struct Steps
    unit::Vector{Float64}
    magnitude::Float64
    lower::Vector{Float64}
    upper::Vector{Float64}
end

_relative_step(steps::Steps, exponent, smallest) = max((eps() * steps.magnitude)^exponent, smallest)
"""Step, and the center next to `q[j]` for which center and both neighbors respect the bounds."""
function _stencil(steps::Steps, q, j, exponent, smallest)
    h = min(steps.unit[j] * _relative_step(steps, exponent, smallest), (steps.upper[j] - steps.lower[j]) / 2)
    return h, clamp(q[j], steps.lower[j] + h, steps.upper[j] - h)
end

"""Rounding error of a first derivative, in units of one standard error."""
_derivative_noise(::AutoForwardDiff, steps::Steps) = eps() * steps.magnitude
_derivative_noise(::AutoFiniteDiff, steps::Steps) = eps() * steps.magnitude / _relative_step(steps, 1 / 3, 1e-3)

# Derivatives nest in a fixed order: parameters, then x, then whatever the model
# differentiates itself. ForwardDiff orders its own tags by a counter that restarts in
# every session, so precompiled code needs this order explicitly.
struct ParameterTag end
struct SlopeTag end
ForwardDiff.:≺(::Type{ParameterTag}, ::Type{<:ForwardDiff.Tag}) = true
ForwardDiff.:≺(::Type{<:ForwardDiff.Tag}, ::Type{ParameterTag}) = false
ForwardDiff.:≺(::Type{ParameterTag}, ::Type{ParameterTag}) = false
ForwardDiff.:≺(::Type{SlopeTag}, ::Type{<:ForwardDiff.Tag}) = true
ForwardDiff.:≺(::Type{<:ForwardDiff.Tag}, ::Type{SlopeTag}) = false
ForwardDiff.:≺(::Type{SlopeTag}, ::Type{SlopeTag}) = false
ForwardDiff.:≺(::Type{ParameterTag}, ::Type{SlopeTag}) = true
ForwardDiff.:≺(::Type{SlopeTag}, ::Type{ParameterTag}) = false

function _jacobian(::AutoForwardDiff, f, q, steps)
    config = ForwardDiff.JacobianConfig(f, q, ForwardDiff.Chunk(q), ParameterTag())
    return ForwardDiff.jacobian(f, q, config, Val(false))
end

function _jacobian(::AutoFiniteDiff, f, q, steps)
    columns = map(eachindex(q)) do j
        h, center = _stencil(steps, q, j, 1 / 3, 1e-3)
        above, below = f(_with(q, j => center + h)), f(_with(q, j => center - h))
        t = (q[j] - center) / h
        t == 0 && return (above .- below) ./ 2h
        # Slope at q[j] of the parabola through the three points.
        return ((t + 0.5) .* above .+ (t - 0.5) .* below .- 2t .* f(_with(q, j => center))) ./ h
    end
    return reduce(hcat, columns)
end

"""Model values and their slopes with respect to `x`. Each value may depend only on its own `x`."""
function _values_and_slopes(::AutoForwardDiff, f, x, sigma_x)
    duals = f(ForwardDiff.Dual{SlopeTag}.(x, 1.0))
    return ForwardDiff.value.(SlopeTag, duals), ForwardDiff.partials.(SlopeTag, duals, 1)
end
function _values_and_slopes(::AutoFiniteDiff, f, x, sigma_x)
    h = sigma_x ./ 100
    return f(x), (f(x .+ h) .- f(x .- h)) ./ 2h
end

"""Second derivatives of a vector function: element `[i, j, l]` is `d²f[i] / dq[j] dq[l]`."""
function _second_derivatives(ad::AutoForwardDiff, f, q, steps)
    J = _jacobian(ad, z -> vec(_jacobian(ad, f, z, steps)), q, steps)
    return reshape(J, :, length(q), length(q))
end

function _second_derivatives(::AutoFiniteDiff, f, q, steps)
    k = length(q)
    stencils = [_stencil(steps, q, j, 1 / 4, 1e-2) for j in 1:k]
    h, c = first.(stencils), last.(stencils)
    center = f(c)
    D = Array{Float64}(undef, length(center), k, k)
    for j in 1:k
        D[:, j, j] = (f(_with(c, j => c[j] + h[j])) .- 2 .* center .+ f(_with(c, j => c[j] - h[j]))) ./ h[j]^2
        for l in 1:(j - 1)
            corner(a, b) = f(_with(c, j => c[j] + a * h[j], l => c[l] + b * h[l]))
            D[:, j, l] = D[:, l, j] =
                (corner(1, 1) .- corner(1, -1) .- corner(-1, 1) .+ corner(-1, -1)) ./ (4h[j] * h[l])
        end
    end
    return D
end

function _with(q, replacements...)
    changed = copy(q)
    for (j, value) in replacements
        changed[j] = value
    end
    return changed
end
