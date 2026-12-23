# Derivatives with respect to the free parameters q, by dual numbers or by central
# differences. Differences use steps in units of the standard errors (`sigma`), which
# makes them independent of parameter units and balances truncation against rounding.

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

function _jacobian(::AutoForwardDiff, f, q, sigma)
    config = ForwardDiff.JacobianConfig(f, q, ForwardDiff.Chunk(q), ParameterTag())
    return ForwardDiff.jacobian(f, q, config, Val(false))
end

function _jacobian(::AutoFiniteDiff, f, q, sigma)
    columns = map(eachindex(q)) do j
        h = _step(q[j], sigma[j], 1 / 3, 1e-3)
        (f(_shift(q, j => h)) .- f(_shift(q, j => -h))) ./ 2h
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
function _second_derivatives(ad::AutoForwardDiff, f, q, sigma)
    J = _jacobian(ad, z -> vec(_jacobian(ad, f, z, sigma)), q, sigma)
    return reshape(J, :, length(q), length(q))
end

function _second_derivatives(::AutoFiniteDiff, f, q, sigma)
    k, center = length(q), f(q)
    h = [_step(q[j], sigma[j], 1 / 4, 1e-2) for j in 1:k]
    D = Array{Float64}(undef, length(center), k, k)
    for j in 1:k
        D[:, j, j] = (f(_shift(q, j => h[j])) .- 2 .* center .+ f(_shift(q, j => -h[j]))) ./ h[j]^2
        for l in 1:(j - 1)
            D[:, j, l] = D[:, l, j] =
                (f(_shift(q, j => h[j], l => h[l])) .- f(_shift(q, j => h[j], l => -h[l])) .-
                 f(_shift(q, j => -h[j], l => h[l])) .+ f(_shift(q, j => -h[j], l => -h[l]))) ./ (4h[j] * h[l])
        end
    end
    return D
end

# Rounding error of a function value, in units of its standard error, is about eps * |q / sigma|.
_step(q, sigma, exponent, smallest) = sigma * max((eps() * abs(q) / sigma)^exponent, smallest)

function _shift(q, moves...)
    shifted = copy(q)
    for (j, h) in moves
        shifted[j] += h
    end
    return shifted
end
