"""
    WhiteningOperator(whiten!; logdet_covariance, marginal_sigma=nothing)

A data covariance `C` given by its action instead of a matrix. `whiten!(out, r)`
must write `W * r` into `out`, where `W'W = inv(C)`, and must accept views.
`logdet_covariance` is `log(det(C))`. `marginal_sigma`, the standard uncertainty
of the individual points, is used only for error bars and prediction bands.
"""
struct WhiteningOperator
    whiten!::Any
    logdet_covariance::Float64
    marginal_sigma::Union{Nothing, Float64, Vector{Float64}}
end

function WhiteningOperator(whiten!; logdet_covariance::Real, marginal_sigma=nothing)
    isfinite(logdet_covariance) || throw(DomainError(logdet_covariance, "logdet_covariance must be finite"))
    sigma = marginal_sigma === nothing ? nothing : _positive("marginal_sigma", marginal_sigma)
    return WhiteningOperator(whiten!, logdet_covariance, sigma)
end

function _positive(name, sigma::Real)
    isfinite(sigma) && sigma > 0 || throw(DomainError(sigma, "$name must be finite and positive"))
    return Float64(sigma)
end
function _positive(name, sigma)
    values = _float_vector(name, sigma)
    all(>(0), values) || throw(DomainError(sigma, "$name must be positive"))
    return values
end

"""
    exponential_whitening(x, sigma, correlation_length; sigma_y=0) -> WhiteningOperator

Noise with covariance `sigma^2 * exp(-abs(x[i] - x[j]) / correlation_length)`, for example a slow
drift, for strictly increasing `x`. `sigma_y` is an additional independent error of each point.
Time and memory grow linearly with the number of points.
"""
function exponential_whitening(x::AbstractVector{<:Real}, sigma::Real, correlation_length::Real; sigma_y=0.0)
    grid = _float_vector("x", x)
    gap = diff(grid)
    all(>(0), gap) || throw(DomainError(x, "x must be strictly increasing"))
    s, ell = _positive("sigma", sigma), _positive("correlation_length", correlation_length)
    n = length(grid)
    independent = sigma_y == 0 ? zeros(n) : _positive("sigma_y", sigma_y) .^ 2 .* ones(n)
    # Kalman filter: the drift is predicted from the points before, and `variance` is the
    # variance of a point around its prediction. It does not depend on the data.
    rho = exp.(-gap ./ ell)
    variance, gain = similar(grid), similar(grid)
    drift = s^2
    for i in 1:n
        variance[i] = drift + independent[i]
        gain[i] = drift / variance[i]
        i < n && (drift = rho[i]^2 * drift * independent[i] / variance[i] - s^2 * expm1(-2gap[i] / ell))
    end
    scale = 1 ./ sqrt.(variance)
    function whiten!(out, r)
        length(r) == n || throw(DimensionMismatch("$(length(r)) residuals for $n values of x"))
        prediction = zero(eltype(r))
        for i in 1:n
            deviation = r[i] - prediction
            out[i] = deviation * scale[i]
            i < n && (prediction = rho[i] * (prediction + gain[i] * deviation))
        end
        return out
    end
    return WhiteningOperator(whiten!; logdet_covariance=sum(log, variance), marginal_sigma=sqrt.(s^2 .+ independent))
end

# `whitener` maps residuals to unit variance: 1 ./ sigma, a Cholesky factor of the
# covariance, or a WhiteningOperator. `scale` is :absolute, :relative if only the ratios
# of the uncertainties are known, or :unknown if none were given.
struct Noise
    whitener::Any
    logdet::Float64
    scale::Symbol
end

function Noise(n::Int; sigma=nothing, covariance=nothing, whitening=nothing, absolute::Bool=true, name="y")
    scale = absolute ? :absolute : :relative
    if whitening !== nothing
        sigma === nothing && covariance === nothing ||
            throw(ArgumentError("whitening already describes the complete noise; do not combine it with sigma_y or cov_y"))
        whitening isa WhiteningOperator || throw(ArgumentError("whitening must be a WhiteningOperator"))
        return Noise(whitening, whitening.logdet_covariance, scale)
    end
    sigma === nothing && covariance === nothing && return Noise(ones(n), 0.0, :unknown)
    sigma === nothing || (sigma = _sigmas("the uncertainty of $name", sigma, n))
    covariance === nothing && return Noise(1 ./ sigma, 2sum(log, sigma), scale)
    variance = sigma === nothing ? zeros(n) : sigma .^ 2
    factor = cholesky(Symmetric(_covariance("the covariance of $name", covariance, variance)))
    return Noise(factor, logdet(factor), scale)
end

function _sigmas(name, sigma, n::Int)
    sigma isa Real && return fill(_positive(name, sigma), n)
    length(sigma) == n || throw(DimensionMismatch("$name has $(length(sigma)) values for $n data points"))
    return _positive(name, sigma)
end

"""Checked sum of a covariance matrix and independent variances. A common error alone is singular, the sum is not."""
function _covariance(name, covariance, variance::Vector{Float64})
    n = length(variance)
    covariance isa AbstractMatrix ||
        throw(ArgumentError("$name must be a matrix; for independent errors use sigma_y or sigma_x"))
    size(covariance) == (n, n) || throw(DimensionMismatch("$name is $(size(covariance)) for $n data points"))
    C = issparse(covariance) ? SparseMatrixCSC{Float64, Int}(covariance) : Matrix{Float64}(covariance)
    all(isfinite, C) || throw(DomainError(covariance, "$name must contain only finite numbers"))
    isapprox(C, C'; rtol=1e-10) || throw(ArgumentError("$name must be symmetric"))
    C += Diagonal(variance)
    issuccess(cholesky(Symmetric(C); check=false)) || throw(ArgumentError("$name must be positive definite"))
    return C
end

"""Variances, or the covariance matrix, that a whitener stands for."""
_variance(weights::Vector{Float64}) = 1 ./ weights .^ 2
_variance(factor::Cholesky) = Matrix(factor)
_variance(factor::SparseArrays.CHOLMOD.Factor) = Matrix(sparse(factor))

_whiten(noise::Noise, r::AbstractVecOrMat{Float64}) = _whiten(noise.whitener, r)
_whiten(weights::Vector{Float64}, r) = weights .* r
_whiten(factor::Cholesky, r) = factor.L \ r
# CHOLMOD permutes rows; PtL is the factor in the original order.
_whiten(factor::SparseArrays.CHOLMOD.Factor, r) = Array(factor.PtL \ r)
function _whiten(operator::WhiteningOperator, r)
    out = fill!(similar(r), NaN)      # a whiten! that does not write its output must not go unnoticed
    for j in axes(r, 2)
        operator.whiten!(view(out, :, j), view(r, :, j))
    end
    return out
end
