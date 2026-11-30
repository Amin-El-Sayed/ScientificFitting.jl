using ScientificFitting
using Statistics
using Test

_prediction_line(x, p) = @. p[1] + p[2] * x
_prediction_offset_only(x, p) = @. p[1] + 1.25 * x

# For y = a + b*x with b fixed at b0 ± sigma_b, the refitted intercept is the
# weighted mean â(b) = Σw(y - b*x) / Σw, so dâ/db = -x̄_w with x̄_w = Σw*x / Σw.
# The band is then sqrt(Var(â) + (x - x̄_w)² * sigma_b²).
@testset "Prediction band propagation of fixed-parameter uncertainty" begin
    x = collect(1.0:8.0)
    y = [2.3, 3.4, 4.8, 5.9, 7.6, 8.4, 10.1, 11.2]
    grid = [-2.0, 0.0, 3.3, 8.0, 15.0]
    b0, sigma_b = 1.25, 0.2

    @testset "unweighted, chi2/ndf-scaled intercept variance" begin
        result = fit_model(_prediction_line, x, y; p0=[1.0, b0],
            fixed_parameters=[FixedParameter(2, b0, sigma_b)])
        n = length(x)
        residuals = y .- mean(y .- b0 .* x) .- b0 .* x
        var_a = sum(abs2, residuals) / (n - 1) / n
        expected = sqrt.(var_a .+ (grid .- mean(x)) .^ 2 .* sigma_b^2)
        @test predict(result, grid; uncertainty=true).sigma ≈ expected rtol=1e-8
    end

    @testset "weighted, sigma_y = $(label)" for (label, sigma_y) in (
        ("constant", fill(0.3, length(x))),
        ("varying", collect(range(0.1, 0.8; length=length(x)))),
    )
        result = fit_model(_prediction_line, x, y; p0=[1.0, b0], sigma_y=sigma_y,
            fixed_parameters=[FixedParameter(2, b0, sigma_b)])
        w = 1.0 ./ sigma_y .^ 2
        xbar_w = sum(w .* x) / sum(w)
        expected = sqrt.(1 / sum(w) .+ (grid .- xbar_w) .^ 2 .* sigma_b^2)
        @test predict(result, grid; uncertainty=true).sigma ≈ expected rtol=1e-8
    end

    # With constant sigma_x the effective variance V = sigma_y² + b²sigma_x²
    # depends only on the fixed b. At the minimum over a, Σ(y - a - b*x) = 0, so the
    # cost Hessian gives H_ab / H_aa = x̄ and Var(â) = 2 / H_aa = V / n.
    @testset "x uncertainties, Gaussian likelihood cost" begin
        sigma_y, sigma_x = 0.3, 0.1
        result = fit_model(_prediction_line, x, y; p0=[1.0, b0],
            sigma_y=fill(sigma_y, length(x)), sigma_x=fill(sigma_x, length(x)),
            fixed_parameters=[FixedParameter(2, b0, sigma_b)])
        variance = sigma_y^2 + b0^2 * sigma_x^2
        expected = sqrt.(variance / length(x) .+ (grid .- mean(x)) .^ 2 .* sigma_b^2)
        @test predict(result, grid; uncertainty=true).sigma ≈ expected rtol=1e-6
    end

    @testset "no fixed parameter: sqrt(diag(J C J'))" begin
        result = fit_model(_prediction_line, x, y; p0=[1.0, 1.0], sigma_y=fill(0.3, length(x)))
        J = hcat(ones(length(grid)), grid)
        C = result.param_covariance
        expected = sqrt.([J[i, :]' * C * J[i, :] for i in eachindex(grid)])
        @test predict(result, grid; uncertainty=true).sigma ≈ expected rtol=1e-8
    end

    @testset "fixed parameter with zero uncertainty equals a model constant" begin
        fixed = fit_model(_prediction_line, x, y; p0=[1.0, b0], sigma_y=fill(0.3, length(x)),
            fixed_parameters=[FixedParameter(2, b0)])
        constant = fit_model(_prediction_offset_only, x, y; p0=[1.0], sigma_y=fill(0.3, length(x)))
        @test predict(fixed, grid; uncertainty=true).sigma ≈
              predict(constant, grid; uncertainty=true).sigma rtol=1e-8
    end
end
