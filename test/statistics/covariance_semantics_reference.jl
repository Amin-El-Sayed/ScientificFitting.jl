using Distributions
using ForwardDiff
using ScientificFitting
using LinearAlgebra
using SparseArrays
using Test

function _linear_reference_from_covariance(x, y, covariance)
    X = hcat(Float64.(x), ones(length(x)))
    F = cholesky(Symmetric(Matrix(covariance)))
    whitened_X = F.L \ X
    whitened_y = F.L \ y
    fisher = whitened_X' * whitened_X
    rhs = whitened_X' * whitened_y
    params = Symmetric(fisher) \ rhs
    cov = Symmetric(fisher) \ Matrix{Float64}(I, size(fisher))
    residuals = y .- X * params
    chi2 = sum(abs2, F.L \ residuals)
    return (; params, cov, residuals, chi2)
end

function _finite_difference_gradient(f, p; h=1e-6)
    gradient = similar(p)
    for i in eachindex(p)
        step = zeros(length(p))
        step[i] = h
        gradient[i] = (f(p .+ step) - f(p .- step)) / (2h)
    end
    return gradient
end

function _finite_difference_hessian(f, p; h=2e-5)
    n = length(p)
    hessian = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        ei = zeros(n)
        ej = zeros(n)
        ei[i] = h
        ej[j] = h
        hessian[i, j] =
            (
                f(p .+ ei .+ ej) -
                f(p .+ ei .- ej) -
                f(p .- ei .+ ej) +
                f(p .- ei .- ej)
            ) / (4h^2)
    end
    return hessian
end

@testset "Covariance and constraint semantics" begin
    @testset "Asymmetric prior -2log(L) is a continuous split normal" begin
        model(x, p) = fill(p[1], length(x))
        mean = 0.3
        sigma_minus = 0.2
        sigma_plus = 0.5
        problem = FitProblem(
            model,
            [0.0],
            [0.0];
            p0=[mean],
            sigma_y=[1.0],
            parameter_priors=(;
                index=1,
                mean,
                sigma_minus,
                sigma_plus,
            ),
        )
        expected_norm = log(pi / 2) + 2 * log(sigma_minus + sigma_plus)

        @test isapprox(ScientificFitting._prior_minus2loglik(problem, [mean]), expected_norm; atol=1e-14)
        @test isapprox(
            ScientificFitting._prior_minus2loglik(problem, [mean - sigma_minus]),
            ScientificFitting._prior_minus2loglik(problem, [mean + sigma_plus]);
            atol=1e-14,
        )

        epsilon = 1e-10
        @test isapprox(
            ScientificFitting._prior_minus2loglik(problem, [mean - epsilon]),
            ScientificFitting._prior_minus2loglik(problem, [mean + epsilon]);
            atol=1e-9,
        )

        symmetric = FitProblem(
            model,
            [0.0],
            [0.0];
            p0=[mean],
            sigma_y=[1.0],
            parameter_priors=(index=1, mean=mean, sigma=0.4),
        )
        @test isapprox(
            ScientificFitting._prior_minus2loglik(symmetric, [mean]),
            log(2pi * 0.4^2);
            atol=1e-14,
        )
    end

    @testset "Covariance scaling policy matches residual variance estimate" begin
        x = collect(range(-1.0, 2.0; length=18))
        y = @. 0.9 * x + 0.2 + 0.05 * cos(2.1 * x)
        model(x, p) = @. p[1] * x + p[2]

        unit_cov = Matrix{Float64}(I, length(x), length(x))
        ref = _linear_reference_from_covariance(x, y, unit_cov)
        ndf = length(x) - 2

        auto_scaled = fit_model(model, x, y; p0=[0.0, 0.0])
        never_scaled = fit_model(model, x, y; p0=[0.0, 0.0], scale_covariance=:never)

        @test isapprox(auto_scaled.params, ref.params; atol=2e-9, rtol=2e-9)
        @test isapprox(never_scaled.param_covariance, ref.cov; atol=2e-11, rtol=2e-11)
        @test isapprox(auto_scaled.param_covariance, ref.cov .* (ref.chi2 / ndf); atol=2e-11, rtol=2e-11)
        @test auto_scaled.stats.ndf == ndf
        @test isapprox(auto_scaled.stats.chi2_ndf, ref.chi2 / ndf; atol=2e-11, rtol=2e-11)
    end

    @testset "Static error components add as covariance terms" begin
        x = collect(range(0.2, 2.4; length=14))
        y = @. 1.1 * x - 0.3 + 0.02 * sin(3.0 * x)
        model(x, p) = @. p[1] * x + p[2]
        sigma_abs = 0.04
        sigma_extra = @. 0.015 + 0.002 * x
        rel = 0.012
        total_variance = @. sigma_abs^2 + (rel * abs(y))^2 + sigma_extra^2

        ref = _linear_reference_from_covariance(x, y, Diagonal(total_variance))
        result = fit_model(
            model,
            x,
            y;
            p0=[1.0, 0.0],
            error_components=[
                (name=:absolute, target=:y, mode=:absolute, values=sigma_abs),
                (name=:relative, target=:y, mode=:relative, values=rel),
                (name=:extra, target=:y, mode=:covariance, values=sigma_extra),
            ],
            scale_covariance=:never,
        )
        ndf = length(x) - 2

        @test result.backend == :optimization
        @test result.stats.cost == :chi2
        @test isapprox(result.params, ref.params; atol=2e-8, rtol=2e-8)
        @test isapprox(result.param_covariance, ref.cov; atol=2e-7, rtol=2e-7)
        @test isapprox(result.stats.chi2, ref.chi2; atol=2e-8, rtol=2e-8)
        @test result.stats.ndf == ndf
        @test isapprox(result.stats.pvalue, ccdf(Chisq(ndf), ref.chi2); atol=2e-8, rtol=2e-8)
    end

    @testset "Correlated parameter constraints match analytic posterior" begin
        x = collect(range(-1.5, 1.5; length=13))
        sigma_y = fill(0.08, length(x))
        y = @. 1.25 * x - 0.2 + 0.03 * x^2
        model(x, p) = @. p[1] * x + p[2]

        X = hcat(x, ones(length(x)))
        w = 1.0 ./ abs2.(sigma_y)
        constraint_mean = [1.2, -0.1]
        constraint_cov = [0.06^2 0.45 * 0.06 * 0.09; 0.45 * 0.06 * 0.09 0.09^2]
        constraint_precision = Symmetric(constraint_cov) \ Matrix{Float64}(I, 2, 2)
        fisher = X' * (w .* X) + constraint_precision
        rhs = X' * (w .* y) + constraint_precision * constraint_mean
        params = Symmetric(fisher) \ rhs
        cov = Symmetric(fisher) \ Matrix{Float64}(I, 2, 2)
        residuals = y .- X * params
        data_chi2 = sum(abs2, residuals ./ sigma_y)
        constraint_delta = params .- constraint_mean
        constraint_chi2 = dot(constraint_delta, constraint_precision * constraint_delta)
        expected_chi2 = data_chi2 + constraint_chi2

        result = fit_model(
            model,
            x,
            y;
            p0=[1.0, 0.0],
            sigma_y=sigma_y,
            parameter_constraints=(indices=[1, 2], mean=constraint_mean, covariance=constraint_cov),
            scale_covariance=:never,
        )

        @test result.backend == :optimization
        @test isapprox(result.params, params; atol=2e-8, rtol=2e-8)
        @test isapprox(result.param_covariance, cov; atol=2e-7, rtol=2e-7)
        @test isapprox(result.stats.chi2, expected_chi2; atol=2e-8, rtol=2e-8)
        @test result.stats.ndf == length(x)

        cache = ScientificFitting._prepare_fit_cache(result.problem)
        @test length(cache.parameter_constraints) == 1
        # The evaluation cache is the single cost path; its values must be the
        # ones reported on the result.
        @test isapprox(
            ScientificFitting._chi2_cost(cache, result.params),
            result.stats.chi2;
            atol=2e-12,
            rtol=2e-12,
        )
        @test isapprox(
            ScientificFitting._gaussian_minus2loglik(cache, result.params),
            result.stats.minus2loglik_min;
            atol=2e-12,
            rtol=2e-12,
        )
    end

    @testset "Parameter-dependent dense covariance preserves AD derivatives" begin
        x = [0.0, 0.6, 1.4]
        y = [1.1, 1.7, 2.4]
        sigma_y = fill(0.12, length(x))
        cov_x = [
            0.040 0.012 0.006
            0.012 0.050 0.010
            0.006 0.010 0.030
        ]
        model(x, p) = @. p[1] * x + p[2]^2
        p = [0.9, 1.0]

        problem = ScientificFitting.FitProblem(model, x, y; p0=p, sigma_y=sigma_y, cov_x=cov_x)
        cache = ScientificFitting._prepare_fit_cache(problem)
        minus2loglik = q -> ScientificFitting._gaussian_minus2loglik(cache, q)

        function reference_minus2loglik(q)
            dydx = fill(q[1], length(x))
            covariance = Diagonal(sigma_y .^ 2) + Diagonal(dydx) * cov_x * Diagonal(dydx)
            residual = y .- model(x, q)
            factor = cholesky(Symmetric(Matrix(covariance)))
            return length(x) * log(2pi) + 2sum(log, diag(factor.L)) + sum(abs2, factor.L \ residual)
        end

        @test isapprox(minus2loglik(p), reference_minus2loglik(p); atol=2e-12, rtol=2e-12)
        @test isapprox(
            ForwardDiff.gradient(minus2loglik, p),
            _finite_difference_gradient(reference_minus2loglik, p);
            atol=2e-5,
            rtol=2e-5,
        )
        @test isapprox(
            ForwardDiff.hessian(minus2loglik, p),
            _finite_difference_hessian(reference_minus2loglik, p);
            atol=5e-3,
            rtol=5e-3,
        )
    end

    @testset "Covariance checks and standard errors do not depend on units" begin
        x = collect(range(0.0, 1.0; length=6))
        y = @. 0.7 * x + 0.1 + 0.03 * sin(5.0 * x)
        model(x, p) = @. p[1] * x + p[2]
        base = Matrix(SymTridiagonal(fill(1.0, length(x)), fill(0.3, length(x) - 1)))
        upper_only = Matrix(UpperTriangular(base))
        for scale in (1e-16, 1.0, 1e16)
            # A dropped lower triangle is an error at every scale, dense or sparse.
            @test_throws ArgumentError fit_model(model, x, y; p0=[0.0, 0.0], cov_y=scale .* upper_only)
            @test_throws ArgumentError fit_model(model, x, y; p0=[0.0, 0.0], cov_y=sparse(scale .* upper_only))
            covariance = scale .* base
            ref = _linear_reference_from_covariance(x, y, covariance)
            result = fit_model(model, x, y; p0=[0.0, 0.0], cov_y=covariance, scale_covariance=:never)
            @test isapprox(result.param_stderr, sqrt.(diag(ref.cov)); rtol=1e-8)
        end

        # Rounding is judged against the largest variance; a negative variance
        # beyond it is reported as NaN, never as an exact zero.
        for scale in (1e-30, 1.0, 1e30)
            stderr = ScientificFitting._standard_errors_from_covariance(scale .* [4.0 0.0 0.0; 0.0 -4e-16 0.0; 0.0 0.0 2.25])
            @test stderr[1] == sqrt(4scale)
            @test stderr[2] === 0.0
            @test stderr[3] == sqrt(2.25scale)
            @test isnan(ScientificFitting._standard_errors_from_covariance(scale .* [4.0 0.0; 0.0 -1e-3])[2])
        end
        @test isequal(ScientificFitting._standard_errors_from_covariance([1e-20 0.0; 0.0 -1e-15]), [1e-10, NaN])
        @test isequal(ScientificFitting._standard_errors_from_covariance([Inf NaN; NaN -0.5]), [Inf, NaN])
        @test isequal(ScientificFitting._standard_errors_from_covariance([NaN 0.0; 0.0 4.0]), [NaN, 2.0])
    end

    @testset "Unweighted fits are invariant under the unit of y" begin
        # The same straight-line data in V and in mV. Reference: closed-form
        # OLS, stderr_j = s * sqrt(inv(X'X)[j, j]) with s^2 = RSS/(n - 2).
        x = collect(1.0:10.0)
        y_volt = @. 0.5 * x + 0.1 + 0.05 * sin(3.0 * x)
        model(x, p) = @. p[1] * x + p[2]
        X = hcat(x, ones(length(x)))
        ndf = length(x) - 2
        results = map((1.0, 1000.0)) do factor
            y = factor .* y_volt
            beta = X \ y
            s2 = sum(abs2, y .- X * beta) / ndf
            result = fit_model(model, x, y; p0=[0.4factor, 0.0])
            # Without an observation scale the chi-square tail probability
            # would depend on the unit; it is undefined.
            @test isnan(result.stats.pvalue)
            @test isapprox(result.params, beta; rtol=1e-8)
            @test isapprox(result.param_stderr, sqrt.(s2 .* diag(inv(X' * X))); rtol=1e-8)
            result
        end
        volt, millivolt = results
        # The iterative solver stops at its tolerance (measured agreement
        # ~2e-10), so exact scaling holds to that level, not to roundoff.
        @test isapprox(millivolt.param_stderr, 1000.0 .* volt.param_stderr; rtol=1e-8)
        @test isapprox(millivolt.params ./ millivolt.param_stderr,
                       volt.params ./ volt.param_stderr; rtol=1e-8)
    end
end
