@testset "least squares, $(nameof(typeof(autodiff)))" for autodiff in MODES
    rng = Xoshiro(5)
    x = collect(range(0, 5; length=60))
    A = [x ones(60)]
    C = [0.05^2 * (i == j) + 0.03^2 * exp(-2abs(x[i] - x[j])) for i in 1:60, j in 1:60]
    y = A * [2.0, 1.0] + cholesky(C).L * randn(rng, 60)
    linear(p, x) = @. p.a * x + p.b
    p0 = (a=0.0, b=0.0)

    @testset "generalized least squares with a prior" begin
        W = inv(C)
        V = inv(A' * W * A + Diagonal([1 / 0.02^2, 0]))
        best = V * (A' * W * y + [1.98 / 0.02^2, 0])
        r = y - A * best
        for cov_y in (C, sparse(C))
            result = fit(linear, p0, XYData(x, y; cov_y); priors=Prior(:a, 1.98, 0.02), autodiff)
            @test converged(result)
            @test coef(result) ≈ best rtol = 1e-8
            @test vcov(result) ≈ V rtol = 1e-7
            @test result.chi2 ≈ r' * W * r + ((best[1] - 1.98) / 0.02)^2
            @test dof_residual(result) == 59
            @test loglikelihood(result) ≈ logpdf(MvNormal(A * best, Symmetric(C)), y) + logpdf(Normal(1.98, 0.02), best[1])
        end
    end

    @testset "cov_y and sigma_y add up" begin
        both = fit(linear, p0, XYData(x, y; cov_y=C - 0.05^2 * I, sigma_y=0.05); autodiff)
        @test vcov(both) ≈ inv(A' * (C \ A)) rtol = 1e-7
    end

    @testset "exponential correlation as an operator" begin
        E = [0.03^2 * exp(-2abs(x[i] - x[j])) for i in 1:60, j in 1:60]
        result = fit(linear, p0, XYData(x, y; whitening=exponential_whitening(x, 0.03, 0.5)); autodiff)
        @test vcov(result) ≈ inv(A' * (E \ A)) rtol = 1e-6
        @test loglikelihood(result) ≈ logpdf(MvNormal(A * coef(result), Symmetric(E)), y)
        # The same with an independent error of each point.
        s = collect(range(0.02, 0.05; length=60))
        E += Diagonal(s .^ 2)
        whitening = exponential_whitening(x, 0.03, 0.5; sigma_y=s)
        result = fit(linear, p0, XYData(x, y; whitening); autodiff)
        @test vcov(result) ≈ inv(A' * (E \ A)) rtol = 1e-6
        @test loglikelihood(result) ≈ logpdf(MvNormal(A * coef(result), Symmetric(E)), y)
    end

    @testset "correlated prior" begin
        S = [0.04 0.01; 0.01 0.09]
        result = fit(linear, p0, XYData(x, y; sigma_y=0.5); priors=Prior((:a, :b), [2.1, 0.8], S), autodiff)
        V = inv(A'A / 0.25 + inv(S))
        @test coef(result) ≈ V * (A'y / 0.25 + S \ [2.1, 0.8]) rtol = 1e-7
        @test vcov(result) ≈ V rtol = 1e-7
    end

    @testset "an earlier fit as prior" begin
        # Two halves of the data in sequence give the same line as all data at once.
        first_half = fit(linear, p0, XYData(x[1:30], y[1:30]; sigma_y=0.06); autodiff)
        both = fit(linear, p0, XYData(x[31:60], y[31:60]; sigma_y=0.06); autodiff,
            priors=Prior((:a, :b), coef(first_half), vcov(first_half)))
        @test coef(both) ≈ A \ y rtol = 1e-7
        @test vcov(both) ≈ 0.06^2 * inv(A'A) rtol = 1e-7
    end

    @testset "asymmetric prior" begin
        # One observation at each side of the prior mean decides which width applies.
        for (value, sigma) in ((0.0, 0.5), (2.0, 0.2))
            result = fit((p, x) -> fill(p.c, 1), (c=1.0,), XYData([0.0], [value]; sigma_y=1.0);
                priors=Prior(:c, 1.0, (0.5, 0.2)), autodiff)
            @test result[:c] ≈ (value + 1 / sigma^2) / (1 + 1 / sigma^2)
        end
    end

    @testset "size of the errors estimated from the scatter" begin
        best = A \ y
        s2 = sum(abs2, y - A * best) / 58
        for data in (XYData(x, y), XYData(x, y; sigma_y=7.0, absolute_sigma=false))
            result = fit(linear, p0, data; autodiff)
            @test coef(result) ≈ best rtol = 1e-7
            @test vcov(result) ≈ s2 * inv(A'A) rtol = 1e-7
            @test isnan(result.pvalue)
            @test dof(result) == 3
            @test loglikelihood(result) ≈ sum(logpdf.(Normal(0, sqrt(58s2 / 60)), y - A * best))
        end
    end

    @testset "goodness of fit" begin
        result = fit(linear, p0, XYData(x, y; sigma_y=0.06); autodiff)
        @test result.pvalue ≈ ccdf(Chisq(58), result.chi2)
        @test sum(abs2, residuals(result)) ≈ result.chi2
        @test residuals(result; weighted=false) ≈ y - A * coef(result)
    end

    @testset "shared parameters of two data sets" begin
        B = [A; -x ones(60)]
        z = B * [2.0, 1.0] + 0.05 * randn(rng, 120)
        result = fit([linear, (p, x) -> @.(p.b - p.a * x)], p0,
            [XYData(x, z[1:60]; sigma_y=0.05), XYData(x, z[61:120]; sigma_y=0.1)]; autodiff)
        W = Diagonal([fill(400.0, 60); fill(100.0, 60)])
        @test coef(result) ≈ (B' * W * B) \ (B' * W * z) rtol = 1e-7
        @test result(1.0; dataset=2) ≈ result[:b] - result[:a]
    end
end
