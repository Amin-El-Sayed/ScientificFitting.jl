# Weighted residuals must have the exact Jacobian, including the change of the covariance.
@testset "errors in x, $(nameof(typeof(autodiff)))" for autodiff in MODES
    straight(p, x) = @. p[1] + p[2] * x

    @testset "likelihood without the constant of x" begin
        x, y = collect(1.0:6), [2.1, 3.9, 6.2, 7.8, 10.1, 12.2]
        exact_x = fit(straight, [0.0, 2.0], XYData(x, y; sigma_y=0.1); autodiff)
        nearly = fit(straight, [0.0, 2.0], XYData(x, y; sigma_y=0.1, sigma_x=1e-6); autodiff)
        @test loglikelihood(nearly) ≈ loglikelihood(exact_x) rtol = 1e-6
        relative(c) = fit(straight, [0.0, 2.0], XYData(x, y; sigma_y=0.1c, sigma_x=0.05c, absolute_sigma=false); autodiff)
        @test loglikelihood(relative(1)) ≈ loglikelihood(relative(100)) rtol = 1e-6
    end

    @testset "a common error and independent ones" begin
        x, y = collect(1.0:6), [2.1, 3.9, 6.2, 7.8, 10.1, 12.2]
        A = [ones(6) x]
        V = 0.09I + 0.25ones(6, 6)
        result = fit(straight, [0.0, 2.0], XYData(x, y; sigma_y=0.3, cov_y=0.25ones(6, 6)); autodiff)
        @test coef(result) ≈ (A' * (V \ A)) \ (A' * (V \ y)) rtol = 1e-6
        @test vcov(result) ≈ inv(A' * (V \ A)) rtol = 1e-6
        @test vcov(result) == vcov(result)'
        summed = fit(straight, [0.0, 2.0], XYData(x, y; sigma_y=0.3, cov_x=0.01I(6) + 0.04ones(6, 6)); autodiff)
        split = fit(straight, [0.0, 2.0], XYData(x, y; sigma_y=0.3, sigma_x=0.1, cov_x=0.04ones(6, 6)); autodiff)
        @test coef(split) ≈ coef(summed)
    end

    @testset "Pearson's data with York's weights" begin
        # York, Evensen, Martinez, De Basabe Delgado, Am. J. Phys. 72, 367 (2004).
        x = [0.0, 0.9, 1.8, 2.6, 3.3, 4.4, 5.2, 6.1, 6.5, 7.4]
        y = [5.9, 5.4, 4.4, 4.6, 3.5, 3.7, 2.8, 2.8, 2.4, 1.5]
        sigma_x = 1 ./ sqrt.([1000, 1000, 500, 800, 200, 80, 60, 20, 1.8, 1])
        sigma_y = 1 ./ sqrt.([1, 1.8, 4, 8, 20, 20, 70, 70, 100, 500])
        for data in (XYData(x, y; sigma_y, sigma_x), XYData(x, y; sigma_y, cov_x=Diagonal(sigma_x .^ 2)),
                XYData(x, y; cov_y=Diagonal(sigma_y .^ 2), sigma_x)), p0 in ([1.0, 1.0], [5.0, -0.5], [0.0, 0.0])
            result = fit(straight, p0, data; autodiff)
            @test converged(result)
            @test coef(result) ≈ [5.47991, -0.480533] rtol = 1e-6
            @test result.chi2 ≈ 11.86635 rtol = 1e-6
            @test stderror(result) ≈ [0.295, 0.0580] rtol = 5e-3
        end
        # Exchanging the axes gives the same line.
        swapped = fit(straight, [11.0, -2.0], XYData(y, x; sigma_y=sigma_x, sigma_x=sigma_y); autodiff)
        @test 1 / swapped[2] ≈ -0.480533 rtol = 1e-6
        @test swapped.chi2 ≈ 11.86635 rtol = 1e-6
    end

    @testset "correlated errors in x and y" begin
        # For a fixed slope b the covariance V = V_y + b^2 V_x is known and the intercept
        # follows from generalized least squares. The slope minimizes what remains.
        n = 25
        x = collect(range(0, 3; length=n))
        V_x = [0.05^2 * exp(-abs(i - j) / 3) for i in 1:n, j in 1:n]
        V_y = [0.08^2 * (i == j) + 0.05^2 for i in 1:n, j in 1:n]
        rng = Xoshiro(8)
        u = x .+ cholesky(V_x).L * randn(rng, n)
        y = 1 .+ 2 .* x .+ cholesky(V_y).L * randn(rng, n)
        result = fit(straight, [0.0, 1.0], XYData(u, y; cov_y=V_y, cov_x=V_x); autodiff)
        function profile(b)
            W = inv(V_y + b^2 * V_x)
            r = y .- b .* u
            a = sum(W * r) / sum(W)
            return (r .- a)' * W * (r .- a)
        end
        a, b = coef(result)
        @test result.chi2 ≈ profile(b)
        @test profile(b) < min(profile(b - 1e-4), profile(b + 1e-4))
        # A parabola through three points of the profile gives the standard error of b.
        h = stderror(result)[2]
        @test (profile(b + h) + profile(b - h)) / 2 - profile(b) ≈ 1 rtol = 0.05
    end

    @testset "the order of the points does not matter" begin
        x = collect(1.0:8)
        y = [2.9, 4.2, 7.9, 12.1, 16.8, 26.2, 35.1, 50.2]
        Vx = [0.04 * exp(-abs(i - j) / 2) for i in x, j in x]
        growth(p, x) = @. p.a * exp(p.b * x)
        order = [3, 7, 1, 8, 2, 6, 4, 5]
        first_fit = fit(growth, (a=2.0, b=0.4), XYData(x, y; sigma_y=0.5, cov_x=Vx); autodiff)
        second_fit = fit(growth, (a=2.0, b=0.4), XYData(x[order], y[order]; sigma_y=0.5, cov_x=Vx[order, order]); autodiff)
        @test converged(first_fit) && converged(second_fit)
        @test coef(first_fit) ≈ coef(second_fit) rtol = 1e-5
        @test vcov(first_fit) ≈ vcov(second_fit) rtol = 1e-4
    end

    @testset "common scale of all errors unknown" begin
        x = collect(0.0:10.0)
        y = straight([1.0, 0.5], x) .+ 0.1 .* sin.(13 .* x)
        known = fit(straight, [0.0, 1.0], XYData(x, y; sigma_y=0.1, sigma_x=0.2); autodiff)
        scaled = fit(straight, [0.0, 1.0], XYData(x, y; sigma_y=10, sigma_x=20, absolute_sigma=false); autodiff)
        @test coef(scaled) ≈ coef(known) rtol = 1e-6
        @test stderror(scaled) ≈ stderror(known) .* sqrt(known.chi2 / 9) rtol = 1e-5
    end
end

@testset "relative errors of y, $(nameof(typeof(autodiff)))" for autodiff in MODES
    # y ~ Normal(m, r m): the maximum of the likelihood solves r^2 m^2 + m mean(y) - mean(y^2) = 0.
    y, r = 40 .* (1 .+ 0.1 .* randn(Xoshiro(2), 200)), 0.1
    s1, s2 = mean(y), mean(abs2, y)
    exact = (-s1 + sqrt(s1^2 + 4r^2 * s2)) / (2r^2)
    result = fit((p, x) -> fill(p.m, length(x)), (m=1.0,), XYData(1:200, y; relative_sigma_y=r); autodiff)
    @test converged(result)
    @test result[:m] ≈ exact
    @test loglikelihood(result) ≈ sum(logpdf.(Normal(exact, r * exact), y))
    # Observed information: d²/dm² of n log m² + Σ (y - m)² / (r m)².
    H = 200 * (-2 / exact^2 + (6s2 / exact^4 - 4s1 / exact^3) / r^2)
    @test stderror(result)[1] ≈ sqrt(2 / H) rtol = 1e-5
end
