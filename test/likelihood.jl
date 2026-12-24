@testset "counts and events, $(nameof(typeof(autodiff)))" for autodiff in MODES
    gauss(p, x) = @. exp(-((x - p.mu) / p.sigma)^2 / 2) / (p.sigma * sqrt(2π))
    constant(p, x) = fill(p.c, length(x))

    @testset "Poisson mean" begin
        n = [4, 0, 7, 3, 2]
        result = fit(constant, (c=1.0,), CountData(1:5, n); autodiff)
        @test result[:c] ≈ mean(n) rtol = 1e-6
        @test stderror(result)[1] ≈ sqrt(mean(n) / 5) rtol = 1e-6
        @test loglikelihood(result) ≈ sum(logpdf.(Poisson(mean(n)), n))
        @test result.chi2 ≈ 2sum(k -> k == 0 ? 0.0 : k * log(k / mean(n)), n)
        @test bic(result) ≈ -2loglikelihood(result) + log(sum(n))
        # Exact description of a single bin.
        single = fit(constant, (c=3.0,), CountData([1.0], [7]); autodiff)
        @test single[:c] ≈ 7 atol = 1e-3 * sqrt(7)
        @test stderror(single)[1] ≈ sqrt(7) rtol = 1e-6
    end

    @testset "histogram bins are integrated" begin
        # An exponential density is far from constant within these bins. For events
        # rate N/tau exp(-x/tau) in equal bins the likelihood has a closed-form solution.
        width, k = 2.0, 0:9
        n = [398, 151, 52, 23, 5, 3, 1, 0, 0, 0]
        r = sum(k .* n) / (sum(k .* n) + sum(n))      # geometric distribution over the bins
        result = fit((p, x) -> @.(p.N / p.tau * exp(-x / p.tau)), (N=500.0, tau=3.0),
            HistogramData(0:width:200, [n; zeros(Int, 90)]); autodiff)
        @test converged(result)
        @test result[:N] ≈ sum(n) rtol = 1e-5
        @test result[:tau] ≈ -width / log(r) rtol = 1e-5
    end

    @testset "single events" begin
        events = 5 .+ 2 .* randn(Xoshiro(3), 1000)
        m, s = mean(events), std(events; corrected=false)
        for p0 in ((mu=4.0, sigma=1.0), (mu=0.0, sigma=5.0), (mu=5.0, sigma=0.5))
            result = fit(gauss, p0, EventData(events); autodiff)
            @test converged(result)
            @test coef(result) ≈ [m, s] rtol = 1e-5
            @test stderror(result) ≈ [s / sqrt(1000), s / sqrt(2000)] rtol = 1e-5
            @test loglikelihood(result) ≈ sum(logpdf.(Normal(m, s), events))
        end
    end

    @testset "extended likelihood" begin
        events = filter(<(60), -2 .* log.(rand(Xoshiro(4), 500)))
        result = fit((p, x) -> @.(p.N / p.tau * exp(-x / p.tau)), (N=300.0, tau=1.0),
            EventData(events; extended=true, domain=(0, 60)); autodiff)
        @test result[:N] ≈ length(events) rtol = 1e-6
        @test result[:tau] ≈ mean(events) rtol = 1e-6
        @test stderror(result) ≈ [sqrt(length(events)), mean(events) / sqrt(length(events))] rtol = 1e-5
    end

    @testset "custom cost" begin
        x = collect(0.0:9.0)
        y = 3 .* x .+ 1 .+ sin.(x)
        cost(p) = sum(abs2, (y .- p.m .* x .- p.b) ./ 0.5)
        custom = fit(CustomCost(cost; nobs=10), (m=1.0, b=0.0); autodiff)
        reference = fit((p, x) -> @.(p.m * x + p.b), (m=1.0, b=0.0), XYData(x, y; sigma_y=0.5))
        @test coef(custom) ≈ coef(reference) rtol = 1e-6
        @test vcov(custom) ≈ vcov(reference) rtol = 1e-5
    end

    @testset "densities that make no sense are refused" begin
        events = -2 .* log.(rand(Xoshiro(6), 200))
        # Not normalized: the likelihood grows without limit as tau goes to infinity.
        @test !converged(fit((p, x) -> @.(exp(-x / p.tau)), (tau=1.0,), EventData(events); autodiff))
        @test !converged(fit((p, x) -> @.(p.N / p.tau * exp(-x / p.tau)), (N=1.0, tau=1.0), EventData(events); autodiff))
        # A falling line must not become negative inside the domain.
        falling = 10 .* (1 .- sqrt.(rand(Xoshiro(7), 40)))
        result = fit((p, x) -> @.(p.a + p.b * x), (a=4.0, b=0.0), EventData(falling; extended=true, domain=(0, 10)); autodiff)
        @test !converged(result) || result(10.0) >= 0
    end

    @testset "peaks narrower than the integration grid" begin
        peak(p, x) = @. p.S * exp(-((x - p.mu) / p.sigma)^2 / 2) / (p.sigma * sqrt(2π)) + p.b
        for sigma in (0.1, 0.01)
            events = [50.78 .+ sigma .* randn(Xoshiro(8), 300); 100 .* rand(Xoshiro(9), 300)]
            result = fit(peak, (S=250.0, mu=50.8, sigma=1.5sigma, b=2.0),
                EventData(events; extended=true, domain=(0, 100)); autodiff)
            @test converged(result)
            @test result[:S] + 100 * result[:b] ≈ 600 rtol = 1e-4   # the likelihood conserves the number of events
        end
        # A peak a hundred times narrower than its bin: S + b = 303 and b = 3.
        narrow = fit(peak, (S=200.0, mu=0.5, sigma=0.01, b=2.0), HistogramData(0:3, [303, 3, 3]);
            fixed=(:mu, :sigma), autodiff)
        @test converged(narrow)
        @test coef(narrow)[[1, 4]] ≈ [300, 3] rtol = 1e-3
    end
end

@testset "p-values of counts are uniform" begin
    # 0.6 to 22 expected counts per bin, where the chi-square distribution fails.
    for expected in (fill(0.6, 100), fill(5.5, 400), [200 * exp(-i / 4) * (1 - exp(-1 / 4)) for i in 0:39])
        shape = expected ./ sum(expected)
        p = map(1:2000) do seed
            n = rand.(Xoshiro(seed), Poisson.(expected))
            fit((p, x) -> p.N .* shape, (N=sum(expected),), CountData(eachindex(n), n)).pvalue
        end
        # Three standard errors of a binomial fraction.
        @test abs(mean(<(0.05), p) - 0.05) < 3 * sqrt(0.05 * 0.95 / 2000)
        @test abs(mean(<(0.5), p) - 0.5) < 3 * sqrt(0.25 / 2000)
    end
end
