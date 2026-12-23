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
        @test isnan(result.pvalue)                    # expected counts below 5
        @test bic(result) ≈ -2loglikelihood(result) + log(sum(n))
        # Exact description of a single bin.
        single = fit(constant, (c=3.0,), CountData([1.0], [7]); autodiff)
        @test single[:c] ≈ 7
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
end
