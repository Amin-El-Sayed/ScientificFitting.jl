line(p, x) = @. p.a * x + p.b
x = [1.0, 2, 3, 4, 5, 6, 7, 8]
y = [2.1, 3.9, 6.2, 7.8, 10.1, 12.2, 13.8, 16.1]
A = [x ones(8)]
best = A \ y
s2 = sum(abs2, y - A * best) / 6

@testset "linear model, exact, $(nameof(typeof(autodiff))), sigma_y=$sigma_y" for autodiff in MODES, sigma_y in (0.2, nothing)
    result = fit(line, (a=1.0, b=0.0), XYData(x, y; sigma_y); autodiff)
    variance = sigma_y === nothing ? s2 : sigma_y^2
    C = variance * inv(A'A)
    for level in (0.6827, 0.95)
        q = sigma_y === nothing ? quantile(TDist(6), (1 + level) / 2) : quantile(Normal(), (1 + level) / 2)
        for method in (:profile, :hessian), (i, name) in enumerate((:a, :b))
            lower, upper = confint(result, name; level, method)
            @test lower ≈ best[i] - q * sqrt(C[i, i]) rtol = 1e-6
            @test upper ≈ best[i] + q * sqrt(C[i, i]) rtol = 1e-6
        end
        at = [2.5, 11.0]
        J = [at ones(2)]
        band = predict(result, at; interval=:confidence, level)
        @test band.upper - band.prediction ≈ q * sqrt.(diag(J * C * J')) rtol = 1e-6
        band = predict(result, at; interval=:prediction, level)
        @test band.prediction - band.lower ≈ q * sqrt.(diag(J * C * J') .+ variance) rtol = 1e-6
        @test predict(result, 2.5; interval=:prediction, level).upper ≈ band.upper[1]
    end
    # Hotelling's ellipse.
    region = profile(result, :a, :b)
    threshold = sigma_y === nothing ? 2quantile(FDist(2, 6), 0.95) : quantile(Chisq(2), 0.95)
    @test all(zip(region.x, region.y)) do point
        d = collect(point) - best
        isapprox(dot(d, inv(C), d), threshold; rtol=1e-5)
    end
    curve = profile(result, :a)
    @test curve.rise ≈ (curve.values .- best[1]) .^ 2 ./ C[1, 1] rtol = 1e-6
    @test curve.interval == confint(result, :a)
end

@testset "closed likelihoods, $(nameof(typeof(autodiff)))" for autodiff in MODES
    crit = quantile(Chisq(1), 0.95)
    # One Poisson count n: rise 2(m - n - n log(m/n)).
    level(p, x) = @. p.m + 0 * x
    result = fit(level, (m=5.0,), CountData([1.0], [7]); autodiff)
    @test all(m -> isapprox(2(m - 7 - 7log(m / 7)), crit; rtol=1e-5), confint(result, :m))

    # No event seen: the rise is 2m, so the upper limit is crit / 2.
    result = fit(level, (m=5.0,), CountData([1.0], [0]); bounds=(m=(0, Inf),), autodiff)
    @test converged(result)
    @test result[:m] == 0
    @test confint(result, :m)[1] == 0
    @test confint(result, :m)[2] ≈ crit / 2 rtol = 1e-5

    # Lifetimes with mean m: rise 2n(m/tau - 1 + log(tau/m)).
    times = [0.3, 0.7, 1.1, 1.2, 2.5, 4.1, 0.2, 3.3]
    m = mean(times)
    result = fit((p, t) -> (@. exp(-t / p.tau) / p.tau), (tau=1.0,), EventData(times); autodiff)
    @test all(tau -> isapprox(16(m / tau - 1 + log(tau / m)), crit; rtol=1e-5), confint(result, :tau))
end

@testset "nonlinear profile, $(nameof(typeof(autodiff)))" for autodiff in MODES
    # The amplitude is linear, so the profile of tau has a closed form.
    decay(p, x) = @. p.A * exp(-x / p.tau)
    t = collect(0.0:0.5:6.0)
    data = [4.9, 4.1, 2.7, 2.6, 1.4, 1.9, 1.0, 1.2, 0.3, 0.9, 0.1, 0.5, 0.2]
    result = fit(decay, (A=4.0, tau=1.0), XYData(t, data; sigma_y=0.4); autodiff)
    chi2(tau) = (e = exp.(-t ./ tau); sum(abs2, data .- dot(e, data) / dot(e, e) .* e) / 0.4^2)
    @test all(tau -> isapprox(chi2(tau) - result.chi2, quantile(Chisq(1), 0.95); rtol=1e-5), confint(result, :tau))
    curve = profile(result, :tau)
    @test curve.rise ≈ chi2.(curve.values) .- result.chi2 atol = 1e-6
    region = profile(result, :A, :tau)
    Q(A, tau) = sum(abs2, data .- A .* exp.(-t ./ tau)) / 0.4^2 - result.chi2
    @test all(q -> isapprox(q, quantile(Chisq(2), 0.95); rtol=1e-5), Q.(region.x, region.y))

    # A bound inside the interval is its end; without one a time constant can be unlimited.
    bounded = fit(decay, (A=4.0, tau=1.9), XYData(t, data; sigma_y=0.4); bounds=(tau=(1.8, 5),), autodiff)
    @test confint(bounded, :tau)[1] == 1.8
    flat = fit(decay, (A=1.0, tau=10.0), XYData(t, [1.1, 0.9, 1.0, 1.05, 0.95, 1.0, 0.9, 1.1, 0.9, 1.0, 0.85, 1.0, 0.9]; sigma_y=0.4); bounds=(tau=(0, Inf),), autodiff)
    @test confint(flat, :tau)[2] == Inf
    @test isfinite(confint(flat, :tau)[1])
end

@testset "prediction with errors in x and relative errors, $(nameof(typeof(autodiff)))" for autodiff in MODES
    q = quantile(Normal(), 0.975)
    result = fit(line, (a=2.0, b=0.0), XYData(x, y; sigma_y=0.2, sigma_x=0.1); autodiff)
    J = [3.0, 1.0]
    band = predict(result, 3.0; interval=:prediction)
    @test band.upper - band.prediction ≈ q * sqrt(dot(J, vcov(result), J) + 0.2^2 + (result[:a] * 0.1)^2) rtol = 1e-6
    result = fit(line, (a=2.0, b=0.0), XYData(x, y; relative_sigma_y=0.05); autodiff)
    band = predict(result, 3.0; interval=:prediction)
    @test band.upper - band.prediction ≈ q * sqrt(dot(J, vcov(result), J) + (0.05 * result(3.0))^2) rtol = 1e-6

    uneven = fit(line, (a=2.0, b=0.0), XYData(x, y; sigma_y=0.1 .* x); autodiff)
    @test_throws ArgumentError predict(uneven, 3.0; interval=:prediction)
    band = predict(uneven, 3.0; interval=:prediction, sigma_y=0.3)
    @test band.upper - band.prediction ≈ q * sqrt(dot(J, vcov(uneven), J) + 0.3^2) rtol = 1e-6
end

@testset "bootstrap" begin
    # The scatter of the simulated fits is the standard error, for every kind of data.
    C = [0.04 * exp(-abs(i - j) / 2) for i in x, j in x]
    peak(p, x) = @. p.S * exp(-((x - 5) / 0.5)^2 / 2) / (0.5 * sqrt(2π)) + p.B / 10
    events = [5 .+ 0.5 .* quantile.(Normal(), ((1:200) .- 0.5) ./ 200); range(0.01, 9.99; length=400)]
    counts = [count(e -> i <= e < i + 1, events) for i in 0:9]
    start = (S=150.0, B=500.0)
    results = [
        fit(line, (a=1.0, b=0.0), XYData(x, y; sigma_y=0.2)),
        fit(line, (a=1.0, b=0.0), XYData(x, y; cov_y=C)),
        fit(line, (a=1.0, b=0.0), XYData(x, y; cov_y=sparse(Tridiagonal(fill(0.01, 7), fill(0.04, 8), fill(0.01, 7))))),
        fit(line, (a=1.0, b=0.0), XYData(x, y; whitening=exponential_whitening(x, 0.2, 2.0))),
        fit(line, (a=1.0, b=0.0), XYData(x, y; sigma_y=0.2, sigma_x=0.05)),
        fit(line, (a=1.0, b=0.0), XYData(x, y; sigma_y=0.2); priors=Prior(:b, 0.0, 0.05)),
        fit(peak, start, HistogramData(0:10, counts)),
        fit(peak, start, EventData(events; extended=true, domain=(0, 10))),
    ]
    for (i, result) in enumerate(results)
        N = 2000
        bootstrap = parametric_bootstrap(result; samples=N, rng=Xoshiro(i))
        @test bootstrap.failed == 0
        # Four standard deviations of a mean and of a standard deviation from N values.
        @test vec(mean(bootstrap.samples; dims=2)) ≈ coef(result) atol = 4maximum(stderror(result)) / sqrt(N) + 0.05minimum(stderror(result))
        @test vec(std(bootstrap.samples; dims=2)) ≈ stderror(result) rtol = 4 / sqrt(2N) + 0.03
    end
    # With an estimated error size the studentized interval of a linear model is the exact one.
    result = fit(line, (a=1.0, b=0.0), XYData(x, y))
    lower, upper = confint(parametric_bootstrap(result; samples=20_000, rng=Xoshiro(9)), :a)
    exact = quantile(TDist(6), 0.975) * sqrt(s2 * inv(A'A)[1, 1])
    @test (upper - lower) / 2 ≈ exact rtol = 0.05

    # A simulated fit that rests on the bound keeps the interval finite and inside.
    bounded = fit(line, (a=1.0, b=0.1), XYData(x, y); bounds=(b=(0, Inf),))
    lower, upper = confint(parametric_bootstrap(bounded; samples=500, rng=Xoshiro(3)), :b)
    @test 0 <= lower < upper < 2confint(bounded, :b)[2]
    skewed = fit(line, (a=1.0, b=0.0), XYData(x, y; sigma_y=0.2); priors=Prior(:b, 0.0, (1.0, 3.0)))
    @test_throws ArgumentError parametric_bootstrap(skewed)

    custom = fit(CustomCost(p -> (p.a - 1)^2; nobs=3), (a=0.0,))
    @test_throws ArgumentError parametric_bootstrap(custom)
end

@testset "at a bound" begin
    # No event seen: -2 log L rises by 2m, so the limit is half the threshold.
    constant(p, x) = fill(p.m, length(x))
    none = fit(constant, (m=1.0,), CountData([1.0], [0]); bounds=(m=(0, Inf),))
    lower, upper = confint(none, :m)
    @test lower == 0
    @test upper ≈ quantile(Chisq(1), 0.95) / 2 rtol = 1e-5
    @test isnan(predict(none, 1.0; interval=:confidence).upper)

    # With b at its bound the region has two corners on the edge, where only a varies.
    limit = 5.99146454710798
    for (sign, bounds) in ((-1, (0, Inf)), (1, (-Inf, 0)))
        z = 2 .* x .+ sign .* 0.2
        resting = fit(line, (a=1.0, b=0.0), XYData(x, z; sigma_y=0.3); bounds=(b=bounds,))
        @test resting[:b] == 0
        a = x'z / x'x
        Q(a) = sum(abs2, (z .- a .* x) ./ 0.3)
        half = sqrt(limit * 0.09 / x'x)
        for names in ((:a, :b), (:b, :a)), points in (8, 41)
            region = profile(resting, names...; points)
            as, bs = names[1] === :a ? (region.x, region.y) : (region.y, region.x)
            joint = [sum(abs2, (z .- a .* x .- b) ./ 0.3) for (a, b) in zip(as, bs)] .- Q(a)
            @test all((joint .< limit * (1 + 1e-5)) .& ((abs.(bs) .< 1e-9) .| isapprox.(joint, limit; rtol=1e-5)))
            # At one of its ends in a the region touches the bound of b.
            @test (sign > 0 ? minimum(as) : maximum(as)) ≈ a - sign * half rtol = 1e-6
        end
        @test isnan(predict(resting, 5.0; interval=:confidence).upper)
    end
end

@testset "bent and open regions, $(nameof(typeof(autodiff)))" for autodiff in MODES
    # V is linear, so its range at a given K is known. The region bends from small V and K to
    # large ones; for the larger errors K has no upper limit.
    x = [0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.2]
    y = [0.09, 0.13, 0.26, 0.31, 0.47, 0.55, 0.68]
    curve(p, x) = @. p.V * x / (p.K + x)
    Q(V, K, sigma) = sum(abs2, (y .- V .* x ./ (K .+ x)) ./ sigma)
    limit = quantile(Chisq(2), 0.95)
    for sigma in (0.02, 0.15)
        result = fit(curve, (V=1.0, K=0.5), XYData(x, y; sigma_y=sigma); bounds=(K=(0, Inf),), autodiff)
        region = sigma == 0.02 ? profile(result, :K, :V) : @test_logs (:warn,) match_mode = :any profile(result, :K, :V)
        rise = Q.(region.y, region.x, sigma) .- result.chi2
        # K and V have no upper limit for the larger errors; the region is cut off there.
        cut = (region.x .== maximum(region.x)) .| (region.y .== maximum(region.y))
        @test all(r -> isapprox(r, limit; rtol=1e-5), rise[.!cut])
        @test all(rise[cut] .<= limit * (1 + 1e-5))
        inner = profile(result, :K, :V; level=0.683)
        @test maximum(inner.x) < maximum(region.x)
        ends = [k for k in range(0, maximum(region.x); length=100_001) if
            (g = x ./ (k .+ x); sum(abs2, y .- (g'y / g'g) .* g) / sigma^2 - result.chi2 <= limit)]
        @test collect(extrema(region.x)) ≈ collect(extrema(ends)) atol = 1e-3
    end
end

@testset "counts near zero" begin
    # With b held the others must move first for the model to have values at all. The
    # reference minimizes over a on the convex set where all expected counts are positive.
    t = collect(0.0:10)
    counts = [4, 5, 8, 1, 5, 2, 1, 2, 3, 1, 0]
    deviance(a, b) = 2sum(n > 0 ? m - n + n * log(n / m) : m for (n, m) in zip(counts, a .+ b .* t))
    function profiled(b)
        lo, hi = max(0.0, -10b) + 1e-12, 30.0
        for _ in 1:200
            u, v = lo + (hi - lo) / 3, hi - (hi - lo) / 3
            deviance(u, b) < deviance(v, b) ? (hi = v) : (lo = u)
        end
        return deviance(lo, b)
    end
    for autodiff in MODES
        result = fit(line, (a=-0.3, b=5.0), CountData(t, counts); autodiff)
        lower, upper = confint(result, :a)
        @test profiled(upper) - result.chi2 ≈ quantile(Chisq(1), 0.95) rtol = 1e-4
        # The lower end lies on the edge of the domain, where a refit cannot converge.
        @test isnan(lower) || isapprox(profiled(lower) - result.chi2, quantile(Chisq(1), 0.95); rtol=1e-3)
    end
end

@testset "exact data" for autodiff in MODES, truth in ([2.0, 1.0], [0.1, 0.3], [1 / 3, 1.0])
    result = fit(line, (a=1.0, b=0.0), XYData(x, truth[1] .* x .+ truth[2]); autodiff)
    for (value, (lower, upper)) in zip(truth, confint(result))
        @test lower <= value <= upper
        @test upper - lower < 1e-6
    end
end

@testset "relative errors of a new point" begin
    w = [1.0, 2, 1, 2, 1, 2, 1, 2]
    C = inv(A' * Diagonal(1 ./ w .^ 2) * A)
    fitted = C * (A' * (y ./ w .^ 2))
    variance = sum(abs2, (y .- A * fitted) ./ w) / 6
    half = quantile(TDist(6), 0.975) * sqrt(variance * (1.5^2 + [3.0, 1.0]' * C * [3.0, 1.0]))
    for factor in (0.1, 1.0, 10.0)
        result = fit(line, (a=1.0, b=0.0), XYData(x, y; sigma_y=factor .* w, absolute_sigma=false))
        band = predict(result, 3.0; interval=:prediction, sigma_y=1.5factor)
        @test band.upper - band.prediction ≈ half rtol = 1e-6
    end
end

@testset "no intervals without a valid fit" begin
    result = fit(line, (a=1.0, b=0.0), XYData(x, y; sigma_y=0.2); fixed=(:b,))
    @test all(isnan, confint(result)[2])
    @test_throws ArgumentError confint(result, :b)
    @test_throws ArgumentError confint(result, :c)
    @test_throws DomainError confint(result, :a; level=95)
    @test_throws ArgumentError confint(result, :a; method=:bootstrap)
    @test_throws ArgumentError profile(result, :a, :a)
    @test_throws ArgumentError predict(result, 1.0; interval=:both)
    undetermined = fit((p, x) -> (@. (p.a + p.b) * x), (a=1.0, b=0.0), XYData(x, y; sigma_y=0.2))
    @test_throws ArgumentError confint(undetermined)

    # A fit in a side minimum: the profile finds the better one and says so.
    wave(p, x) = @. sin(p.w * x)
    t = collect(0.0:0.25:5.0)
    side = fit(wave, (w=4.0,), XYData(t, wave((w=2.0,), t); sigma_y=5.0))
    if converged(side) && abs(side[:w] - 2) > 0.1
        @test_throws ErrorException confint(side, :w; level=0.9999)
    else
        @test_broken false
    end
end
