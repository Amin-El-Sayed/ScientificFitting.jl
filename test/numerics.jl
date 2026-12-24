include("nist_strd.jl")

digits_correct(value, reference) = -log10(max(abs(value - reference) / abs(reference), 1e-12))

# Every fit reproduces the certified values or says that it failed. Two of the difficult
# starts, of MGH17 and BoxBOD, depend on the derivatives and the version of the solver.
@testset "NIST StRD, $(nameof(typeof(autodiff)))" for autodiff in MODES
    failed = 0
    @testset "$(problem.name), start $i" for problem in NIST, i in 1:2
        result = fit(problem.model, problem.starts[i], XYData(problem.x, problem.y); autodiff)
        if !converged(result)
            failed += 1
            continue
        end
        # Sums of exponentials may come back in another order.
        order = problem.name == "MGH17" && result[2] < result[3] ? [1, 3, 2, 5, 4] :
            startswith(problem.name, "Lanczos") ? vec([1 2]' .+ 2 .* (sortperm(coef(result)[2:2:6])' .- 1)) :
            eachindex(problem.certified)
        @test minimum(digits_correct.(coef(result)[order], problem.certified)) > 4
        # The sum of squares of Lanczos1 is at the rounding level of the data.
        problem.name == "Lanczos1" && continue
        @test result.chi2 ≈ problem.certified_rss rtol = 1e-6
        @test minimum(digits_correct.(stderror(result)[order], problem.certified_stderror)) > 3
    end
    @test failed <= 2
end

@testset "results do not depend on units, $(nameof(typeof(autodiff)))" for autodiff in MODES
    for name in ("Rat42", "Gauss1", "Misra1a", "Chwirut2"), weighted in (false, true)
        problem = only(filter(q -> q.name == name, NIST))
        k, n = length(problem.certified), length(problem.y)
        for (odd, even, c) in ((1e12, 1e-6, 1.0), (1e-6, 1e12, 1.0), (1.0, 1.0, 1e-12), (1.0, 1.0, 1e9))
            unit = [isodd(j) ? odd : even for j in 1:k]
            sigma_y = weighted ? c * sqrt(problem.certified_rss / (n - k)) : nothing
            result = fit((p, x) -> c .* problem.model(p ./ unit, x), problem.starts[2] .* unit,
                XYData(problem.x, c .* problem.y; sigma_y); autodiff)
            @test converged(result)
            @test coef(result) ≈ problem.certified .* unit rtol = 1e-4
            @test stderror(result) ./ unit ≈ problem.certified_stderror rtol = 1e-3
        end
    end
end

@testset "success is claimed only at a minimum, $(nameof(typeof(autodiff)))" for autodiff in MODES
    x = collect(1.0:5.0)
    # Only the sum of the parameters is determined.
    result = fit((p, x) -> (p.a + p.b) .* x, (a=1.0, b=1.0), XYData(x, 2x; sigma_y=0.1); autodiff)
    @test !converged(result)
    @test stderror(result) == [Inf, Inf]
    # The model does not depend on b at all; a is unaffected.
    result = fit((p, x) -> p.a .* x .+ 0 .* p.b, (a=1.0, b=1.0), XYData(x, 2x; sigma_y=0.1); autodiff)
    @test !converged(result)
    @test stderror(result)[1] ≈ 0.1 / norm(x) rtol = 1e-6
    @test stderror(result)[2] == Inf
    # Far too small errors: the minimum is located only to the rounding error of chi2.
    sigma_y = autodiff isa AutoForwardDiff ? 1e-6 : 1e-4
    exact = fit((p, x) -> p.a .* x .+ p.b, (a=1.0, b=1.0), XYData(x, [2.1, 3.9, 6.2, 7.8, 10.1]; sigma_y); autodiff)
    @test converged(exact)
    @test coef(exact) ≈ [x ones(5)] \ [2.1, 3.9, 6.2, 7.8, 10.1]
    # A saddle point has zero gradient but is no minimum.
    saddle = CustomCost(p -> p[1]^2 - p[2]^2 + p[2]^4; nobs=1)
    @test !converged(fit(saddle, [0.0, 0.0]; autodiff, maxiters=0))
    result = fit(saddle, [1.0, 0.1]; autodiff)
    @test converged(result)
    @test abs.(coef(result)) ≈ [0, sqrt(0.5)] atol = 1e-5
    # One iteration is not enough.
    @test !converged(fit((p, x) -> @.(p.a * exp(p.b * x)), (a=1.0, b=1.0),
        XYData(x, @.(3 * exp(-0.5x)); sigma_y=0.01); maxiters=1, autodiff))
end

@testset "awkward scales and bounds, $(nameof(typeof(autodiff)))" for autodiff in MODES
    # A spectral line: narrow compared with its position.
    peak(p, x) = @. p.h * exp(-((x - p.x0) / p.w)^2 / 2) + p.b
    x = collect(range(655.5, 657; length=60))
    truth = (h=5.0, x0=656.28, w=0.05, b=1.0)
    result = fit(peak, (h=4.0, x0=656.31, w=0.065, b=0.5), XYData(x, peak(truth, x); sigma_y=0.05); autodiff)
    @test converged(result)
    @test coef(result) ≈ collect(truth) rtol = 1e-8

    # A parabola over calendar years, against the same fit in centered x.
    year = big.(2000.0:2020)
    y = @. 3 + 0.2 * (year - 2010) + 0.1 * sin(7year)
    A = [ones(21) year year .^ 2]
    exact = sqrt.(diag(inv(A'A))) .* 0.1
    result = fit((p, x) -> @.(p[1] + p[2] * x + p[3] * x^2), [0.0, 0.0, 0.0], XYData(Float64.(year), Float64.(y); sigma_y=0.1); autodiff)
    @test converged(result)
    @test stderror(result) ≈ exact rtol = 5e-3

    # The model exists only inside the bounds, and the minimum lies on the edge.
    t = collect(1.0:20)
    law(p, x) = @. p.a * (1 - x / p.c)^1.5
    result = fit(law, (a=1.5, c=25.0), XYData(t, law((a=2.0, c=20.0), t); sigma_y=0.01); bounds=(c=(20, Inf),), autodiff)
    @test converged(result)
    @test coef(result) ≈ [2, 20]

    # Bounds on a likelihood fit, near, far, and extremely far.
    events = quantile.(Normal(5, 2), ((1:400) .- 0.5) ./ 400)
    for sigma in (0.5, 1.0, 3.0, 6.0), upper in (100.0, 1e15, Inf)
        result = fit((p, x) -> (@. exp(-((x - p.mu) / p.s)^2 / 2) / (p.s * sqrt(2π))), (mu=4.0, s=sigma), EventData(events);
            bounds=(s=(0, upper),), autodiff)
        @test converged(result)
        @test coef(result) ≈ [mean(events), std(events; corrected=false)] rtol = 1e-6
    end
end

@testset "models that differentiate internally" begin
    x = collect(0.0:0.5:5.0)
    slope(p, t) = ForwardDiff.derivative(s -> p.a * exp(-s / p.tau), t)
    result = fit((p, x) -> slope.(Ref(p), x), (a=2.0, tau=1.0), XYData(x, @.(-3 / 2 * exp(-x / 2)); sigma_y=0.01))
    @test converged(result)
    @test collect(result.params) ≈ [3, 2]
end
