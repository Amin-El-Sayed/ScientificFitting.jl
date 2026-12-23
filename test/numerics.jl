include("nist_strd.jl")

digits_correct(value, reference) = -log10(max(abs(value - reference) / abs(reference), 1e-12))

@testset "NIST StRD, $(nameof(typeof(autodiff)))" for autodiff in MODES
    @testset "$(problem.name), start $i" for problem in NIST, i in 1:2
        # Without dual numbers this start leads to a region where the data no longer
        # determine the parameters. The fit must say so.
        hopeless = problem.name == "MGH17" && i == 1 && autodiff isa AutoFiniteDiff
        result = fit(problem.model, problem.starts[i], XYData(problem.x, problem.y); autodiff)
        if hopeless && !converged(result)
            @test_skip converged(result)
            continue
        end
        @test converged(result)
        # The sum of squares of Lanczos1 is at the rounding level of the data.
        problem.name == "Lanczos1" || @test result.chi2 ≈ problem.certified_rss rtol = 1e-6
        # Sums of exponentials may come back in another order.
        order = problem.name == "MGH17" && result[2] < result[3] ? [1, 3, 2, 5, 4] : eachindex(problem.certified)
        @test minimum(digits_correct.(coef(result)[order], problem.certified)) > 4
        problem.name == "Lanczos1" ||
            @test minimum(digits_correct.(stderror(result)[order], problem.certified_stderror)) > 3
    end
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

@testset "models that differentiate internally" begin
    x = collect(0.0:0.5:5.0)
    slope(p, t) = ForwardDiff.derivative(s -> p.a * exp(-s / p.tau), t)
    result = fit((p, x) -> slope.(Ref(p), x), (a=2.0, tau=1.0), XYData(x, @.(-3 / 2 * exp(-x / 2)); sigma_y=0.01))
    @test converged(result)
    @test collect(result.params) ≈ [3, 2]
end
