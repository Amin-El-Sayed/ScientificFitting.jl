codes(diagnosis) = first.(diagnosis.problems)
straight(p, x) = @. p.m * x + p.b
start = (m=1.0, b=0.0)

@testset "outlier in correlated data, $(nameof(typeof(autodiff)))" for autodiff in MODES
    x = collect(1.0:20)
    y = 2 .* x .+ 0.3 .* sin.(11 .* x)
    y[7] += 2
    C = [0.09 * (i == j ? 1.0 : abs(i - j) == 1 ? 0.4 : 0.0) for i in 1:20, j in 1:20]
    # The test quantity of point i is the fitted size of an extra shift of that point over its error.
    shift_over_error = map(1:20) do i
        A = [x ones(20) (1:20 .== i)]
        covariance = inv(A' * (C \ A))
        (covariance * (A' * (C \ y)))[3] / sqrt(covariance[3, 3])
    end
    for cov_y in (C, sparse(C))
        result = fit(straight, start, XYData(x, y; cov_y); autodiff)
        checks = ScientificFitting.ResidualMap(result)
        w = checks(residuals(result))
        @test w ./ w[1] ≈ shift_over_error ./ shift_over_error[1] rtol = 1e-6
        @test argmax(abs.(w)) == 7
        @test :outlier in codes(diagnose(result))
    end
end

@testset "wrong shape is found in any order of the points" begin
    x = collect(range(0, 3; length=30))
    y = @. x + 0.12 * x^2 + 0.05 * sin(40x)
    order = randperm(Xoshiro(1), 30)
    for i in (1:30, order)
        diagnosis = diagnose(fit(straight, start, XYData(x[i], y[i])))
        @test codes(diagnosis) == [:residuals_ordered]
        @test isnan(diagnosis.pvalues.size)
    end
end

@testset "waves in many points are found" begin
    # Neighbors deviate alike, but over a tenth of all points the waves cancel.
    x = collect(0:299) ./ 6
    y = 0.05 .* sin.(2π .* x ./ 1.7) .+ 0.05 .* randn(Xoshiro(1), 300)
    @test codes(diagnose(fit(straight, start, XYData(x, y; sigma_y=0.061)))) == [:residuals_ordered]
end

@testset "size of the residuals and bounds" begin
    x = collect(1.0:30)
    y = 2 .* x .+ quantile.(Normal(), ((1:30) .- 0.5) ./ 30)[randperm(Xoshiro(2), 30)]
    @test isempty(diagnose(fit(straight, start, XYData(x, y; sigma_y=1))).problems)
    @test codes(diagnose(fit(straight, start, XYData(x, y; sigma_y=0.5)))) == [:residuals_large]
    @test codes(diagnose(fit(straight, start, XYData(x, y; sigma_y=2)))) == [:residuals_small]
    @test :at_bound in codes(diagnose(fit(straight, start, XYData(x, y; sigma_y=1); bounds=(m=(0, 1.5),))))
    @test codes(diagnose(fit((p, x) -> (p.m + p.b) .* x, start, XYData(x, y; sigma_y=1)))) == [:not_converged]
end

@testset "false alarms, $kind" for (seed, kind) in enumerate((:known, :estimated, :counts))
    rng = Xoshiro(seed)
    x = collect(range(0, 5; length=25))
    m = 3 .* x .+ 4
    alarms = count(1:300) do _
        data = kind === :counts ? CountData(x, rand.(rng, Poisson.(m))) :
            XYData(x, m .+ randn(rng, 25); sigma_y=kind === :known ? 1.0 : nothing)
        !isempty(diagnose(fit(straight, (m=3.0, b=4.0), data)).problems)
    end
    # At most three checks at 2 % each; four standard deviations of the count.
    expected = 300 * (1 - 0.98^(kind === :estimated ? 2 : 3))
    @test abs(alarms - expected) <= 4sqrt(expected)
end

@testset "numbers as they are quoted" begin
    for (value, error, text) in (
            (4.8112, 0.3968, "4.81 ± 0.40"), (123456.0, 12.0, "123456 ± 12"), (1234.5, 678.0, "1230 ± 680"),
            (1.2345e-9, 3.4e-11, "(1.234 ± 0.034)e-9"), (5.0, 0.0998, "5.00 ± 0.10"), (-0.001, 0.5, "0.00 ± 0.50"),
            (6.02e23, 1e20, "(6.0200 ± 0.0010)e23"), (2.5, NaN, "2.5"))
        @test ScientificFitting._quote(value, error) == text
    end
    @test ScientificFitting._quote_interval(4.8112, 0.3968, (4.0454, 5.6874)) == "[4.05, 5.69]"
    @test ScientificFitting._quote_interval(1.2345e-9, 3.4e-11, (1.1668e-9, Inf)) == "[1.167, Inf]e-9"
    # A parameter at its bound has no error, but its limit counts.
    @test ScientificFitting._quote_interval(0.0, NaN, (0.0, 0.0367722)) == "[0.000, 0.037]"
    @test ScientificFitting._quote_interval(1.95, NaN, (1.8896, 1.95)) == "[1.890, 1.950]"
    @test ScientificFitting._quote_interval(1.95, NaN, (-Inf, 1.95)) == "[-Inf, 1.95]"
end

@testset "display and report for every kind of data" begin
    x = collect(1.0:8)
    y = [2.1, 3.9, 6.2, 7.8, 10.1, 12.2, 13.8, 16.1]
    events = collect(range(0.1, 7.9; length=60))
    peak(p, x) = @. p.m * x + p.b
    results = [
        fit(straight, start, XYData(x, y; sigma_y=0.2)),
        fit(straight, start, XYData(x, y)),
        fit(straight, start, XYData(x, y; sigma_y=0.2, sigma_x=0.1); fixed=(:b,)),
        fit(straight, start, XYData(x, y; relative_sigma_y=0.05)),
        fit(straight, start, CountData(x, round.(y)); bounds=(b=(0, Inf),)),
        fit([straight, straight], start, [XYData(x, y; sigma_y=0.2), HistogramData(0:8, round.(y))]; priors=Prior(:b, 0, 1)),
        fit(peak, (m=0.1, b=7.0), EventData(events; extended=true, domain=(0, 8))),
        fit(CustomCost(p -> (p.m - 1)^2 + (p.b - 2)^2; nobs=5), start),
        fit(straight, start, XYData(x, 2 .* x)),                       # exact data
    ]
    for result in results
        @test converged(result)
        text = sprint(show, MIME"text/plain"(), result)
        @test count('\n', text) <= 3
        report = sprint(fit_report, result)
        @test endswith(report, '\n') && !endswith(report, "\n\n")
        # Every free parameter not at a bound has a row with its error.
        @test count('±', report) == 1 + count(isfinite, stderror(result))
    end
    failed = fit((p, x) -> (p.m + p.b) .* x, start, XYData(x, y; sigma_y=1))
    @test !occursin('±', sprint(show, MIME"text/plain"(), failed))
    @test !occursin('±', sprint(fit_report, failed))
end
