@setup_workload begin
    x = collect(0.5:1.0:7.5)
    y = [0.8, 2.9, 4.7, 6.8, 8.7, 10.9, 12.8, 15.1]
    line(p, x) = @. p.a * x + p.b
    curve(p, x) = @. p[1] * x + p[2] + p[3] * x^2
    density(p, x) = @. exp(-((x - p.a) / p.b)^2 / 2) / (p.b * sqrt(2π))
    @compile_workload begin
        for autodiff in (AutoForwardDiff(), AutoFiniteDiff())
            result = fit(line, (a=1.0, b=0.5), XYData(x, y; sigma_y=0.2); autodiff)
            sprint(fit_report, result)
            profile(result, :a, :b; points=8)
            predict(result, x; interval=:confidence)
            fit(line, (a=1.0, b=0.5), XYData(x, y; sigma_y=0.2); autodiff, bounds=(b=(-5, 5),), priors=Prior(:b, 0, 1))
            fit(curve, [1.0, 0.5, 0.0], XYData(x, y); autodiff)
            fit(line, (a=1.0, b=2.0), HistogramData(0:8, round.(y)); autodiff)
            fit(density, (a=0.1, b=1.0), EventData([-1.0, 0.2, 0.4, 1.1, -0.3]); autodiff)
        end
    end
end
