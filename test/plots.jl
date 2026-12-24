# Checks the finished layout of every plot: nothing is cut off, no two texts overlap,
# the width is that of the style and the text is legible in print.

using ScientificFitting, CairoMakie, Distributions, Random, Test
using CairoMakie.Makie: Makie, Rect2d, Text, Scatter, viewport

const PT_PER_UNIT = 0.75

function each_plot(f, scene)
    scene.visible[] || return
    visit(plot) = (f(plot, scene); foreach(visit, plot.plots))
    foreach(visit, scene.plots)
    foreach(child -> each_plot(f, child), scene.children)
end

"""Bounding box, in pixels of the figure, and font size of every visible text."""
function texts(figure)
    Makie.update_state_before_display!(figure)
    found = @NamedTuple{box::Rect2d, size::Float64, text::String}[]
    each_plot(figure.scene) do plot, scene
        plot isa Text && plot.visible[] || return
        origin = viewport(scene)[].origin
        strings, boxes = plot.text[], Makie.string_boundingboxes(plot)
        strings = strings isa AbstractVector ? strings : [strings]
        # Formatted text comes in several boxes, which belong together.
        length(strings) == 1 && (boxes = [reduce(union, boxes)])
        size = minimum(plot.fontsize[])
        for (string, box) in zip(strings, boxes)
            (isempty(strip(Base.string(string))) || !all(isfinite, box.widths)) && continue
            push!(found, (; box=Rect2d(box.origin[1] + origin[1], box.origin[2] + origin[2], box.widths[1], box.widths[2]),
                size=Float64(size), text=Base.string(string)))
        end
    end
    return found
end

overlap(a, b, i) = min(a.origin[i] + a.widths[i], b.origin[i] + b.widths[i]) - max(a.origin[i], b.origin[i])

function problems(figure, millimeters)
    all_texts = texts(figure)
    width, height = size(figure.scene)
    found = String[]
    isapprox(width, millimeters / 25.4 * 72 / PT_PER_UNIT; atol=1) || push!(found, "width $width")
    for (; box, size, text) in all_texts
        all(box.origin .>= -1) && all(box.origin .+ box.widths .<= (width, height) .+ 1) || push!(found, "'$text' is cut off")
        size * PT_PER_UNIT >= 7 || push!(found, "'$text' is only $(size * PT_PER_UNIT) pt")
    end
    for i in eachindex(all_texts), j in (i + 1):lastindex(all_texts)
        a, b = all_texts[i], all_texts[j]
        overlap(a.box, b.box, 1) > 1 && overlap(a.box, b.box, 2) > 2 && push!(found, "'$(a.text)' on '$(b.text)'")
    end
    for axis in figure.content, legend in figure.content
        axis isa Axis && legend isa Union{Legend, Label} || continue
        a, b = Rect2d(viewport(axis.scene)[]), Rect2d(legend.layoutobservables.computedbbox[])
        overlap(a, b, 1) > 1 && overlap(a, b, 2) > 1 && push!(found, "legend or label on an axis")
    end
    return found
end

decay(p, x) = @. p.A * exp(-x / p.tau) + p.b
peak(p, x) = @. p.S * exp(-((x - p.mu) / p.sigma)^2 / 2) / (p.sigma * sqrt(2pi)) + p.b0
rng = Xoshiro(1)
x = collect(0:0.5:6)
y = decay((A=5.0, tau=2.0, b=0.5), x) .+ 0.3 .* randn(rng, 13)
start = (A=4.0, tau=1.0, b=0.0)
free = (sigma=(0, Inf), b0=(0, Inf))
events = filter(e -> 0 < e < 10, [5 .+ 0.4 .* randn(rng, 400); 10 .* rand(rng, 600)])
edges = 0:0.25:10
counts = [count(e -> lo <= e < lo + 0.25, events) for lo in edges[1:(end - 1)]]
times = collect(0.0:40)
reference = fit(decay, start, XYData(x, y; sigma_y=0.3))
cases = [
    "plain" => (reference, (; xlabel="Time", xunit="µs", ylabel="Voltage", yunit="V")),
    "no errors" => (fit(decay, start, XYData(x, y)), (;)),
    "errors in x" => (fit(decay, start, XYData(x, y; sigma_y=0.3, sigma_x=0.1)), (;)),
    "small numbers" => (fit(decay, (A=4e-19, tau=1e-9, b=0.0), XYData(1e-9 .* x, 1e-19 .* y; sigma_y=3e-20)),
        (; xlabel="Time", xunit="s", ylabel="Energy", yunit="J")),
    "large offset" => (fit(decay, (A=4.0, tau=1.0, b=1e6), XYData(x, y .+ 1e6; sigma_y=0.3)), (;)),
    "histogram" => (fit(peak, (S=300.0, mu=4.8, sigma=0.5, b0=50.0), HistogramData(edges, counts); bounds=free), (; xlabel="Mass", xunit="GeV")),
    "events" => (fit(peak, (S=300.0, mu=4.8, sigma=0.5, b0=50.0), EventData(events; extended=true, domain=(0, 10)); bounds=free), (; xlabel="Mass", xunit="GeV")),
    "logarithmic" => (fit(decay, (A=150.0, tau=5.0, b=1.0), CountData(times, rand.(rng, Poisson.(200 .* exp.(-times ./ 6) .+ 2))); bounds=(b=(0, Inf),)), (; yscale=log10)),
    "both logarithmic" => (reference, (; xscale=log10, yscale=log10)),
    "two data sets" => (fit([decay, decay], start, [XYData(x, y; sigma_y=0.3), XYData(x, y .+ 0.2; sigma_y=0.3)]), (; labels=["Morning", "Afternoon"])),
    "held and at bound" => (fit(decay, start, XYData(x, y; sigma_y=0.3); fixed=:b, bounds=(tau=(0, 1.5),)), (;)),
]
# Four parameters, one of them negative, leave little room for the ticks.
four = fit((p, x) -> decay(p, x) .+ p.c .* x, (A=90.0, tau=2.0, b=0.0, c=0.0), XYData(x, 20 .* y; sigma_y=1.0))
# Data sets with the limits of a logarithmic axis, bins of two widths and an open region.
push!(cases, "below zero" => (fit((p, x) -> @.(p.A * exp(-x / p.tau)), (A=90.0, tau=2.0),
    XYData(0:8, [98.0, 53.1, 29.2, 14.6, 9.1, 3.2, 3.4, 0.9, 1.2]; sigma_y=1.0)), (; yscale=log10)))
push!(cases, "six data sets" => (fit(fill(decay, 6), start, [XYData(x, y .+ 0.1i; sigma_y=0.3) for i in 1:6]), (;)))
styles = isempty(ARGS) ? (:journal, :thesis, :screen) : Tuple(Symbol.(ARGS))

@testset "plots" begin
    @testset "$style" for style in styles
        width = ScientificFitting.PLOT_STYLES[style].width
        @testset "$name" for (name, (result, options)) in cases, dark in (false, true)
            @test problems(plot_fit(result; style, dark, options...), width) == []
        end
        @test problems(plot_fit(reference; style, width=120, residuals=false, panel=true), 120) == []
        @test problems(plot_profile(reference, :tau; style), width) == []
        @test problems(plot_profile(reference, :A, :tau; style, labels=(tau="τ (µs)",)), width) == []
        @test problems(plot_profile(reference; style), width) == []
        @test problems(plot_profile(four; style), width) == []
    end

    @testset "content" begin
        data = ScientificFitting.PlotData(reference, 1)
        @test data.pulls ≈ (y .- reference(x)) ./ 0.3
        @test data.lower ≈ predict(reference, data.curve_x; interval=:confidence, level=0.95).lower
        histogram, _ = cases[6][2]
        wide = fit(peak, histogram.params, HistogramData([0; 4:0.25:6; 10], [sum(counts[1:16]); counts[17:24]; sum(counts[25:end])]); bounds=free)
        # Bins of different width share one density: each is its count over its width.
        shown = ScientificFitting.PlotData(wide, 1)
        @test shown.y[1] ≈ sum(counts[1:16]) / 4
        @test shown.y[2] ≈ counts[17] / 0.25
        # The same holds for two histograms in one axis.
        double = [sum(counts[i:(i + 1)]) for i in 1:2:39]
        both = fit([peak, peak], histogram.params, [HistogramData(edges, counts), HistogramData(0:0.5:10, double)]; bounds=free)
        first_shown, second_shown = ScientificFitting._plot_data(both, 1:2)
        @test first_shown.y ≈ counts ./ 0.25
        @test second_shown.y ≈ double ./ 0.5
        # The curve, integrated over the range, gives the expected number of events.
        for i in (6, 7)
            shown = ScientificFitting.PlotData(cases[i][2][1], 1)
            step = shown.curve_x[2] - shown.curve_x[1]
            @test sum(shown.curve) * step / shown.bin ≈ length(events) rtol = 0.01
        end
    end

    @testset "own figure" begin
        figure = Figure(size=(900, 400))
        (; axis, residual_axis) = plot_fit!(figure[1, 1], reference; panel=false)
        plot_fit!(figure[1, 2], reference; panel=false, residuals=false)
        axis.title = "Run 1"
        @test residual_axis isa Axis
        @test problems(figure, 900 * 25.4 / 96) == []
        @test_throws ArgumentError plot_fit(reference; style=:sans)
        @test_throws ArgumentError plot_fit(reference; yscale=sqrt)
        @test_throws DomainError plot_fit(fit((p, x) -> p.a .* x, (a=1.0,), XYData([-2.0, -1.0], [1.0, 2.0])); xscale=log10)
        @test_throws DimensionMismatch plot_fit(reference; labels=["a", "b"])
    end
end
