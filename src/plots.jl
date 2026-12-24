# What a plot of a fit shows, independent of the plotting package. The drawing itself is
# in ext/ScientificFittingMakieExt.jl and, for Python, in matplotlib.

"""The eight colors of Okabe and Ito, distinguishable with all common forms of color blindness."""
const OKABE_ITO = (black="#000000", orange="#E69F00", skyblue="#56B4E9", green="#009E73",
    yellow="#F0E442", blue="#0072B2", vermillion="#D55E00", purple="#CC79A7")

# Lengths in mm, text and lines in pt. Each style has one purpose.
const PLOT_STYLES = (
    journal=(width=86, aspect=0.68, latex=false, text=8, line=1.2, axis=0.6, marker=4.0, frame=true, grid=false, panel=false),
    thesis=(width=150, aspect=0.6, latex=true, text=10, line=1.4, axis=0.6, marker=5.0, frame=true, grid=false, panel=true),
    screen=(width=254, aspect=0.52, latex=false, text=16, line=2.8, axis=1.1, marker=9.0, frame=false, grid=true, panel=true))

function _plot_style(style)
    haskey(PLOT_STYLES, style) || throw(ArgumentError(
        "style must be :journal (one column, 86 mm), :thesis (150 mm, LaTeX fonts), or :screen (notebooks and slides), got $(repr(style))"))
    return PLOT_STYLES[style]
end

"""
Points, error bars, curve, band and pulls of one data set. `pulls` are the deviations over
the standard uncertainty of each point, estimated from the scatter if it was not given.
Histograms and events are shown as counts per bin of width `bin`.
"""
struct PlotData
    x::Vector{Float64}
    y::Vector{Float64}
    sigma_x::Union{Nothing, Vector{Float64}}
    sigma_y::Union{Nothing, Vector{Float64}}
    pulls::Union{Nothing, Vector{Float64}}
    curve_x::Vector{Float64}
    curve::Vector{Float64}
    lower::Union{Nothing, Vector{Float64}}
    upper::Union{Nothing, Vector{Float64}}
    bin::Union{Nothing, Float64}
end

"""The data sets to be drawn into one axis, with counts per bin of the same width."""
function _plot_data(result::FitResult, datasets; options...)
    data = [PlotData(result, i; options...) for i in datasets]
    bins = [d.bin for d in data if d.bin !== nothing]
    all(bin -> isapprox(bin, bins[1]; rtol=1e-6), bins) && return data
    return map(data) do d
        d.bin === nothing && return d
        per_unit(v) = v === nothing ? nothing : v ./ d.bin
        PlotData(d.x, per_unit(d.y), d.sigma_x, per_unit(d.sigma_y), d.pulls, d.curve_x, per_unit(d.curve),
            per_unit(d.lower), per_unit(d.upper), 1.0)
    end
end

function PlotData(result::FitResult, dataset::Integer; level::Real=0.95, xlims=nothing, logx::Bool=false, points::Integer=1000)
    1 <= dataset <= length(result.problem.data) || throw(ArgumentError("there is no data set number $dataset"))
    term = result.problem.terms[dataset]
    (; x, y, sigma_x, sigma_y, pulls, range, factor, bin) = _points(term, result)
    if logx
        shown = x .> 0
        any(shown) || throw(DomainError(maximum(x), "a logarithmic axis needs positive x"))
        x, y, sigma_x, sigma_y, pulls = map(v -> v === nothing ? nothing : v[shown], (x, y, sigma_x, sigma_y, pulls))
    end
    lo, hi = extrema(Float64.(something(xlims, range)))
    lo < hi || ((lo, hi) = (lo - 0.5, hi + 0.5))
    logx && lo <= 0 && (lo = minimum(x))
    curve_x = logx ? exp10.(Base.range(log10(lo), log10(hi); length=points)) : collect(Base.range(lo, hi; length=points))
    if SciMLBase.successful_retcode(result)
        (; prediction, lower, upper) = predict(result, curve_x; interval=:confidence, level, dataset)
        return PlotData(x, y, sigma_x, sigma_y, pulls, curve_x, factor .* prediction, factor .* lower, factor .* upper, bin)
    end
    return PlotData(x, y, sigma_x, sigma_y, pulls, curve_x, factor .* result(curve_x; dataset), nothing, nothing, bin)
end

_points(term::CustomTerm, result) = throw(ArgumentError("a CustomCost has no curve to plot; use plot_profile"))
function _points(term::Union{GaussianTerm, ErrorsInXTerm, RelativeNoiseTerm}, result)
    x = _real_x(term.x)
    f = _expected(term, result.values)
    unknown = term isa GaussianTerm && term.noise.scale === :unknown
    sigma_y = sqrt(result.scale) .* _sigma_y(term, result.values, length(x))
    sigma_x = term isa GaussianTerm || term.variance_x === nothing ? nothing : sqrt(result.scale) .* _sigma(term.variance_x)
    total = sigma_x === nothing ? sigma_y :
        hypot.(sigma_y, sigma_x .* _values_and_slopes(term.autodiff, z -> term.model(result.values, z), x, sigma_x)[2])
    return (; x, term.y, sigma_x, sigma_y=unknown ? nothing : sigma_y, pulls=(term.y .- f) ./ total,
        range=extrema(x), factor=1.0, bin=nothing)
end
_sigma_y(term::Union{GaussianTerm, ErrorsInXTerm}, p, n) = _marginal_sigma(term.noise.whitener) .* ones(n)
_sigma_y(term::RelativeNoiseTerm, p, n) = sqrt.(_values_and_variances(term, p)[2])

function _points(term::PoissonTerm, result)
    pulls, n = _pull(term, result.values), term.counts
    if term.mean isa CountMean
        x = _real_x(term.mean.x)
        return (; x, y=n, sigma_x=nothing, sigma_y=sqrt.(n), pulls, range=extrema(x), factor=1.0, bin=nothing)
    end
    edges = only(data.edges for (data, t) in zip(result.problem.data, result.problem.terms) if t === term)
    # Bins of different width are comparable only as counts per unit of x.
    width = diff(edges)
    bin = all(w -> isapprox(w, width[1]; rtol=1e-6), width) ? width[1] : 1.0
    x = (edges[1:(end - 1)] .+ edges[2:end]) ./ 2
    return (; x, y=n .* bin ./ width, sigma_x=nothing, sigma_y=sqrt.(n) .* bin ./ width, pulls,
        range=(first(edges), last(edges)), factor=bin, bin)
end

function _points(term::EventTerm, result)
    events = _real_x(term.events)
    lo, hi = term.total === nothing ? extrema(events) : (first(term.total.edges), last(term.total.edges))
    spread = quantile(events, 0.75) - quantile(events, 0.25)
    # Freedman and Diaconis.
    bins = clamp(spread > 0 ? ceil(Int, (hi - lo) / (2spread / cbrt(length(events)))) : 10, 10, 100)
    edges = range(lo, hi; length=bins + 1)
    n = zeros(bins)
    for event in events
        n[clamp(searchsortedlast(edges, event), 1, bins)] += 1
    end
    bin = step(edges)
    return (; x=collect(edges[1:bins] .+ bin / 2), y=n, sigma_x=nothing, sigma_y=sqrt.(n), pulls=nothing,
        range=(lo, hi), factor=bin * (term.total === nothing ? length(events) : 1), bin=Float64(bin))
end

_real_x(x::Vector{Float64}) = x
_real_x(x) = throw(ArgumentError("a plot needs one real number per point as x"))

"""
Lines of the panel beside a plot: main part and subscript of the parameter name, its value
with error, the power of ten of both, and a remark. Other lines have only a `text`.
"""
function _panel(result::FitResult)
    (; problem, minimum, chi2, ndf, pvalue, scale) = result
    parameters, sigma, ok = problem.parameters, stderror(result), SciMLBase.successful_retcode(result)
    lines = map(eachindex(parameters.names)) do i
        j = findfirst(==(i), parameters.free)
        note = j === nothing ? " (held)" : ok && minimum.active[j] ? " (at bound)" : ""
        text, power = ok ? _digits(result.values[i], sigma[i]) : ([_plain(result.values[i])], 0)
        base, sub = _symbol_parts(parameters.names[i])
        return (; base, sub, text=_minus(join(text, " ± ")), power, note)
    end
    remark(text) = push!(lines, (; base="", sub="", text=_minus(text), power=0, note=""))
    if !ok
        remark("The fit failed")
    elseif isfinite(chi2) && problem.scale_known
        remark("χ²/ndf = $(round(chi2; digits=1))/$ndf")
        isfinite(pvalue) && remark("p $(_probability(pvalue))")
    elseif isfinite(chi2)
        remark("scatter = $(_round(sqrt(scale))), ndf = $ndf")
    end
    return lines
end
_minus(text) = replace(text, "-" => "−")

const _GREEK = Dict(zip(split("alpha beta gamma delta epsilon zeta eta theta kappa lambda mu nu xi pi rho sigma tau phi chi psi omega Gamma Delta Theta Lambda Sigma Phi Psi Omega"),
    split("α β γ δ ε ζ η θ κ λ μ ν ξ π ρ σ τ φ χ ψ ω Γ Δ Θ Λ Σ Φ Ψ Ω")))

"""Main part and subscript of a parameter name: `:tau_1` gives `("τ", "1")`, `:x0` gives `("x", "0")`."""
function _symbol_parts(name)
    base, sub = something(match(r"^(.+?)_(.+)$", string(name)), match(r"^([A-Za-z]+)(\d+)$", string(name)), (string(name), ""))
    return String(get(_GREEK, base, base)), String(get(_GREEK, sub, sub))
end

"""
    plot_fit(result; style=:screen, kwargs...) -> Figure

Data, fitted curve with its confidence band, and pulls, that is, deviations in units of the
standard uncertainty. Works for all data with a curve; histograms and events are drawn as
counts per bin, or per unit of `x` if the bins differ. Load a Makie backend first, for example `using CairoMakie`.

  - `style`: `:journal` for one column of a journal (86 mm wide, 8 pt), `:thesis` for a
    text width of 150 mm with LaTeX fonts, `:screen` for notebooks and slides.
  - `width`: another width in mm. Text keeps its size, the height follows the content.
  - `dark=true`: dark background.
  - `xlabel`, `ylabel`, `xunit`, `yunit`: labels. A power of ten common to all ticks is put
    before the unit.
  - `xscale`, `yscale`: `identity` or `log10`.
  - `dataset`: number or numbers of the data sets to draw, all by default; `labels` names them.
  - `level=0.95`: confidence level of the band, or `nothing` for no band.
  - `residuals=true`: show the pulls. Fits to single events have none.
  - `panel`: list the fitted parameters beside or below the plot. On by default except
    for `:journal`, where they belong into the caption.
  - `xlims`: range of the curve, by default that of the data.

Save it with `save("fit.pdf", figure)`; the PDF has the stated width.
"""
function plot_fit end

"""
    plot_fit!(position, result; kwargs...) -> (; axis, residual_axis)

The same plot in a figure of your own, for example at `figure[1, 2]`. Takes the keywords
of [`plot_fit`](@ref) except `width`. Use `with_theme(plot_theme(:thesis))` for matching fonts.
"""
function plot_fit! end

"""
    plot_profile(result, name; level=0.95, kwargs...) -> Figure
    plot_profile(result, name1, name2; kwargs...)
    plot_profile(result; kwargs...)

Profile likelihood of one parameter with its interval, the confidence regions of two, or
a matrix of all. The dashed parabola and ellipse belong to the covariance matrix; if they
differ visibly from the profile, quote the interval of [`confint`](@ref) instead of `±`.
Regions are drawn at 68.3 % and at `level`. `style`, `width`, and `dark` are as in
[`plot_fit`](@ref); `labels=(tau="τ (ns)",)` replaces parameter names.
"""
function plot_profile end

"""
    plot_theme(style=:screen; dark=false) -> Theme

Makie theme with the fonts, sizes and colors of [`plot_fit`](@ref), for other plots in
the same document.
"""
function plot_theme end
