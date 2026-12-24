module ScientificFittingMakieExt

using Makie
using Printf: Printf
using ScientificFitting
using ScientificFitting: FitResult, OKABE_ITO, PlotData, SciMLBase, _free_index, _minus, _panel, _plain, _plot_data, _plot_style, _symbol_parts
import ScientificFitting: plot_fit, plot_fit!, plot_profile, plot_theme

# Makie counts in units of 0.75 pt.
const PT = 1 / 0.75
const MM = 72 / 25.4 * PT

_colors(dark) = dark ?
    (background="#111318", ink="#F2F4F5", fit=OKABE_ITO.skyblue, series=(OKABE_ITO.skyblue, OKABE_ITO.orange, OKABE_ITO.green, OKABE_ITO.purple)) :
    (background="#FFFFFF", ink=OKABE_ITO.black, fit=OKABE_ITO.blue, series=(OKABE_ITO.blue, OKABE_ITO.vermillion, OKABE_ITO.green, OKABE_ITO.purple))
# Five markers and four colors: twenty data sets differ.
const MARKERS = (:circle, :rect, :utriangle, :diamond, :dtriangle)
const LINESTYLES = (:solid, :dash, :dashdot, :dot)

function plot_theme(style::Symbol=:screen; dark::Bool=false)
    s, c = _plot_style(style), _colors(dark)
    size, line = s.text * PT, s.axis * PT
    fonts = s.latex ? theme_latexfonts() :
        Theme(fonts=(; regular="TeX Gyre Heros Makie", bold="TeX Gyre Heros Makie Bold"))
    ink = [Symbol(part, :color) => c.ink for part in (:leftspine, :rightspine, :topspine, :bottomspine,
        :xtick, :ytick, :xticklabel, :yticklabel, :xlabel, :ylabel, :title)]
    inside = s.frame ? 1 : 0
    return merge(fonts, Theme(; fontsize=size, textcolor=c.ink, backgroundcolor=c.background, figure_padding=0.6size,
        rowgap=0.4size, colgap=size, palette=(; color=collect(c.series)),
        Axis=(; backgroundcolor=c.background, xlabelsize=size, ylabelsize=size, xticklabelsize=0.9size, yticklabelsize=0.9size,
            titlesize=size, titlefont=:regular, topspinevisible=s.frame, rightspinevisible=s.frame, spinewidth=line, xtickwidth=line, ytickwidth=line,
            xticksize=0.3size, yticksize=0.3size, xtickalign=inside, ytickalign=inside, xgridvisible=s.grid, ygridvisible=s.grid,
            xgridcolor=(c.ink, 0.1), ygridcolor=(c.ink, 0.1), xgridwidth=line, ygridwidth=line, ink...),
        Legend=(; orientation=:horizontal, framevisible=false, backgroundcolor=:transparent, labelsize=size, labelcolor=c.ink,
            patchsize=(1.8size, size), padding=0, colgap=size, patchlabelgap=0.4size, halign=:left, tellwidth=false, tellheight=true),
        Lines=(; linewidth=s.line * PT), Scatter=(; markersize=s.marker * PT)))
end

# ---- numbers and labels

_power(n) = rich("10", superscript(_minus(string(n))))
_name(name) = ((base, sub) = _symbol_parts(name); isempty(sub) ? rich(base) : rich(base, subscript(sub)))

"""Power of ten taken out of the ticks between `lo` and `hi`; 0 if the plain numbers are short."""
function _exponent(lo, hi)
    largest = max(abs(lo), abs(hi))
    n = largest > 0 ? floor(Int, log10(largest) + 1e-9) : 0
    return -3 <= n <= 4 ? 0 : n
end

function _axis_label(label, unit, n)
    n == 0 && return isempty(unit) ? rich(label) : rich(label, " ($unit)")
    return rich(label, " (", _power(n), isempty(unit) ? "" : " $unit", ")")
end

"""Tick labels in units of `10^n` with the decimals needed to tell them apart."""
function _tick_labels(values, n)
    scaled = values ./ exp10(n)
    close = length(scaled) > 1 ? 1e-3 * minimum(abs, diff(scaled)) : 1e-6 * maximum(abs, scaled; init=1.0)
    decimals = findfirst(d -> all(v -> abs(round(v; digits=d) - v) <= close, scaled), 0:12)
    format = Printf.Format("%.$(something(decimals, 1) - 1)f")
    return [_minus(Printf.format(format, v + 0.0)) for v in scaled]
end
_linear_ticks(count) = WilkinsonTicks(count; k_min=count > 3 ? 3 : 2, k_max=count + 1)

_width(text, size) = widths(Makie.text_bb(text, Makie.to_font(Makie.current_default_theme().fonts.regular[]), size))[1]

"""As many ticks as fit side by side with a gap of one text height."""
function _horizontal_ticks((lo, hi), n, width, size)
    for count in 8:-1:3
        labels = _tick_labels(Makie.get_tickvalues(_linear_ticks(count), identity, lo, hi), n)
        length(labels) * (maximum(l -> _width(l, 0.9size), labels) + size) <= width && return _linear_ticks(count)
    end
    return _linear_ticks(2)
end

"""Powers of ten, or 1, 2, 5 between them if the axis covers less than two decades."""
function _log_ticks((lo, hi))
    a, b = floor(Int, log10(lo)), ceil(Int, log10(hi))
    if log10(hi / lo) < 2
        values = [m * exp10(k) for k in a:b for m in (1, 2, 5) if lo <= m * exp10(k) <= hi]
        length(values) >= 2 && return values, _minus.(_plain.(values))
    end
    powers = a:max(1, ceil(Int, (b - a) / 6)):b
    return exp10.(powers), [_power(k) for k in powers]
end
_scale_ticks(axis, scale, limits, ticks, n) = scale === identity ?
    NamedTuple{(Symbol(axis, :ticks), Symbol(axis, :tickformat))}((ticks, values -> _tick_labels(values, n))) :
    NamedTuple{(Symbol(axis, :ticks), Symbol(axis, :minorticks), Symbol(axis, :minorticksvisible))}((_log_ticks(limits), IntervalsBetween(9), true))

# ---- limits in the space of the axis

function _limits(values, scale)
    usable = filter(v -> isfinite(v) && (scale === identity || v > 0), values)
    isempty(usable) && throw(DomainError(0, "a logarithmic axis needs positive data"))
    lo, hi = extrema(scale.(usable))
    margin = 0.05 * (hi > lo ? hi - lo : max(abs(hi), 1.0))
    return scale === identity ? (lo - margin, hi + margin) : (exp10(lo - margin), exp10(hi + margin))
end

function _check_scale(name, scale)
    scale in (identity, log10) || throw(ArgumentError("$name must be identity or log10"))
    return scale
end

# ---- plot_fit

struct Canvas
    style::NamedTuple
    colors::NamedTuple
    width::Float64                # of the figure
    height::Union{Nothing, Float64}    # of the main axis; `nothing` lets it fill the space
end

function plot_fit(result::FitResult; style::Symbol=:screen, width=nothing, dark::Bool=false, kwargs...)
    s = _plot_style(style)
    pixels = something(width, s.width) * MM
    return with_theme(plot_theme(style; dark)) do
        figure = Figure(size=(pixels, pixels))
        _draw_fit(figure[1, 1], result, Canvas(s, _colors(dark), pixels, 0.0); kwargs...)
        resize_to_layout!(figure)
        figure
    end
end

function plot_fit!(position, result::FitResult; style::Symbol=:screen, dark::Bool=false, kwargs...)
    figure = Makie.get_top_parent(position)
    canvas = Canvas(_plot_style(style), _colors(dark), size(figure.scene)[1], nothing)
    return with_theme(() -> _draw_fit(position, result, canvas; kwargs...), plot_theme(style; dark))
end

function _draw_fit(position, result, canvas; dataset=eachindex(result.problem.data), labels=nothing,
        xlabel="x", ylabel=nothing, xunit="", yunit="", xscale=identity, yscale=identity,
        level=0.95, residuals::Bool=true, panel::Bool=canvas.style.panel, xlims=nothing)
    _check_scale("xscale", xscale), _check_scale("yscale", yscale)
    (; style, colors) = canvas
    sets = collect(Int, dataset)
    names = something(labels, length(sets) == 1 ? ["Data"] : ["Data $i" for i in sets])
    length(names) == length(sets) ||
        throw(DimensionMismatch("$(length(names)) labels for $(length(sets)) data sets"))
    data = _plot_data(result, sets; level=something(level, 0.95), xlims, logx=xscale === log10)
    pulls = residuals && any(d -> d.pulls !== nothing, data)
    text, bin = style.text * PT, all(d -> d.bin !== nothing, data) ? data[1].bin : nothing
    label = something(ylabel, bin === nothing ? "y" : "Events per $(_plain(round(bin; sigdigits=3)))" * (isempty(xunit) ? "" : " $xunit"))

    x_limits = _limits(reduce(vcat, [[d.curve_x; d.x .- something(d.sigma_x, 0); d.x .+ something(d.sigma_x, 0)] for d in data]), xscale)
    # A band or an error bar that reaches zero has no lower end on a logarithmic axis, so the points decide.
    above = yscale === identity ? -Inf : minimum(minimum(filter(>(0), d.y); init=Inf) for d in data)
    y_limits = _limits(filter(>=(above), reduce(vcat, [[d.curve; something(d.lower, d.curve); something(d.upper, d.curve); d.y .- something(d.sigma_y, 0); d.y .+ something(d.sigma_y, 0); d.y] for d in data])), yscale)
    all(d -> d.bin !== nothing, data) && yscale === identity && (y_limits = (0.0, y_limits[2]))
    nx, ny = xscale === identity ? _exponent(x_limits...) : 0, yscale === identity ? _exponent(y_limits...) : 0

    grid = GridLayout(position)
    rows = panel ? _panel_row.(_panel(result)) : []
    # The parameters stand beside the plot if enough width remains for the legend, and below it otherwise.
    beside = !isempty(rows) && canvas.width - _text_width(rows, text) - 8text >= 24text
    axis_width = canvas.width - (beside ? _text_width(rows, text) + 2text : 0.0) - 6text
    height = canvas.height === nothing ? nothing : style.aspect * axis_width
    xticks = _scale_ticks(:x, xscale, x_limits, _horizontal_ticks(x_limits, nx, axis_width, text), nx)
    yticks = _scale_ticks(:y, yscale, y_limits, _linear_ticks(5), ny)
    x_text = _axis_label(xlabel, xunit, nx)
    axis = Axis(grid[2, 1]; xscale, yscale, height, xlabel=x_text, ylabel=_axis_label(label, yunit, ny), xticks..., yticks...)
    limits!(axis, x_limits..., y_limits...)

    entries, entry_labels = Any[], Any[]
    # Below a logarithmic axis, where it is not seen.
    lowest = yscale === identity ? -Inf : 1e-3y_limits[1]
    ok = SciMLBase.successful_retcode(result)
    for (i, d) in enumerate(data)
        k, c = mod1(i, length(MARKERS)), mod1(i, length(LINESTYLES))
        color = length(data) == 1 ? colors.fit : colors.series[c]
        ink = length(data) == 1 ? colors.ink : color
        band = nothing
        if level !== nothing && d.lower !== nothing && any(isfinite, d.lower)
            band = band!(axis, d.curve_x, max.(d.lower, lowest), max.(d.upper, lowest); color=(color, 0.25))
        end
        crowded = length(d.x) * style.marker * PT > 2.5axis_width
        draw_points() = _points!(axis, d.x, max.(d.y, lowest), d.sigma_x, d.sigma_y, lowest, ink, k, style, crowded)
        crowded && draw_points()
        curve = lines!(axis, d.curve_x, max.(d.curve, lowest); color, linestyle=length(data) == 1 ? :solid : LINESTYLES[c])
        crowded || draw_points()
        if length(data) == 1
            append!(entries, [MarkerElement(; color=ink, marker=MARKERS[k], markersize=style.marker * PT), curve]), append!(entry_labels, Any[names[i], ok ? "Fit" : "Fit (failed)"])
            band === nothing || (push!(entries, band), push!(entry_labels, "$(_plain(100level)) % confidence band"))
        else
            push!(entries, [MarkerElement(; color=ink, marker=MARKERS[k], markersize=style.marker * PT), curve]), push!(entry_labels, names[i])
        end
    end

    pull_axis = nothing
    if pulls
        largest = maximum(d -> d.pulls === nothing ? 0.0 : maximum(abs, filter(isfinite, d.pulls); init=0.0), data)
        range = max(3.0, 1.25largest)
        step = range < 5.5 ? 2 : range < 12 ? 5 : 10 * ceil(Int, range / 30)
        pull_axis = Axis(grid[3, 1]; xscale, height=height === nothing ? nothing : 0.27height, xlabel=x_text, ylabel="Pull",
            yticks=([-step, 0, step], _minus.(string.([-step, 0, step]))), xticks...)
        hspan!(pull_axis, -1, 1; color=(colors.fit, 0.15))
        hlines!(pull_axis, 0; color=colors.fit, linewidth=1.2style.axis * PT)
        for (i, d) in enumerate(data)
            d.pulls === nothing && continue
            _points!(pull_axis, d.x, d.pulls, nothing, nothing, -Inf,
                length(data) == 1 ? colors.ink : colors.series[mod1(i, length(LINESTYLES))], mod1(i, length(MARKERS)), style,
                length(d.x) * style.marker * PT > 2.5axis_width)
        end
        limits!(pull_axis, x_limits..., -range, range)
        linkxaxes!(axis, pull_axis)
        hidexdecorations!(axis; grid=false, ticks=false)
        height === nothing && rowsize!(grid, 3, Auto(0.27))
    end
    legend = Legend(grid[1, 1:(beside ? 2 : 1)], entries, entry_labels; nbanks=_banks(entry_labels, text, canvas.width - 6text))
    isempty(rows) || _draw_panel(beside ? grid[2:(pulls ? 3 : 2), 2] : grid[pulls ? 4 : 3, 1], rows, beside, text)
    # In a figure of your own the width is known only once the layout is.
    # Setting the ticks starts the layout again, so only a new width counts.
    known = Ref(0.0)
    canvas.height === nothing && on(axis.layoutobservables.computedbbox; update=true) do box
        width = widths(box)[1]
        abs(width - known[]) < text && return
        known[] = width
        legend.nbanks = _banks(entry_labels, text, width)
        xscale === identity || return
        for a in (axis, pull_axis)
            a === nothing || (a.xticks = _horizontal_ticks(x_limits, nx, width, text))
        end
    end
    return (; axis, residual_axis=pull_axis)
end

function _points!(axis, x, y, sigma_x, sigma_y, lowest, ink, k, style, crowded)
    color = crowded ? (ink, 0.15) : ink
    line = 1.2style.axis * PT
    sigma_y === nothing || errorbars!(axis, x, y, min.(sigma_y, y .- lowest), sigma_y; color, linewidth=line, whiskerwidth=0)
    sigma_x === nothing || errorbars!(axis, x, y, sigma_x; direction=:x, color, linewidth=line, whiskerwidth=0)
    return scatter!(axis, x, y; color, marker=MARKERS[k], markersize=(crowded ? 0.5 : 1.0) * style.marker * PT)
end

"""Rows a horizontal legend needs to fit into `width`."""
function _banks(labels, text, width)
    needed = sum(l -> _width(l, text) + 3.2text, labels) - text
    return clamp(ceil(Int, needed / width), 1, length(labels))
end

function _panel_row((; base, sub, text, power, note))
    value = power == 0 ? rich(text) : rich("(", text, ") × ", _power(power))
    isempty(base) || return rich(rich(base, subscript(sub)), " = ", value, note)
    return text == "The fit failed" ? rich(text; color=OKABE_ITO.vermillion) : value
end

# Sub- and superscripts are measured at full size, so this is an upper limit.
_text_width(rows, text) = maximum(row -> _width(string(row), text), rows)

function _draw_panel(position, rows, beside, text)
    grid = GridLayout(position; halign=:left, valign=:top, tellheight=!beside, tellwidth=beside)
    columns = beside ? 1 : 2
    for (i, row) in enumerate(rows)
        Label(grid[fld1(i, columns), mod1(i, columns)], row; halign=:left, justification=:left)
    end
    rowgap!(grid, 0.25text)
    return grid
end

# ---- plot_profile

function _profile_labels(result, labels)
    return Dict(name => labels !== nothing && haskey(labels, name) ? rich(String(labels[name])) : _name(name)
        for name in result.problem.parameters.names)
end

function _profile_figure(draw, style, width, dark)
    s = _plot_style(style)
    pixels = something(width, s.width) * MM
    return with_theme(plot_theme(style; dark)) do
        figure = Figure(size=(pixels, pixels))
        draw(figure, Canvas(s, _colors(dark), pixels, 0.0))
        resize_to_layout!(figure)
        figure
    end
end

function plot_profile(result::FitResult, name; level::Real=0.95, style::Symbol=:screen, width=nothing, dark::Bool=false, labels=nothing)
    return _profile_figure(style, width, dark) do figure, canvas
        handles = _draw_curve(figure[2, 1], result, name, level, canvas, _profile_labels(result, labels), canvas.width, canvas.style.aspect * canvas.width)
        _profile_legend(figure, handles, canvas)
    end
end

function plot_profile(result::FitResult, name1, name2; level::Real=0.95, style::Symbol=:screen, width=nothing, dark::Bool=false, labels=nothing)
    return _profile_figure(style, width, dark) do figure, canvas
        handles = _draw_region(figure[2, 1], result, name1, name2, level, canvas, _profile_labels(result, labels), canvas.width, 0.75canvas.width)
        _profile_legend(figure, handles, canvas)
    end
end

function _profile_legend(figure, handles, canvas)
    text, entries = canvas.style.text * PT, last.(handles)
    Legend(figure[1, 1], first.(handles), entries; nbanks=_banks(entries, text, canvas.width - 6text))
end

function plot_profile(result::FitResult; level::Real=0.95, style::Symbol=:screen, width=nothing, dark::Bool=false, labels=nothing)
    parameters = result.problem.parameters
    names = parameters.names[parameters.free]
    keys = parameters.shape isa ScientificFitting.AsVector ? parameters.free : names
    length(names) == 1 && return plot_profile(result, only(keys); level, style, width, dark, labels)
    return _profile_figure(style, width, dark) do figure, canvas
        k = length(names)
        text = canvas.style.text * PT
        width = (canvas.width - 6text) / k
        titles = _profile_labels(result, labels)
        axes = Matrix{Any}(nothing, k, k)
        for i in 1:k, j in 1:i
            i == j ? _draw_curve(figure[i, j], result, keys[i], level, canvas, titles, width, 0.8width; count=3) :
                _draw_region(figure[i, j], result, keys[j], keys[i], level, canvas, titles, width, 0.8width; count=3, points=60)
            axis = content(figure[i, j])
            axes[i, j] = axis
            i < k && hidexdecorations!(axis; ticks=false, grid=false)
            j > 1 && hideydecorations!(axis; ticks=false, grid=false)
        end
        for j in 1:k
            linkxaxes!([axes[i, j] for i in j:k]...)
            j > 1 && linkyaxes!([axes[j, i] for i in 1:(j - 1)]...)
        end
        colgap!(figure.layout, 0.6text)
        rowgap!(figure.layout, 0.6text)
    end
end

function _axis(position, x_limits, y_limits, xname, yname, width, height, count, text)
    nx, ny = _exponent(x_limits...), _exponent(y_limits...)
    xticks = _horizontal_ticks(x_limits, nx, width - text, text)
    if count < 5
        # In a matrix a label that sticks out would run into that of the next axis.
        lo, hi = x_limits
        values = Makie.get_tickvalues(xticks, identity, lo, hi)
        margin = (maximum(l -> _width(l, 0.9text), _tick_labels(values, nx)) / 2 - 0.2text) / width * (hi - lo)
        xticks = filter(v -> lo + margin <= v <= hi - margin, values)
    end
    return Axis(position; height, xlabel=_with_power(xname, nx), ylabel=_with_power(yname, ny),
        xticks, yticks=_linear_ticks(count),
        xtickformat=values -> _tick_labels(values, nx), ytickformat=values -> _tick_labels(values, ny))
end
_with_power(name, n) = n == 0 ? name : rich(name, " (", _power(n), ")")

"""Draws the profile; returns the lines with their names in the legend."""
function _draw_curve(position, result, name, level, canvas, labels, width, height; count=5)
    (; style, colors) = canvas
    curve = profile(result, name; level)
    top = 1.6curve.threshold
    axis = _axis(position, extrema(curve.values), (0.0, top), labels[curve.name], rich("Δ(−2 ln ", rich("L"; font=:italic), ")"), width, height, count, style.text * PT)
    lo, hi = clamp.(curve.interval, extrema(curve.values)...)
    interval = vspan!(axis, lo, hi; color=(colors.fit, 0.2))
    hlines!(axis, curve.threshold; color=colors.ink, linewidth=style.axis * PT, linestyle=:dot)
    sigma = sqrt(result.covariance[_position(result, name), _position(result, name)])
    parabola = lines!(axis, curve.values, ((curve.values .- curve.best) ./ sigma) .^ 2; color=colors.ink, linestyle=:dash, linewidth=0.7style.line * PT)
    line = lines!(axis, curve.values, curve.rise; color=colors.fit)
    limits!(axis, extrema(curve.values)..., 0, top)
    handles = [line => "Profile", parabola => "Parabola", interval => "$(_plain(100level)) % interval"]
    return isfinite(sigma) ? handles : handles[[1, 3]]
end
_position(result, name) = result.problem.parameters.free[_free_index(result, name)]

function _draw_region(position, result, name1, name2, level, canvas, labels, width, height; count=5, points=144)
    (; style, colors) = canvas
    outer, inner = profile(result, name1, name2; level, points), profile(result, name1, name2; level=0.683, points)
    held = [_position(result, name1), _position(result, name2)]
    C = result.covariance[held, held]
    angles = range(0, 2π; length=200)
    ellipses = map((inner, outer)) do region
        all(isfinite, C) || return (Float64[], Float64[])
        points = ScientificFitting.cholesky(C).L * [cos.(angles)'; sin.(angles)'] .* sqrt(region.threshold)
        region.best[1] .+ points[1, :], region.best[2] .+ points[2, :]
    end
    x_limits = _limits([outer.x; ellipses[2][1]], identity)
    y_limits = _limits([outer.y; ellipses[2][2]], identity)
    axis = _axis(position, x_limits, y_limits, labels[outer.names[1]], labels[outer.names[2]], width, height, count, style.text * PT)
    fills = map(((outer, 0.2), (inner, 0.45))) do (region, alpha)
        border = [Point2f(x, y) for (x, y) in zip(region.x, region.y) if isfinite(x) && isfinite(y)]
        poly!(axis, border; color=(colors.fit, alpha), strokecolor=colors.fit, strokewidth=0.7style.line * PT)
    end
    dashed = [lines!(axis, x, y; color=colors.ink, linestyle=:dash, linewidth=0.7style.line * PT) for (x, y) in ellipses]
    best = scatter!(axis, [outer.best[1]], [outer.best[2]]; color=colors.ink, marker=:cross)
    limits!(axis, x_limits..., y_limits...)
    handles = [best => "Best fit", fills[2] => "68.3 % region", fills[1] => "$(_plain(100level)) % region", dashed[1] => "Ellipses"]
    return all(isfinite, C) ? handles : handles[1:3]
end

end
