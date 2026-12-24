"""Matplotlib versions of the plots of the Julia package. Numbers, styles and colors come from the core."""

from __future__ import annotations

from functools import cache

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.figure import Figure
from matplotlib.legend_handler import HandlerTuple
from matplotlib.ticker import Formatter, MaxNLocator

from ._julia import call

# Five markers and four colors: twenty data sets differ.
_MARKERS = ("o", "s", "^", "D", "v")
_LINES = ("-", "--", "-.", ":")


@cache
def _settings():
    styles, colors = call("settings")
    return {name: dict(style) for name, style in styles.items()}, dict(colors)


class StyledFigure(Figure):
    """matplotlib looks up fonts, new ticks and PDF settings when it draws, so the style has to last until then."""

    def __init__(self, *args, rc=None, **kwargs):
        super().__init__(*args, **kwargs)
        self._style = rc or {}

    def draw(self, renderer):
        with mpl.rc_context(self._style):
            super().draw(renderer)

    def savefig(self, *args, **kwargs):
        with mpl.rc_context(self._style):
            super().savefig(*args, **kwargs)


class _Look:
    """Sizes, colors and matplotlib settings of one style."""

    def __init__(self, style, dark, width=None):
        styles, colors = _settings()
        if style not in styles:
            raise ValueError(f"style must be one of {', '.join(styles)}, got {style!r}")
        self.__dict__.update(styles[style])
        self.inches = (self.width if width is None else width) / 25.4
        self.ink, self.paper = ("#F2F4F5", "#111318") if dark else (colors["black"], "#FFFFFF")
        self.fit = colors["skyblue" if dark else "blue"]
        self.series = [self.fit, colors["orange" if dark else "vermillion"], colors["green"], colors["purple"]]
        self.alert = colors["vermillion"]

    def rc(self):
        text, line, ink = self.text, self.axis, self.ink
        return {
            "font.family": "serif" if self.latex else "sans-serif",
            # STIX comes with matplotlib. Its Computer Modern has no plus-minus sign outside of formulas.
            "font.serif": ["STIXGeneral"], "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
            "mathtext.fontset": "stix" if self.latex else "custom", "mathtext.cal": "sans",
            "mathtext.rm": "sans", "mathtext.it": "sans:italic", "mathtext.bf": "sans:bold",
            "text.usetex": False, "font.size": text, "axes.labelsize": text, "axes.titlesize": text, "legend.fontsize": text,
            "xtick.labelsize": 0.9 * text, "ytick.labelsize": 0.9 * text,
            "axes.linewidth": line, "xtick.major.width": line, "ytick.major.width": line,
            "xtick.major.size": 0.3 * text, "ytick.major.size": 0.3 * text,
            "xtick.direction": "in" if self.frame else "out", "ytick.direction": "in" if self.frame else "out",
            "axes.spines.top": self.frame, "axes.spines.right": self.frame,
            "axes.grid": self.grid, "grid.color": ink, "grid.alpha": 0.1, "grid.linewidth": line, "axes.axisbelow": True,
            "lines.linewidth": self.line, "lines.markersize": self.marker,
            "text.color": ink, "axes.labelcolor": ink, "axes.edgecolor": ink, "xtick.color": ink, "ytick.color": ink,
            "figure.facecolor": self.paper, "axes.facecolor": self.paper, "savefig.facecolor": self.paper,
            "legend.frameon": False, "legend.borderpad": 0, "legend.columnspacing": 1.2, "legend.handletextpad": 0.5,
            "pdf.fonttype": 42, "svg.fonttype": "none",
        }

    def figure(self, height):
        figure = plt.figure(FigureClass=StyledFigure, rc=self.rc(), figsize=(self.inches, height), layout="constrained")
        text = self.text / 72
        figure.get_layout_engine().set(h_pad=0.25 * text, w_pad=0.3 * text, hspace=0, wspace=0)
        return figure


def _name(base, sub):
    return f"{base}$_{{\\mathrm{{{sub}}}}}$".replace("_", r"\_").replace(r"$\_", "$_") if sub else base


def _line(line):
    if not line["base"]:
        return line["text"]
    value = line["text"] if line["power"] == 0 else f"({line['text']}) × $10^{{{line['power']}}}$"
    return f"{_name(line['base'], line['sub'])} = {value}{line['note']}"


def _width(figure, text):
    """Width of a text in inches, measured."""
    label = figure.text(0, 0, text)
    box = label.get_window_extent(figure.canvas.get_renderer())
    label.remove()
    return box.width / figure.dpi


def _exponent(limits):
    """Power of ten taken out of the ticks; 0 if the plain numbers are short."""
    largest = max(abs(v) for v in limits)
    n = int(np.floor(np.log10(largest) + 1e-9)) if largest > 0 else 0
    return 0 if -3 <= n <= 4 else n


class _Scaled(Formatter):
    def __init__(self, n):
        self.n = n

    def __call__(self, value, position=None):
        return self.format_ticks([value])[0]

    def format_ticks(self, values):
        values = np.asarray(values) / 10.0**self.n
        close = 1e-3 * np.diff(values).min() if len(values) > 1 else 1e-6 * np.abs(values).max(initial=0)
        digits = next((d for d in range(12) if np.all(np.abs(np.round(values, d) - values) <= close)), 12)
        return [f"{v + 0.0:.{digits}f}".replace("-", "\u2212") for v in np.round(values, digits)]


def _scale_ticks(axis, limits, label, unit="", count=6):
    """Ticks with a common power of ten in the axis label and the decimals needed to tell them apart."""
    n = _exponent(limits)
    axis.set_major_locator(MaxNLocator(count, steps=[1, 2, 2.5, 5, 10]))
    axis.set_major_formatter(_Scaled(n))
    power = f"$10^{{{n}}}$" if n else ""
    inner = " ".join(part for part in (power, unit) if part)
    axis.set_label_text(f"{label} ({inner})" if inner else label)


def _limits(values, log):
    values = np.concatenate([np.ravel(v) for v in values])
    values = values[np.isfinite(values) & ((values > 0) | (not log))]
    if not values.size:
        raise ValueError("a logarithmic axis needs positive data")
    lo, hi = (np.log10([values.min(), values.max()]) if log else (values.min(), values.max()))
    margin = 0.05 * (hi - lo if hi > lo else max(abs(hi), 1.0))
    return tuple(10.0 ** np.array([lo - margin, hi + margin])) if log else (lo - margin, hi + margin)


def plot_fit(result, *, style=None, width=None, dark=False, xlabel="x", ylabel=None, xunit="", yunit="",
             xscale="linear", yscale="linear", dataset=None, labels=None, level=0.95, residuals=True, panel=None,
             xlims=None, axes=None):
    for name, scale in (("xscale", xscale), ("yscale", yscale)):
        if scale not in ("linear", "log"):
            raise ValueError(f'{name} must be "linear" or "log"')
    look = _Look(style or ("screen" if axes is None else "journal"), dark, width)
    sets = [result._position(i) for i in
            (range(result._datasets) if dataset is None else np.atleast_1d(dataset).tolist())]
    data = [{key: np.array(v, dtype=float) if hasattr(v, "__len__") else v for key, v in d.items()} for d in
            result._call("plot_data", sets, 0.95 if level is None else float(level),
                         None if xlims is None else np.asarray(xlims, float), xscale == "log")]
    single = len(data) == 1
    names = labels or (["Data"] if single else [f"Data {i}" for i in sets])
    if len(names) != len(data):
        raise ValueError(f"{len(names)} labels for {len(data)} data sets")
    pulls = residuals and any(d["pulls"] is not None for d in data)
    bin_width = data[0]["bin"] if all(d["bin"] is not None for d in data) else None
    ylabel = ylabel or ("y" if bin_width is None else f"Events per {bin_width:.3g}" + (f" {xunit}" if xunit else ""))

    def spread(d, key):
        sigma = 0 if d["sigma_" + key] is None else d["sigma_" + key]
        return [d[key], d[key] - sigma, d[key] + sigma]
    x_limits = _limits([v for d in data for v in (*spread(d, "x"), d["curve_x"])], xscale == "log")
    y_values = np.concatenate([v for d in data for v in (*spread(d, "y"), d["curve"], d["lower"], d["upper"])
                               if v is not None])
    if yscale == "log":
        # A band or an error bar that reaches zero has no lower end on this axis, so the points decide.
        y = np.concatenate([d["y"] for d in data])
        y_values = y_values[y_values >= y[y > 0].min(initial=np.inf)]
    y_limits = _limits([y_values], yscale == "log")
    if yscale == "linear" and all(d["bin"] is not None for d in data):
        y_limits = (0.0, y_limits[1])

    with mpl.rc_context(look.rc()):
        own = axes is None
        if own:
            text = look.text / 72
            lines = [_line(line) for line in result._call("panel")] if (look.panel if panel is None else panel) else []
            figure = look.figure(look.inches)
            entries = ([names[0], "Fit"] + ([_band(level)] if level is not None else [])) if single else names
            legend = sum(_width(figure, entry) + 3.2 * text for entry in entries) / (look.inches - 6 * text)
            side = max((_width(figure, line) for line in lines), default=0.0)
            # The parameters stand beside the plot if enough width remains for the legend, and below it otherwise.
            beside = bool(lines) and look.inches - side - 6 * text >= 24 * text
            plot_width = look.inches - (side + text if beside else 0) - 5 * text
            below = 1.45 * text * ((len(lines) + 1) // 2) + 0.5 * text if lines and not beside else 0
            height = look.aspect * plot_width
            figure.set_size_inches(look.inches, height * (1.27 if pulls else 1) + 5 * text + below
                                   + 1.45 * text * (min(int(np.ceil(legend)), len(entries)) - 1))
            right, bottom = (side + text) / look.inches if beside else 0, below / figure.get_figheight()
            figure.get_layout_engine().set(rect=(0, bottom, 1 - right, 1 - bottom))
            grid = figure.add_gridspec(2 if pulls else 1, 1, height_ratios=[1, 0.27] if pulls else None)
            axis = figure.add_subplot(grid[0])
            pull_axis = figure.add_subplot(grid[1], sharex=axis) if pulls else None
            for i, line in enumerate(lines):
                column, row = (0, i) if beside else (i % 2, i // 2)
                left = 1 - right + 0.3 * text / look.inches if beside else 0.03 + 0.5 * column
                top = (1 if beside else bottom) - (2 if beside else 0.5) * text / figure.get_figheight()
                figure.text(left, top - (1.45 * row + 0.9) * text / figure.get_figheight(), line, va="baseline",
                            color=look.alert if line == "The fit failed" else look.ink)
        else:
            axis, pull_axis = (axes, None) if hasattr(axes, "plot") else axes
            figure = axis.figure
            pulls = pulls and pull_axis is not None

        handles = []
        for i, d in enumerate(data):
            color, ink = (look.fit, look.ink) if single else (look.series[i % 4],) * 2
            marker = _MARKERS[i % 5]
            crowded = len(d["x"]) * look.marker / 72 > 2.5 * look.inches
            points = dict(fmt=marker, color=ink, elinewidth=1.2 * look.axis, capsize=0, linestyle="none",
                          alpha=0.15 if crowded else 1, markersize=look.marker * (0.5 if crowded else 1),
                          markeredgewidth=0, zorder=2 if crowded else 4)
            # Below a logarithmic axis, where it is not seen.
            floor = 1e-3 * y_limits[0] if yscale == "log" else -np.inf
            band = None
            if level is not None and d["lower"] is not None and np.isfinite(d["lower"]).any():
                band = axis.fill_between(d["curve_x"], np.maximum(d["lower"], floor), np.maximum(d["upper"], floor),
                                         color=color, alpha=0.25, linewidth=0, zorder=2.5)
            curve, = axis.plot(d["curve_x"], np.maximum(d["curve"], floor), color=color,
                               linestyle="-" if single else _LINES[i % 4], zorder=3)
            y, sigma = np.maximum(d["y"], floor), d["sigma_y"]
            axis.errorbar(d["x"], y, yerr=None if sigma is None else [np.minimum(sigma, y - floor), sigma],
                          xerr=d["sigma_x"], **points)
            if pulls and d["pulls"] is not None:
                pull_axis.errorbar(d["x"], d["pulls"], **points)
            symbol = mpl.lines.Line2D([], [], color=ink, marker=marker, linestyle="none", markeredgewidth=0)
            if single:
                handles += [(symbol, names[0]), (curve, "Fit" if result.success else "Fit (failed)")]
                if band is not None:
                    handles.append((band, _band(level)))
            else:
                handles.append(((symbol, curve), names[i]))

        for a in (axis, pull_axis) if pulls else (axis,):
            a.set(xscale=xscale, xlim=x_limits)
        axis.set(yscale=yscale, ylim=y_limits)
        bottom = pull_axis if pulls else axis
        for a, log, limits, label, unit in ((bottom.xaxis, xscale == "log", x_limits, xlabel, xunit),
                                            (axis.yaxis, yscale == "log", y_limits, ylabel, yunit)):
            if log:
                a.set_label_text(f"{label} ({unit})" if unit else label)
            else:
                _scale_ticks(a, limits, label, unit)
        if pulls:
            largest = max(np.nanmax(np.abs(d["pulls"])) for d in data if d["pulls"] is not None)
            reach = max(3.0, 1.25 * largest)
            step = 2 if reach < 5.5 else 5 if reach < 12 else 10 * int(np.ceil(reach / 30))
            pull_axis.axhspan(-1, 1, color=look.fit, alpha=0.15, linewidth=0)
            pull_axis.axhline(0, color=look.fit, linewidth=1.2 * look.axis)
            pull_axis.set(ylim=(-reach, reach), yticks=[-step, 0, step], ylabel="Pull")
            axis.tick_params(labelbottom=False)
            if own:
                figure.align_ylabels()
        _legend(axis, handles)
        return figure, (axis if pull_axis is None else (axis, pull_axis))


def _band(level):
    return f"{100 * level:g} % confidence band"


def _legend(axis, handles):
    """Legend above the axis, in as many rows as its width needs."""
    figure = axis.figure
    while figure.figure is not figure:      # out of subfigures
        figure = figure.figure
    figure.draw_without_rendering()
    for columns in range(len(handles), 0, -1):
        legend = axis.legend([h for h, _ in handles], [label for _, label in handles], loc="lower left",
                             bbox_to_anchor=(0, 1), ncols=columns, handler_map={tuple: HandlerTuple(ndivide=1)},
                             borderaxespad=0.3)
        if legend.get_window_extent(figure.canvas.get_renderer()).x1 <= axis.bbox.x1:
            break


def plot_profile(result, *names, level=0.95, style="screen", width=None, dark=False, labels=None):
    look = _Look(style, dark, width)
    names = [result._name(name) for name in names]
    if len(names) > 2:
        raise TypeError("plot_profile takes one name, two names, or none for a matrix of all")
    titles = {name: (labels or {}).get(name) or _name(*call("symbol", name)) for name in result.names}
    free = names or [name for name, row in zip(result.names, result._rows) if not row[1].endswith("(held)")]
    with mpl.rc_context(look.rc()):
        text = look.text / 72
        if len(names) == 2:
            figure = look.figure(0.75 * look.inches + 4 * text)
            axis = figure.add_subplot()
            _legend(axis, _region(axis, result, *names, level, look, titles))
            return figure, axis
        if len(free) == 1:
            figure = look.figure(look.aspect * look.inches + 4 * text)
            axis = figure.add_subplot()
            _legend(axis, _curve(axis, result, free[0], level, look, titles))
            return figure, axis
        k = len(free)
        figure = look.figure(0.8 * look.inches)
        axes = figure.subplots(k, k, sharex="col", squeeze=False)
        count = 3 if look.inches / k > 9 * text else 1
        for i in range(k):
            for j in range(k):
                axis = axes[i, j]
                if j > i:
                    axis.set_visible(False)
                elif i == j:
                    _curve(axis, result, free[i], level, look, titles, count=count)
                    axis.tick_params(left=i == 0, labelleft=i == 0)
                else:
                    if j > 0:
                        axis.sharey(axes[i, 0])
                    _region(axis, result, free[j], free[i], level, look, titles, count=count, points=60)
                    axis.tick_params(labelleft=j == 0)
                axis.tick_params(labelbottom=i == k - 1)
                if j > 0:
                    axis.set_ylabel("")
                if i < k - 1:
                    axis.set_xlabel("")
        figure.align_labels()
        return figure, axes


def _curve(axis, result, name, level, look, titles, count=5):
    curve = result.profile(name, level=level)
    best, lo, hi = result[name], curve.values.min(), curve.values.max()
    top = 1.6 * curve.threshold
    margin = 0.03 * (hi - lo)
    # The band of an interval without an end goes on to the border.
    shown = [np.clip(end, lo, hi) if np.isfinite(end) else end for end in curve.interval]
    band = axis.axvspan(*np.clip(shown, lo - margin, hi + margin), color=look.fit, alpha=0.2, linewidth=0)
    axis.axhline(curve.threshold, color=look.ink, linewidth=look.axis, linestyle=":")
    handles = []
    if np.isfinite(result.errors[name]):
        parabola, = axis.plot(curve.values, ((curve.values - best) / result.errors[name]) ** 2, "--", color=look.ink,
                              linewidth=0.7 * look.line)
        handles = [(parabola, "Parabola")]
    line, = axis.plot(curve.values, curve.rise, color=look.fit)
    axis.set(xlim=(lo - margin, hi + margin), ylim=(0, top))
    _scale_ticks(axis.xaxis, (lo, hi), titles[name], count=count)
    _scale_ticks(axis.yaxis, (0, top), r"$\Delta(-2\,\ln\,L)$", count=count)
    return [(line, "Profile"), *handles, (band, f"{100 * level:g} % interval")]


def _region(axis, result, name1, name2, level, look, titles, count=5, points=144):
    outer = result.profile(name1, name2, level=level, points=points)
    inner = result.profile(name1, name2, level=0.683, points=points)
    held = [result.names.index(name1), result.names.index(name2)]
    C = result.covariance[np.ix_(held, held)]
    angle = np.linspace(0, 2 * np.pi, 200)
    fills = []
    for region, alpha in ((outer, 0.2), (inner, 0.45)):
        known = np.isfinite(region.x) & np.isfinite(region.y)
        fills.append(axis.fill(region.x[known], region.y[known], facecolor=mpl.colors.to_rgba(look.fit, alpha), edgecolor=look.fit,
                               linewidth=0.7 * look.line)[0])
    ellipse = None
    if np.isfinite(C).all():
        for region in (inner, outer):
            x, y = np.linalg.cholesky(C) @ np.array([np.cos(angle), np.sin(angle)]) * np.sqrt(region.threshold)
            ellipse, = axis.plot(outer.best[0] + x, outer.best[1] + y, "--", color=look.ink, linewidth=0.7 * look.line)
    best, = axis.plot(*outer.best, "+", color=look.ink, markeredgewidth=0.7 * look.line)
    axis.autoscale_view()
    _scale_ticks(axis.xaxis, axis.get_xlim(), titles[name1], count=count)
    _scale_ticks(axis.yaxis, axis.get_ylim(), titles[name2], count=count)
    handles = [(best, "Best fit"), (fills[1], "68.3 % region"), (fills[0], f"{100 * level:g} % region")]
    return handles + ([(ellipse, "Ellipses")] if ellipse is not None else [])
