import matplotlib
import numpy as np
import pytest
import scientificfitting as sf

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

X = np.arange(0, 6.5, 0.5)
WIDTHS = {"journal": 86, "thesis": 150, "screen": 254}


def normal(x, N, mu, sigma, bkg):
    return N * np.exp(-(((x - mu) / sigma) ** 2) / 2) / sigma / 2.5066 + bkg


@pytest.fixture(scope="module")
def results():
    rng = np.random.default_rng(3)
    y = 5 * np.exp(-X / 2) + 0.3 * rng.normal(size=13)
    events = np.concatenate([rng.normal(91, 2.5, 900), rng.uniform(70, 110, 800)])
    counts, edges = np.histogram(events, np.linspace(70, 110, 41))
    f = np.geomspace(1, 1e3, 15)
    current = 3e-7 * f**1.5
    return {
        "curve": sf.fit(lambda t, A, tau, b: A * np.exp(-t / tau) + b, {"A": 4.0, "tau": 1.0, "b": 0.0},
                        sf.XYData(X, y, sigma_y=0.3)),
        "histogram": sf.fit(normal, {"N": 800.0, "mu": 90.0, "sigma": 3.0, "bkg": 20.0}, sf.HistogramData(edges, counts)),
        "two": sf.fit([lambda x, a, b, c: a * x + b, lambda x, a, b, c: a * x + c], {"a": 1.0, "b": 0.0, "c": 5.0},
                      [sf.XYData(X, 2 * X + y, sigma_y=0.2), sf.XYData(X, 2 * X + 4, sigma_y=0.4)]),
        "log": sf.fit(lambda f, k, n: k * f**n, {"k": 1e-6, "n": 2.0},
                      sf.XYData(f, current * (1 + 0.1 * rng.normal(size=15)), sigma_y=0.1 * current)),
    }


def texts(figure):
    """All texts that are drawn, with their boxes in pixels."""
    renderer = figure.canvas.get_renderer()
    found = [t for t in figure.findobj(matplotlib.text.Text) if t.get_text().strip()]
    ticks = {id(l): a for a in figure.axes for axis in (a.xaxis, a.yaxis) for l in axis.get_ticklabels()}
    shown = {id(t.label1) for a in figure.axes if a.get_visible() for axis in (a.xaxis, a.yaxis)
             for t in axis._update_ticks() if t.label1.get_visible()}
    visible = [t for t in found if t.get_visible() and (id(t) not in ticks or id(t) in shown)
               and (t.axes is None or t.axes.get_visible())]
    return [(t, t.get_window_extent(renderer)) for t in visible]


def check_layout(figure, width):
    figure.canvas.draw()
    assert figure.get_figwidth() * 25.4 == pytest.approx(width)
    page, found = figure.bbox, texts(figure)
    assert len(found) > 6
    for text, box in found:
        assert text.get_fontsize() >= 7
        assert page.x0 - 1 <= box.x0 and box.x1 <= page.x1 + 1, text.get_text()
        assert page.y0 - 1 <= box.y0 and box.y1 <= page.y1 + 1, text.get_text()
    for i, (a, first) in enumerate(found):
        for b, second in found[:i]:
            width_common = min(first.x1, second.x1) - max(first.x0, second.x0)
            height_common = min(first.y1, second.y1) - max(first.y0, second.y0)
            assert width_common < 1.5 or height_common < 1.5, (a.get_text(), b.get_text())


@pytest.mark.parametrize("dark", [False, True])
@pytest.mark.parametrize("style", WIDTHS)
@pytest.mark.parametrize("kind", ["curve", "histogram", "two", "log"])
def test_plot_layout(results, kind, style, dark):
    options = {"xscale": "log", "yscale": "log", "ylabel": "Current", "yunit": "A"} if kind == "log" else {}
    figure, _ = results[kind].plot(style=style, dark=dark, panel=True, xlabel="Quantity", xunit="unit", **options)
    check_layout(figure, WIDTHS[style])
    plt.close(figure)


@pytest.mark.parametrize("style", WIDTHS)
@pytest.mark.parametrize("names", [(), ("tau",), ("A", "tau")])
def test_profile_layout(results, names, style):
    figure, _ = results["curve"].plot_profile(*names, style=style)
    check_layout(figure, WIDTHS[style])
    plt.close(figure)


def test_what_is_drawn(results):
    result = results["curve"]
    figure, (axis, pulls) = result.plot()
    curve = max(axis.lines, key=lambda l: len(l.get_xdata()))
    np.testing.assert_allclose(curve.get_ydata(), result(curve.get_xdata()))
    np.testing.assert_allclose(pulls.containers[0].lines[0].get_ydata(), result.residuals())
    label = f"{result['A']:.2f} ± {result.errors['A']:.2f}"
    assert any(label in t.get_text() for t in figure.texts)
    plt.close(figure)


def test_own_axes_and_options(results):
    figure, axis = plt.subplots()
    returned, drawn = results["curve"].plot(axes=axis, level=None, xlabel="t")
    assert returned is figure and drawn is axis
    assert axis.get_xlabel() == "t"
    plt.close(figure)
    figure, axis = results["two"].plot(dataset=1, residuals=False, width=100, xlims=(0, 10))
    assert figure.get_figwidth() * 25.4 == pytest.approx(100)
    assert axis.get_xlim()[1] > 10
    plt.close(figure)
    with pytest.raises(ValueError, match="journal"):
        results["curve"].plot(style="paper")
    with pytest.raises(TypeError):
        results["curve"].plot(colour="red")


def test_logarithmic_y_axis_shows_the_points():
    # The band and some error bars reach below zero.
    y = [98.0, 53.1, 29.2, 14.6, 9.1, 3.2, 3.4, 0.9, 1.2]
    result = sf.fit(lambda x, A, tau: A * np.exp(-x / tau), {"A": 90.0, "tau": 2.0}, sf.XYData(np.arange(9), y, sigma_y=1.0))
    figure, (axis, _) = result.plot(yscale="log")
    assert 0.3 < axis.get_ylim()[0] < 0.9
    plt.close(figure)


def test_histograms_of_different_bins_are_densities():
    values = np.random.default_rng(3).normal(5, 1, 1000)
    data = [sf.HistogramData(edges, np.histogram(values, edges)[0]) for edges in (np.linspace(0, 10, 21), np.linspace(0, 10, 11))]
    model = lambda x, N, mu, s: normal(x, N, mu, s, 0.0)  # noqa: E731
    figure, (axis, _) = sf.fit([model] * 2, {"N": 900.0, "mu": 5.0, "s": 1.2}, data).plot()
    for container, d in zip(axis.containers, data):
        np.testing.assert_allclose(container.lines[0].get_ydata(), d.counts / np.diff(d.edges))
    plt.close(figure)


def test_pdf_has_embedded_fonts(results, tmp_path):
    figure, _ = results["curve"].plot(style="journal")
    figure.savefig(tmp_path / "plot.pdf")
    plt.close(figure)
    content = (tmp_path / "plot.pdf").read_bytes()
    assert b"/Type3" not in content and b"/FontFile2" in content
