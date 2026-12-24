"""References: scipy, closed formulas and numpy, never stored output."""

import copy
import pickle
import threading
import warnings

import numpy as np
import pytest
import scientificfitting as sf
from scipy import optimize, sparse, stats

X = np.arange(0, 6.5, 0.5)
P0 = {"A": 4.0, "tau": 1.0, "b": 0.0}


def decay(t, A, tau, b):
    return A * np.exp(-t / tau) + b


def line(x, a, b):
    return a * x + b


@pytest.fixture(scope="module")
def y():
    return decay(X, 5, 2, 0.5) + 0.3 * np.random.default_rng(1).normal(size=13)


@pytest.fixture(scope="module")
def result(y):
    return sf.fit(decay, P0, sf.XYData(X, y, sigma_y=0.3))


@pytest.mark.parametrize("kind", ["sigma", "none", "relative weights", "covariance", "sparse"])
def test_least_squares_agrees_with_scipy(y, kind):
    sigma = 0.1 + 0.05 * X
    C = np.diag(sigma**2) + 0.01
    options, reference = {
        "sigma": (dict(sigma_y=sigma), dict(sigma=sigma, absolute_sigma=True)),
        "none": ({}, {}),
        "relative weights": (dict(sigma_y=sigma, absolute_sigma=False), dict(sigma=sigma)),
        "covariance": (dict(cov_y=C), dict(sigma=C, absolute_sigma=True)),
        "sparse": (dict(cov_y=sparse.diags(sigma**2)), dict(sigma=sigma, absolute_sigma=True)),
    }[kind]
    result = sf.fit(decay, P0, sf.XYData(X, y, **options))
    values, covariance = optimize.curve_fit(decay, X, y, list(P0.values()), **reference)
    assert result.success
    np.testing.assert_allclose(list(result.params.values()), values, rtol=1e-5)
    np.testing.assert_allclose(result.covariance, covariance, rtol=1e-3)


def test_statistics(result, y):
    chi2 = np.sum(((y - decay(X, **result.params)) / 0.3) ** 2)
    loglikelihood = stats.norm.logpdf(y, decay(X, **result.params), 0.3).sum()
    assert result.chi2 == pytest.approx(chi2)
    assert (result.ndf, result.nobs, result.scale) == (10, 13, 1)
    assert result.pvalue == pytest.approx(stats.chi2.sf(chi2, 10))
    assert result.loglikelihood == pytest.approx(loglikelihood)
    assert result.aic == pytest.approx(6 - 2 * loglikelihood)
    assert result.bic == pytest.approx(3 * np.log(13) - 2 * loglikelihood)
    np.testing.assert_allclose(result.fitted(), result(X))
    np.testing.assert_allclose(result.residuals(), (y - result(X)) / 0.3)
    np.testing.assert_allclose(result.residuals(weighted=False), y - result(X))
    assert result["tau"] == result.params["tau"]
    assert result.errors["tau"] == pytest.approx(result.covariance[1, 1] ** 0.5)
    assert result.correlation[0, 1] == pytest.approx(result.covariance[0, 1] / result.errors["A"] / result.errors["tau"])


def test_intervals_of_a_line_are_exact(y):
    """For a linear model the profile, the parabola and the ellipse coincide."""
    result = sf.fit(line, {"a": 1.0, "b": 1.0}, sf.XYData(X, y, sigma_y=0.3))
    half = stats.norm.ppf(0.975) * result.errors["a"]
    expected = result["a"] - half, result["a"] + half
    for method in ("profile", "hessian"):
        assert result.confint("a", method=method) == pytest.approx(expected, rel=1e-5)
        assert result.confint(method=method)["a"] == pytest.approx(expected, rel=1e-5)
    curve = result.profile("a")
    assert curve.interval == pytest.approx(expected, rel=1e-5)
    assert curve.threshold == pytest.approx(stats.chi2.ppf(0.95, 1))
    np.testing.assert_allclose(curve.rise, ((curve.values - result["a"]) / result.errors["a"]) ** 2, rtol=1e-4, atol=1e-8)
    region = result.profile("a", "b")
    offset = np.array([region.x - result["a"], region.y - result["b"]])
    np.testing.assert_allclose(np.sum(offset * np.linalg.solve(result.covariance, offset), axis=0),
                               stats.chi2.ppf(0.95, 2), rtol=1e-4)


def test_predict(y):
    result = sf.fit(line, {"a": 1.0, "b": 1.0}, sf.XYData(X, y, sigma_y=0.3))
    x = np.array([0.0, 2.2, 9.0])
    sigma = np.sqrt(np.einsum("ij,jk,ik->i", np.c_[x, np.ones(3)], result.covariance, np.c_[x, np.ones(3)]))
    z = stats.norm.ppf(0.95)
    band = result.predict(x, interval="confidence", level=0.9)
    np.testing.assert_allclose(band.upper - band.prediction, z * sigma, rtol=1e-5)
    new = result.predict(x, interval="prediction", level=0.9, sigma_y=0.5)
    np.testing.assert_allclose(new.prediction - new.lower, z * np.hypot(sigma, 0.5), rtol=1e-5)
    assert isinstance(result(2.2), float)
    assert result(2.2) == pytest.approx(band.prediction[1])


def test_bootstrap(y):
    result = sf.fit(line, {"a": 1.0, "b": 1.0}, sf.XYData(X, y, sigma_y=0.3))
    simulated = result.bootstrap(2000, seed=1)
    assert simulated.failed == 0
    # The standard deviation of 2000 samples has a relative error of 1.6 %.
    assert simulated.samples["a"].std() == pytest.approx(result.errors["a"], rel=0.08)
    np.testing.assert_allclose(simulated.confint("a"), result.confint("a"), atol=0.2 * result.errors["a"])
    np.testing.assert_array_equal(simulated.samples["a"], result.bootstrap(2000, seed=1).samples["a"])


def test_counts_and_histogram():
    """A constant rate has the mean as estimate and mean / n as variance."""
    counts = np.array([4, 7, 5, 9, 6])
    result = sf.fit(lambda x, mu: np.full_like(x, mu), {"mu": 3.0}, sf.CountData(np.arange(5), counts))
    assert result["mu"] == pytest.approx(counts.mean(), rel=1e-5)
    assert result.errors["mu"] == pytest.approx((counts.mean() / 5) ** 0.5, rel=1e-3)
    result = sf.fit(lambda x, rate: np.full_like(x, rate), {"rate": 3.0}, sf.HistogramData([0, 1, 3, 7], [2, 5, 14]))
    assert result["rate"] == pytest.approx(21 / 7, rel=1e-5)


def test_events():
    events = np.random.default_rng(2).normal(5, 1, 400)

    def normal(x, mu, sigma, N=1):
        return N * stats.norm.pdf(x, mu, sigma)
    result = sf.fit(normal, {"mu": 4.0, "sigma": 2.0}, sf.EventData(events))
    assert result["mu"] == pytest.approx(events.mean(), rel=1e-5)
    assert result["sigma"] == pytest.approx(events.std(), rel=1e-5)
    assert result.errors["mu"] == pytest.approx(events.std() / 20, rel=1e-3)
    extended = sf.fit(normal, {"mu": 4.0, "sigma": 2.0, "N": 300.0}, sf.EventData(events, domain=(-5, 15)))
    assert extended["N"] == pytest.approx(400, rel=1e-5)
    assert extended.errors["N"] == pytest.approx(20, rel=1e-3)


def test_custom_cost(y):
    result = sf.fit(sf.CustomCost(lambda a, b: np.sum(((y - line(X, a, b)) / 0.3) ** 2), nobs=13), {"a": 1.0, "b": 1.0})
    reference = sf.fit(line, {"a": 1.0, "b": 1.0}, sf.XYData(X, y, sigma_y=0.3))
    assert result.params == pytest.approx(reference.params, rel=1e-4)
    np.testing.assert_allclose(result.covariance, reference.covariance, rtol=1e-3)
    assert result.confint("a") == pytest.approx(reference.confint("a"), rel=1e-4)


def test_errors_in_x(y):
    """For a line, the effective variance is sigma_y^2 + a^2 sigma_x^2."""
    result = sf.fit(line, {"a": -1.0, "b": 1.0}, sf.XYData(X, y, sigma_y=0.3, sigma_x=0.2))
    reference = optimize.minimize(lambda p: np.sum((y - p[0] * X - p[1]) ** 2 / (0.3**2 + (p[0] * 0.2) ** 2)),
                                  [-1, 1], method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-12))
    np.testing.assert_allclose(list(result.params.values()), reference.x, rtol=1e-5)


def test_shared_parameters(y):
    """Two data sets with all parameters shared are one data set."""
    parts = [sf.XYData(X[:6], y[:6], sigma_y=0.3), sf.XYData(X[6:], y[6:], sigma_y=0.3)]
    both = sf.fit([line, line], {"a": 1.0, "b": 1.0}, parts)
    one = sf.fit(line, {"a": 1.0, "b": 1.0}, sf.XYData(X, y, sigma_y=0.3))
    assert both.params == pytest.approx(one.params, rel=1e-6)
    assert both.chi2 == pytest.approx(one.chi2)
    np.testing.assert_allclose(both.predict(X, dataset=1), one(X), rtol=1e-6)
    np.testing.assert_allclose(both.residuals(), one.residuals(), atol=1e-6)


def test_bounds_fixed_and_priors(y):
    data = sf.XYData(X, y, sigma_y=0.3)
    held = sf.fit(line, {"a": 1.0, "b": 0.0}, data, fixed="b")
    assert held["b"] == 0
    assert held["a"] == pytest.approx(X @ y / (X @ X), rel=1e-6)
    assert held.errors["a"] == pytest.approx(0.3 / (X @ X) ** 0.5, rel=1e-5)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        limited = sf.fit(line, {"a": 1.0, "b": 0.0}, data, bounds={"a": (0, None)})
    assert limited["a"] == 0
    assert limited["b"] == pytest.approx(y.mean(), rel=1e-6)
    # A prior is one more measurement.
    free = sf.fit(line, {"a": 1.0, "b": 0.0}, data)
    weights = np.linalg.inv(free.covariance)
    constrained = sf.fit(line, {"a": 1.0, "b": 0.0}, data, priors=sf.Prior("b", 2.0, 0.1))
    expected = np.linalg.inv(weights + np.diag([0, 100.0]))
    np.testing.assert_allclose(constrained.covariance, expected, rtol=1e-5)
    np.testing.assert_allclose(list(constrained.params.values()),
                               expected @ (weights @ list(free.params.values()) + [0, 200.0]), rtol=1e-5)
    joint = sf.fit(line, {"a": 1.0, "b": 0.0}, data, priors=[sf.Prior(["a", "b"], [0, 2], [[1e12, 0], [0, 0.01]])])
    assert joint.params == pytest.approx(constrained.params, rel=1e-5)


def test_whitening(y):
    covariance = 0.09 * np.exp(-np.abs(X[:, None] - X) / 1.5)
    W = np.linalg.inv(np.linalg.cholesky(covariance))
    reference = sf.fit(decay, P0, sf.XYData(X, y, cov_y=covariance))
    own = sf.WhiteningOperator(lambda r: W @ r, np.linalg.slogdet(covariance)[1], 0.3)
    for operator in (own, sf.exponential_whitening(X, 0.3, 1.5)):
        result = sf.fit(decay, P0, sf.XYData(X, y, whitening=operator))
        assert result.params == pytest.approx(reference.params, rel=1e-5)
        assert result.loglikelihood == pytest.approx(reference.loglikelihood)
    noise = np.linspace(0.1, 0.2, 13)
    both = sf.fit(decay, P0, sf.XYData(X, y, cov_y=covariance + np.diag(noise**2)))
    result = sf.fit(decay, P0, sf.XYData(X, y, whitening=sf.exponential_whitening(X, 0.3, 1.5, sigma_y=noise)))
    assert result.params == pytest.approx(both.params, rel=1e-5)
    assert result.loglikelihood == pytest.approx(both.loglikelihood)


def test_several_coordinates():
    x = np.random.default_rng(3).uniform(size=(20, 2))
    z = 2 * x[:, 0] - x[:, 1] + 1 + 0.1 * np.random.default_rng(4).normal(size=20)
    result = sf.fit(lambda x, a, b, c: a * x[:, 0] + b * x[:, 1] + c, {"a": 1.0, "b": 1.0, "c": 0.0},
                    sf.XYData(x, z, sigma_y=0.1))
    np.testing.assert_allclose(list(result.params.values()), np.linalg.lstsq(np.c_[x, np.ones(20)], z)[0], rtol=1e-5)
    np.testing.assert_allclose(result.fitted(), result(x))


def test_input_is_copied(y):
    values = y.copy()
    data = sf.XYData(X, values, sigma_y=0.3)
    values[:] = 0
    assert sf.fit(line, {"a": 1.0, "b": 1.0}, data)["b"] != 0


def test_pickle(result):
    loaded = pickle.loads(pickle.dumps(result))
    assert loaded.params == result.params
    assert repr(loaded) == repr(result)
    np.testing.assert_array_equal(loaded.covariance, result.covariance)
    bootstrap = pickle.loads(pickle.dumps(result.bootstrap(5, seed=1)))
    assert len(bootstrap.samples["tau"]) == 5
    for unpickled in (loaded, bootstrap):
        with pytest.raises(RuntimeError, match="fit again"):
            unpickled.confint("tau")
    assert copy.deepcopy(result).confint("tau") == result.confint("tau")


def test_names_are_those_of_python(y):
    # Python reads the micro sign in source code as the Greek letter.
    result = sf.fit(lambda x, µ, b: µ * x + b, {"\u00b5": -1.0, "b": 0.0}, sf.XYData(X, y), bounds={"\u03bc": (None, 0)})
    assert result["\u00b5"] == result["\u03bc"] < 0


def test_other_threads_are_refused(result):
    errors = []

    def work():
        try:
            result.confint("tau")
        except RuntimeError as error:
            errors.append(str(error))
    thread = threading.Thread(target=work)
    thread.start()
    thread.join()
    assert "processes" in errors[0]


def test_warnings_name_the_line_of_the_user(y):
    saturation = sf.fit(lambda x, V, K: V * x / (K + x), {"V": 1.0, "K": 0.5},
                        sf.XYData([0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.2], [0.09, 0.13, 0.26, 0.31, 0.47, 0.55, 0.68], sigma_y=0.15),
                        bounds={"K": (0, None)})
    with pytest.warns(UserWarning) as caught:
        saturation.profile("K", "V")
    assert {w.filename for w in caught} == {__file__}


@pytest.mark.parametrize("error, call", [
    (ValueError, lambda y: sf.fit(line, {"a": 1, "b": 1}, sf.XYData(X, y[:5]))),
    (ValueError, lambda y: sf.fit(line, {"a": 1, "b": 1}, sf.XYData(X, y, sigma_y=-1))),
    (ValueError, lambda y: sf.fit(line, {"a": 1, "b": 1}, sf.CountData(X, y))),
    (ValueError, lambda y: sf.fit(line, {"a": 1, "b": 1}, sf.XYData(X, y), fixed="c")),
    (ValueError, lambda y: sf.fit(line, {"a": 1, "b": 1}, sf.XYData(X, y), bounds={"a": (2, 3)})),
    (ValueError, lambda y: sf.fit(lambda x, a: 1.0, {"a": 1}, sf.XYData(X, y))),
    (ValueError, lambda y: sf.XYData(X, y + 1j)),
    (ValueError, lambda y: sf.fit([line], {"a": 1, "b": 1}, [])),
    (ValueError, lambda y: sf.fit(line, {"a": [1, 2], "b": [0, 1]}, sf.XYData(X, y))),
    (ValueError, lambda y: sf.XYData(np.ma.array(X, mask=X > 5), y)),
    (ValueError, lambda y: sf.Prior(["a", "b"], [1, 2], [0.1, 0.2])),
    (IndexError, lambda y: sf.fit(line, {"a": 1, "b": 1}, sf.XYData(X, y)).predict(X, dataset=1)),
    (TypeError, lambda y: sf.fit(line, {"a": 1, "b": 1}, sf.XYData(X, y), fixed={"b": 0})),
    (TypeError, lambda y: sf.fit([line, line], {"a": 1, "b": 1}, sf.XYData(X, y))),
    (TypeError, lambda y: sf.fit(line, [1, 1], sf.XYData(X, y))),
    (TypeError, lambda y: sf.fit(line, {"a": 1, "b": 1}, y)),
    (TypeError, lambda y: sf.fit(line, {"a": 1, "c": 1}, sf.XYData(X, y))),
    (ZeroDivisionError, lambda y: sf.fit(lambda x, a: x / 0 if False else 1 // 0, {"a": 1}, sf.XYData(X, y))),
    (KeyError, lambda y: sf.fit(line, {"a": 1, "b": 1}, sf.XYData(X, y)).confint("c")),
    (ValueError, lambda y: sf.fit(line, {"a": 1, "b": 1}, sf.XYData(X, y)).confint("a", level=95)),
])
def test_errors_are_python_errors_of_one_line(y, error, call):
    with pytest.raises(error) as caught:
        call(y)
    assert type(caught.value) is error
    assert "\n" not in str(caught.value) and "Stacktrace" not in str(caught.value)


def test_failed_fit_is_reported(y):
    result = sf.fit(lambda x, a, b: (a + b) * x, {"a": 1.0, "b": 1.0}, sf.XYData(X, y, sigma_y=0.3))
    assert not result.success
    assert result.message
    assert not np.isfinite(result.errors["a"])
    with pytest.raises(ValueError):
        result.confint("a")
