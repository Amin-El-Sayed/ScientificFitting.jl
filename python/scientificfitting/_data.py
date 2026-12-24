"""Descriptions of measured data. They hold copies of the arrays; the core checks them in `fit`."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from unicodedata import normalize

import numpy as np


def parameter(name):
    """Name of a parameter as Python reads it in source code, where µ and μ are the same letter."""
    return normalize("NFKC", str(name))


def real(values, name):
    """Copy as an array of floats, or as a SciPy matrix in CSC form."""
    if np.ma.is_masked(values):
        raise ValueError(f"{name} has masked values; remove these points from all arrays")
    if hasattr(values, "tocsc"):
        matrix = values.tocsc(copy=True).astype(float)
        matrix.sum_duplicates()
        matrix.sort_indices()
        return matrix
    try:
        array = np.asarray(values)
        if np.iscomplexobj(array):
            raise TypeError
        return np.array(array, dtype=float)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must contain real numbers; pass uncertainties separately, "
                         "for example as sigma_y") from None


class _Data:
    """Subclasses list the arrays they hold in `_first`, `_second` and `_options`."""

    _second: str | None = None
    _options: tuple[str, ...] = ()

    def __post_init__(self):
        for name in self._arrays():
            value = getattr(self, name)
            if value is not None:
                object.__setattr__(self, name, real(value, name))

    def _arrays(self):
        return [name for name in (self._first, self._second, *self._options) if name]

    def _describe(self):
        second = getattr(self, self._second) if self._second else None
        return (type(self).__name__, getattr(self, self._first), second,
                {name: getattr(self, name) for name in self._options})


@dataclass(frozen=True, eq=False)
class XYData(_Data):
    """Measured points with Gaussian errors in `y` and, if given, in `x`.

    `sigma_y` is the standard uncertainty of `y`, one number or one per point, `cov_y` a
    covariance matrix, dense or from SciPy. Both together are independent contributions.
    `sigma_x` and `cov_x` do the same for `x`. `relative_sigma_y` is a fraction of the
    model value. With `absolute_sigma=False` only the ratios of the uncertainties are known.

    Without uncertainties the size of the errors is estimated from the scatter around the
    curve. For several coordinates `x` has one row per point.
    """

    x: np.ndarray
    y: np.ndarray
    sigma_y: np.ndarray | None = None
    sigma_x: np.ndarray | None = None
    cov_y: np.ndarray | None = None
    cov_x: np.ndarray | None = None
    relative_sigma_y: np.ndarray | None = None
    whitening: WhiteningOperator | None = None
    absolute_sigma: bool = True

    _first = "x"
    _second = "y"
    _options = ("sigma_y", "sigma_x", "cov_y", "cov_x", "relative_sigma_y")

    def _describe(self):
        kind, x, y, options = super()._describe()
        whitening = None if self.whitening is None else self.whitening._describe()
        return kind, x, y, {**options, "whitening": whitening, "absolute_sigma": bool(self.absolute_sigma)}


@dataclass(frozen=True, eq=False)
class CountData(_Data):
    """Independent Poisson counts. The model returns the expected count at each `x`.

    `counts` are the numbers actually counted. Measuring times, efficiencies and
    background belong into the model.
    """

    x: np.ndarray
    counts: np.ndarray

    _first = "x"
    _second = "counts"


@dataclass(frozen=True, eq=False)
class HistogramData(_Data):
    """Poisson counts in bins. The model returns the expected events per unit of `x`."""

    edges: np.ndarray
    counts: np.ndarray

    _first = "edges"
    _second = "counts"


@dataclass(frozen=True, eq=False)
class EventData(_Data):
    """Individual events, not binned. The model returns the normalized probability density.

    With `domain=(a, b)` it returns the expected events per unit of `x` instead, and the
    total over the domain is fitted as well.
    """

    events: np.ndarray
    domain: np.ndarray | None = None

    _first = "events"
    _options = ("domain",)


@dataclass(frozen=True, eq=False)
class CustomCost:
    """A complete `-2 log L`, called as `cost(**parameters)`, for `nobs` observations."""

    cost: Callable[..., float]
    nobs: int


@dataclass(frozen=True, eq=False)
class Prior:
    """An independent earlier measurement of one or several parameters.

    `Prior("tau", 2.0, 0.1)`, with different uncertainties below and above
    `Prior("tau", 2.0, (0.1, 0.2))`, or with a covariance matrix
    `Prior(["A", "tau"], [5.0, 2.0], covariance)`.
    """

    name: str | Sequence[str]
    mean: np.ndarray
    sigma: np.ndarray

    def __post_init__(self):
        names = [self.name] if isinstance(self.name, str) else list(self.name)
        mean, sigma, k = real(self.mean, "mean"), real(self.sigma, "sigma"), len(names)
        if not (mean.shape == () and sigma.shape in ((), (2,)) if k == 1 else (mean.shape, sigma.shape) == ((k,), (k, k))):
            raise ValueError("a Prior needs a name, a mean and an uncertainty or a pair of them, "
                             "or several names, their means and their covariance matrix")
        for key, value in (("name", [parameter(name) for name in names]), ("mean", mean), ("sigma", sigma)):
            object.__setattr__(self, key, value)

    def _describe(self):
        return self.name, self.mean, self.sigma


@dataclass(frozen=True, eq=False)
class WhiteningOperator:
    """A data covariance `C` given by its action instead of a matrix.

    `whiten(r)` returns `W @ r` with `W.T @ W = inv(C)`; `logdet_covariance` is `log(det(C))`.
    `marginal_sigma` is used only for error bars and prediction bands.
    """

    whiten: Callable[[np.ndarray], np.ndarray] | None
    logdet_covariance: float
    marginal_sigma: np.ndarray | None = None
    _exponential: tuple | None = field(default=None, repr=False)

    def __post_init__(self):
        if self.marginal_sigma is not None:
            object.__setattr__(self, "marginal_sigma", real(self.marginal_sigma, "marginal_sigma"))

    def _describe(self):
        if self._exponential is not None:
            return None, self._exponential, None
        return (lambda r: np.asarray(self.whiten(np.asarray(r)), dtype=float), float(self.logdet_covariance),
                self.marginal_sigma)


def exponential_whitening(x, sigma, correlation_length, sigma_y=0.0) -> WhiteningOperator:
    """Noise with covariance `sigma**2 * exp(-abs(x[i] - x[j]) / correlation_length)`, for example a slow drift.

    `sigma_y` is an additional independent error of each point. `x` must be strictly increasing.
    Time and memory grow linearly with the number of points.
    """
    return WhiteningOperator(None, np.nan, None, (real(x, "x"), float(sigma), float(correlation_length),
                                                  real(sigma_y, "sigma_y")))
