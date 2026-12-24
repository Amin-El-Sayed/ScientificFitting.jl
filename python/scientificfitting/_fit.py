"""`fit` and its result."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from copy import deepcopy
from dataclasses import dataclass
from html import escape
from operator import index
from types import SimpleNamespace

import numpy as np

from ._data import CustomCost, Prior, parameter, real
from ._julia import call


def _keep(errors, function):
    """Remember an error of the user's function, to raise it unchanged after the way through Julia."""
    def guarded(*args):
        try:
            return function(*args)
        except BaseException as error:      # also Ctrl-C
            errors.append(error)
            raise
    return guarded


def _call_model(model, names):
    def evaluate(values, x):
        x = np.asarray(x)
        # The solver may leave the domain of a log or sqrt. It turns back at NaN.
        with np.errstate(all="ignore"):
            y = np.asarray(model(x, **dict(zip(names, values))))
        if y.shape != x.shape[:1] or np.iscomplexobj(y):
            raise ValueError(f"the model must return one real number per element of x, "
                             f"but returned shape {y.shape} for {len(x)} values")
        return y.astype(float)
    return evaluate


def _call_cost(cost, names):
    def evaluate(values):
        with np.errstate(all="ignore"):
            return float(cost(**dict(zip(names, values))))
    return evaluate


def fit(model: Callable | Sequence[Callable] | CustomCost, p0: Mapping[str, float], data=None, *,
        bounds: Mapping[str, tuple] | None = None, fixed: str | Sequence[str] = (),
        priors: Prior | Sequence[Prior] = (), maxiter: int = 500) -> Result:
    """Fit `model` to `data`, starting at the parameters `p0`.

    `model(x, A, tau)` takes `x` first and then the parameters by the names in `p0`, for
    example `{"A": 5.0, "tau": 2.0}`, and returns one value per element of `x`. For several
    data sets pass a list of models and a list of data; parameters of the same name are shared,
    and each model takes all of them. `fit(CustomCost(...), p0)` minimizes your own cost.

    `bounds` are limits such as `{"tau": (0, None)}`. `fixed` names parameters held at their
    value in `p0`. `maxiter` limits the iterations of one of several attempts. A failed fit does not raise an error; see `Result.success`.
    """
    if not isinstance(p0, Mapping) or not p0:
        raise TypeError('p0 must be a dict of names and starting values, for example {"A": 5.0, "tau": 2.0}')
    names = [parameter(name) for name in p0]
    start = real(list(p0.values()), "p0")
    if start.ndim != 1:
        raise ValueError("p0 needs one number for each parameter")
    if isinstance(fixed, Mapping):
        raise TypeError("fixed takes names; the parameters are held at their values in p0")
    if bounds is not None and not isinstance(bounds, Mapping):
        raise TypeError('bounds must be a dict, for example {"tau": (0, None)}')
    if isinstance(model, CustomCost):
        if data is not None:
            raise TypeError("a CustomCost takes no data; use fit(cost, p0)")
        models, datasets = [None], [model]
    elif isinstance(model, Sequence):
        if not isinstance(data, Sequence):
            raise TypeError("several models need a list of data sets, one for each model")
        models, datasets = list(model), list(data)
        if len(models) != len(datasets):
            raise ValueError(f"got {len(models)} models for {len(datasets)} data sets")
    else:
        models, datasets = [model], [data]
    errors, descriptions = [], []
    for d in datasets:
        if isinstance(d, CustomCost):
            descriptions.append(("CustomCost", _keep(errors, _call_cost(d.cost, names)), int(d.nobs), {}))
        elif hasattr(d, "_describe"):
            descriptions.append(d._describe())
        else:
            raise TypeError("data must be XYData, CountData, HistogramData, or EventData, "
                            "for example XYData(x, y, sigma_y=0.1)")
    limits = [(parameter(name), -np.inf if lo is None else float(lo), np.inf if hi is None else float(hi))
              for name, (lo, hi) in (bounds or {}).items()]
    fixed = [parameter(name) for name in ([fixed] if isinstance(fixed, str) else fixed or ())]
    priors = [priors] if isinstance(priors, Prior) else list(priors or ())
    functions = [f and _keep(errors, _call_model(f, names)) for f in models]
    try:
        julia, values = call("fit", functions, names, start, descriptions, limits, fixed,
                             [prior._describe() for prior in priors], int(maxiter))
    except Exception:
        if errors:
            raise errors[0] from None
        raise
    return Result(julia, names, values, len(datasets))


def _call_on(julia, name, *args):
    if julia is None:
        raise RuntimeError("a pickled result holds only numbers; fit again for intervals, curves and plots")
    return call(name, julia, *args)


class Result:
    """Fitted parameters with uncertainties.

    `result["tau"]` is a fitted value and `result(x)` evaluates the fitted curve. `params` and
    `errors` are dicts of the values and their standard errors, `covariance` is ordered as
    `names`. `success` tells whether the fit can be used, `message` why not.

    `chi2`, `ndf`, `pvalue`: goodness of fit; `scale`: square of the factor by which the errors
    were scaled, 1 if they were given. `loglikelihood`, `aic`, `aicc`, `bic`: for the comparison
    of models. A result can be pickled; the copy keeps the numbers, but intervals, curves and
    plots need a new fit.
    """

    def __init__(self, julia, names, values, datasets):
        self._julia = julia
        self.names: list[str] = names
        self.params: dict[str, float] = dict(zip(names, np.array(values["values"], dtype=float).tolist()))
        self.errors: dict[str, float] = dict(zip(names, np.array(values["errors"], dtype=float).tolist()))
        self.covariance: np.ndarray = np.array(values["covariance"], dtype=float)
        self.chi2: float = values["chi2"]
        self.ndf: int = values["ndf"]
        self.pvalue: float = values["pvalue"]
        self.scale: float = values["scale"]
        self.nobs: int = values["nobs"]
        self.loglikelihood: float = values["loglikelihood"]
        self.aic: float = values["aic"]
        self.aicc: float = values["aicc"]
        self.bic: float = values["bic"]
        self.success: bool = values["success"]
        self.message: str = values["message"]
        self._text = values["text"]
        self._datasets = datasets
        self._rows = [tuple(row) for row in values["rows"]]

    def __getstate__(self):
        return {**self.__dict__, "_julia": None}

    def __deepcopy__(self, memo):
        copied = object.__new__(Result)
        copied.__dict__ = {**deepcopy(self.__getstate__(), memo), "_julia": self._julia}
        return copied

    def __copy__(self):
        return deepcopy(self)

    def _call(self, name, *args):
        return _call_on(self._julia, name, *args)

    def _position(self, dataset):
        """Number of a data set in Julia, which counts from 1."""
        try:
            return range(1, self._datasets + 1)[dataset]
        except IndexError:
            raise IndexError(f"there is no data set {dataset}; the fit has {self._datasets}, counted from 0") from None

    def _name(self, name):
        name = parameter(name)
        if name not in self.params:
            raise KeyError(f"no parameter named {name!r}; the parameters are {', '.join(self.names)}")
        return name

    def __getitem__(self, name: str) -> float:
        return self.params[self._name(name)]

    def __repr__(self):
        return self._text

    def _repr_html_(self):
        rows = "".join(f"<tr><td>{escape(name)}</td><td>{escape(value)}</td></tr>" for name, value in self._rows)
        first, *rest = [line for line in self._text.splitlines() if line.strip()]
        summary = "<br>".join(escape(line.strip()) for line in rest[len(self._rows):])
        return f"<p>{escape(first)}</p><table>{rows}</table><p>{summary}</p>"

    @property
    def correlation(self) -> np.ndarray:
        """Correlation matrix, ordered as `names`."""
        sigma = np.sqrt(np.diag(self.covariance))
        with np.errstate(invalid="ignore"):
            return self.covariance / np.outer(sigma, sigma)

    def __call__(self, x, dataset: int = 0):
        """The fitted curve at `x`. `dataset` is a position in the list of data sets."""
        return self.predict(x, dataset=dataset)

    def predict(self, x, interval: str | None = None, level: float = 0.95, dataset: int = 0, sigma_y=None):
        """The fitted curve at `x`, or an object with `prediction`, `lower` and `upper`.

        With `interval="confidence"` the true curve lies between them with probability `level`
        at each `x`, with `interval="prediction"` a new measurement does. Its error is that of
        the data; give `sigma_y` if these have different uncertainties.
        """
        points = real(x, "x")
        sigma = None if sigma_y is None else real(sigma_y, "sigma_y")
        values = self._call("predict", np.atleast_1d(points), interval, float(level), self._position(dataset), sigma)

        def shape(v):
            v = np.array(v, dtype=float)
            return float(v[0]) if points.ndim == 0 else v
        return shape(values) if interval is None else SimpleNamespace(**{k: shape(v) for k, v in values.items()})

    def confint(self, name: str | None = None, level: float = 0.95, method: str = "profile"):
        """Confidence interval `(lower, upper)` of one parameter, or a dict of all.

        `"profile"` follows the likelihood and need not be symmetric; `"hessian"` is the
        symmetric interval from the standard error.
        """
        if name is not None:
            return tuple(self._call("intervals", self._name(name), float(level), method))
        return dict(zip(self.names, map(tuple, self._call("intervals", None, float(level), method))))

    def bootstrap(self, samples: int = 1000, seed: int | None = None) -> Bootstrap:
        """Simulate the experiment with the fitted parameters as truth and fit each simulation."""
        julia, values, failed = self._call("bootstrap", int(samples), None if seed is None else index(seed))
        return Bootstrap(julia, self, np.array(values, dtype=float), failed)

    def profile(self, name: str, name2: str | None = None, level: float = 0.95, points: int | None = None):
        """Profile likelihood of one parameter, or the confidence region of two.

        One parameter gives `values`, the `rise` of `-2 log L` and the `interval`; two give the
        border `x`, `y` of the region. Both have the `threshold` of the rise at `level`.
        """
        if name2 is None:
            values = self._call("profile", self._name(name), float(level), int(points or 41))
        else:
            values = self._call("region", self._name(name), self._name(name2), float(level), int(points or 72))
        return SimpleNamespace(**{key: tuple(v) if key in ("interval", "best") else
                                  v if key == "threshold" else np.array(v, dtype=float) for key, v in values.items()})

    def diagnose(self) -> Diagnosis:
        """Check the size, the order and the largest of the residuals."""
        problems, pvalues, text = self._call("diagnose")
        return Diagnosis(dict(problems), dict(pvalues), text)

    def report(self, level: float = 0.95) -> str:
        """Complete text report with intervals and correlations."""
        return self._call("report", float(level))

    def residuals(self, weighted: bool = True) -> np.ndarray:
        """Data minus fit, by default in units of the standard uncertainty."""
        return np.array(self._call("residuals", bool(weighted)), dtype=float)

    def fitted(self) -> np.ndarray:
        """Expected value of every observation."""
        return np.array(self._call("fitted"), dtype=float)

    def plot(self, **options):
        """Data, fitted curve with confidence band, and pulls. Returns `(figure, axes)`.

        - `style`: "journal" (86 mm wide, 8 pt), "thesis" (150 mm, 10 pt, serif) or "screen",
          the default except for your own axes.
        - `width`: another width in mm; text keeps its size. `dark=True`: dark background.
        - `xlabel`, `ylabel`, `xunit`, `yunit`; `xscale`, `yscale`: "linear" or "log".
        - `dataset`: position or list of positions, all by default; `labels` names them.
        - `level=0.95`: confidence level of the band, or None. `residuals=True`: show the pulls.
        - `panel`: list the fitted parameters; by default except for "journal".
        - `xlims`: range of the curve. `axes`: draw into one or two axes of your own.
        """
        from ._plots import plot_fit
        return plot_fit(self, **options)

    def plot_profile(self, *names: str, **options):
        """Profile of one parameter, region of two, or a matrix of all. Returns `(figure, axes)`.

        The dashed parabola and ellipse belong to the covariance matrix. Options: `level`,
        `style`, `width`, `dark`, and `labels`, a dict that replaces parameter names.
        """
        from ._plots import plot_profile
        return plot_profile(self, *names, **options)


class Bootstrap:
    """Simulated fits: `samples["tau"]` is an array; `failed` counts the fits without a result.

    A copy made by pickling keeps the samples, but has no `confint`.
    """

    def __init__(self, julia, result, samples, failed):
        self._julia, self._result, self.failed = julia, result, failed
        free = [name for name, row in zip(result.names, result._rows) if not row[1].endswith("(held)")]
        self.samples: dict[str, np.ndarray] = dict(zip(free, samples))

    def __getstate__(self):
        return {**self.__dict__, "_julia": None}

    def confint(self, name: str | None = None, level: float = 0.95):
        """Interval of one parameter, or a dict of all, from the quantiles of the samples."""
        if name is not None:
            return tuple(_call_on(self._julia, "intervals", self._result._name(name), float(level)))
        return dict(zip(self._result.names, map(tuple, _call_on(self._julia, "intervals", None, float(level)))))


@dataclass(frozen=True)
class Diagnosis:
    """`problems` found, with an explanation each, and the `pvalues` of the checks."""

    problems: dict[str, str]
    pvalues: dict[str, float]
    _text: str

    def __repr__(self):
        return self._text
