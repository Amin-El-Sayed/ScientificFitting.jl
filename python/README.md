# scientificfitting

Fit curves to measured data and quote reliable uncertainties. This is the Python interface to
[ScientificFitting.jl](https://github.com/Amin-El-Sayed/ScientificFitting.jl); all calculations
are done there.

```bash
pip install "scientificfitting[plot]"
```

Julia is found or installed automatically. The first fit after the installation takes a few
minutes, because the Julia packages are downloaded and compiled once.

```python
import numpy as np
import scientificfitting as sf

t = np.array([0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
u = np.array([5.52, 3.61, 2.39, 1.55, 1.28, 0.96, 0.71])

def decay(t, A, tau, b):
    return A * np.exp(-t / tau) + b

result = sf.fit(decay, {"A": 5.0, "tau": 2.0, "b": 0.0}, sf.XYData(t, u, sigma_y=0.08))
print(result)
```

```text
Fit converged
  A   = 5.05 ± 0.11
  tau = 2.05 ± 0.12
  b   = 0.482 ± 0.099
  chi2/ndf = 3.239/4, p = 0.52
```

| | |
|---|---|
| `result["tau"]`, `result.errors["tau"]` | value and standard error |
| `result.confint("tau")` | 95 % interval from the profile likelihood |
| `result(x)`, `result.predict(x, interval="confidence")` | fitted curve and its band |
| `result.chi2`, `result.ndf`, `result.pvalue` | goodness of fit |
| `result.diagnose()`, `result.report()` | check of the residuals, full text report |
| `figure, axes = result.plot(xlabel="Time", xunit="s")` | figure in the size of a journal, a thesis, or a screen |
| `result.plot_profile("A", "tau")` | confidence region |

Besides `XYData` with errors in `y` and `x`, covariance matrices and relative errors there are
`CountData`, `HistogramData`, `EventData`, and `CustomCost` for your own likelihood. Several data
sets can share parameters: `sf.fit([model1, model2], p0, [data1, data2])`. `help(sf.fit)` and
`help(sf.XYData)` describe the options, the
[documentation](https://amin-el-sayed.github.io/ScientificFitting.jl/) explains the statistics.

The Julia interface has the same names with two differences. Models are called as `f(p, x)` there
and as `f(x, A, tau)` here, like in SciPy. Derivatives are automatic there and differences here,
which needs more calls of the model.
