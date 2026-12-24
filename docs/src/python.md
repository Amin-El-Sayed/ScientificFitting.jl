# Python

```bash
pip install "scientificfitting[plot]"
```

Python 3.10 or newer is required. Julia is found or installed automatically. The first fit after the
installation takes a few minutes, because the Julia packages are downloaded and compiled once. After that, a session
needs a few seconds to start.

## A fit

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

The model takes `x` first and then the parameters by name, as in SciPy. The whole array `x` is passed at once.

```python
result["tau"], result.errors["tau"]          # value and standard error
result.confint("tau")                        # 95 % interval from the likelihood
result(2.5)                                  # value of the curve
result.predict(2.5, interval="confidence")   # with its band
print(result.diagnose())
print(result.report())
```

## Plots

`plot` returns ordinary Matplotlib objects. The styles are the same as in Julia: `"journal"`,
`"thesis"` and `"screen"`, see [Plots](plots.md).

```python
figure, axes = result.plot(style="journal", xlabel="Time", xunit="s", ylabel="Voltage", yunit="V")
axes[0].axvline(result["tau"], color="black", linestyle=":")
figure.savefig("decay.pdf")
result.plot_profile("A", "tau")
```

## Differences from Julia

Everything else in this documentation applies to Python as well. The data types, options and results have the same names.

| | Julia | Python |
|:--|:--|:--|
| Model | `f(p, x)` | `f(x, A, tau, b)` |
| Parameters | `(A=5.0, tau=2.0)` | `{"A": 5.0, "tau": 2.0}` |
| Options | `bounds=(tau=(0, Inf),)`, `fixed=(:b,)` | `bounds={"tau": (0, np.inf)}`, `fixed=["b"]` |
| Derivatives | automatic | differences, with more calls of the model |
| Number of a data set | from 1 | from 0 |

Fits run in the main thread of Python. For many fits in parallel use processes, for example `multiprocessing` with
the start method `"spawn"`. A `Result` can be sent back from there; it keeps all numbers, but intervals and
plots need the original.

If a single call of the model takes long, write it in Julia. A model that NumPy evaluates in microseconds gains nothing.
