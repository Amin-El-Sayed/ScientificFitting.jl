# Which fit?

Every fit is `fit(model, p0, data)`. The type of `data` says how the measurement scatters.

| You have | Data |
|:--|:--|
| Readings with known uncertainties | `XYData(x, y; sigma_y=0.1)`, one number or one per point |
| Readings without uncertainties | `XYData(x, y)` |
| Only their ratios are known | `XYData(x, y; sigma_y=weights, absolute_sigma=false)` |
| Uncertain `x` as well | `XYData(x, y; sigma_y, sigma_x)` |
| A common calibration error `s` | `XYData(x, y; sigma_y, cov_y=fill(s^2, n, n))` |
| Correlated readings | `XYData(x, y; cov_y=C)`, dense or sparse |
| An error that is a fraction of the true value | `XYData(x, y; sigma_y, relative_sigma_y=0.03)` |
| Counts at given `x` | `CountData(x, n)` |
| A histogram | `HistogramData(edges, n)` |
| Single events | `EventData(events)` |
| Your own likelihood | `CustomCost(p -> -2 * loglikelihood(p); nobs=n)` |

The uncertainties are standard deviations of a single value. If ``y`` is the mean of ``m`` readings, that is the
scatter of one reading divided by ``\sqrt m``. Resolution of a digital display with step
``a``: ``a/\sqrt{12}``.

## The model

```julia
model(p, x) = @. p.A * exp(-x / p.tau) + p.b
```

- `p` has the form of `p0`. With `p0 = [5.0, 2.0]` the model reads `p[1]` and `p[2]`.
- `x` is a vector, and the model returns one value for each element. Several coordinates per point are given as a vector of
  tuples.
- For `CountData` the model is the expected count. For `HistogramData` it is the expected number of
  events *per unit of* `x`, which is integrated over each bin. For `EventData` it is the normalized density.
- Derivatives are computed automatically. If the model calls code that accepts only `Float64`, pass
  `autodiff=AutoFiniteDiff()`.

## Starting values

They should be of the right order of magnitude. Periodic models and peaks are the exception: the starting
frequency must be right within about ``1/T`` for a series of length ``T``, and a starting peak must overlap the real one. Read
them off a plot. If several minima are possible, compare several starts:

```julia
starts = [(A=1.0, omega=w, phi=0.0) for w in 1:0.5:10]
best = argmin(r -> r.chi2, filter(r -> r.retcode == ReturnCode.Success, [fit(model, p0, data) for p0 in starts]))
```

## What you know about the parameters

| | |
|:--|:--|
| Known exactly | `fixed=(:b,)` holds `b` at its value in `p0` |
| Measured elsewhere as ``2.0 \pm 0.1`` | `priors=Prior(:tau, 2.0, 0.1)` |
| Several correlated values from elsewhere | `priors=Prior((:A, :tau), [5.0, 2.0], covariance)` |
| Must be positive | `bounds=(tau=(0, Inf),)` |

Set bounds only where the model has no meaning beyond them. For everything else a prior is more
honest, since it says how well the value is known.

## Several data sets

```julia
fit([model1, model2], (tau=2.0, A1=5.0, A2=3.0), [data1, data2])
```

All models receive all parameters and use what they need. A parameter used by both is shared. The kinds of data may differ.
Such a fit uses the whole information, including correlations, which averaging two separate results does not.
