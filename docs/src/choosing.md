# Which fit?

Every fit is `fit(model, p0, data)`. The type of `data` says how the measurement scatters.

| You have | Data |
|:--|:--|
| Readings with known uncertainties | `XYData(x, y; sigma_y=0.1)`, one number or one per point |
| Readings without uncertainties | `XYData(x, y)` |
| Uncertain `x` as well | `XYData(x, y; sigma_y=0.1, sigma_x=0.05)` |
| Counts at given `x` | `CountData(x, counts)` |
| A histogram | `HistogramData(edges, counts)` |
| Single events | `EventData(events)` |

An uncertainty is the standard deviation of one value `y[i]`:

- mean of ``m`` readings: the scatter of one reading divided by ``\sqrt m``;
- digital display with steps of ``a``: ``a/\sqrt{12}``.

## The model

```julia
model(p, x) = @. p.A * exp(-x / p.tau) + p.b
p0 = (A=5.0, tau=2.0, b=0.0)
```

`x` is the whole vector, and the model returns one value for each element. For counts the model is the expected
count, for a histogram the expected number of events *per unit of* `x`, and for single events the
normalized density. [Counts and histograms](examples/counts.md) shows both.

## Starting values

The right order of magnitude is enough, with two exceptions. Read these off a plot:

- **Oscillations**: the frequency must be right within about ``1/T`` for a series of length ``T``.
- **Peaks**: the starting peak must overlap the real one.

If several minima are possible, compare several starts:

```julia
wave(p, x) = @. p.A * sin(p.omega * x + p.phi)
fits = [fit(wave, (A=1.0, omega=w, phi=0.0), data) for w in 1:0.5:10]
best = argmin(r -> r.minus2loglikelihood, filter(r -> r.retcode == ReturnCode.Success, fits))
```

## What you know about the parameters

These are options of `fit`, as in `fit(model, p0, data; fixed=(:b,))`.

| The parameter is | Option |
|:--|:--|
| known exactly | `fixed=(:b,)` holds `b` at its value in `p0` |
| measured elsewhere as ``2.0 \pm 0.1`` | `priors=Prior(:tau, 2.0, 0.1)` |
| one of several correlated values from elsewhere | `priors=Prior((:A, :tau), [5.0, 2.0], covariance)` |
| impossible beyond a limit | `bounds=(tau=(0, Inf),)` |

## Special cases

| You have | Data |
|:--|:--|
| Only the ratios of the uncertainties | `XYData(x, y; sigma_y=ratios, absolute_sigma=false)` |
| A common calibration error `s` | `XYData(x, y; sigma_y=0.1, cov_y=fill(s^2, length(y), length(y)))` |
| Correlated readings | `XYData(x, y; cov_y=C)`, dense or sparse |
| An independent error of each point that is a fraction of the true value | `XYData(x, y; sigma_y=0.1, relative_sigma_y=0.03)` |
| Several data sets with shared parameters | `fit([model1, model2], p0, [data1, data2])` |
| Several coordinates per point | `x` as a vector of tuples |
| Your own likelihood ``L`` | `fit(CustomCost(p -> -2 * logL(p); nobs=n), p0)`, without a model |
| A model that accepts only `Float64` | `fit(...; autodiff=AutoFiniteDiff())` |

With several data sets all models receive all parameters and use what they need. The kinds of data may differ. See
[Shared parameters](examples/shared_parameters.md).
