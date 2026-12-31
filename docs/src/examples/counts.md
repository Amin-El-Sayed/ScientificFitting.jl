# Counts and histograms

A detector counts the decays of a short-lived source for 10 s, once per minute. The source gives
``S`` counts at the start and half as many after each time ``T``. A constant background ``B``
adds to them. We want the half-life ``T``. All data on this page are made up.

```@example counts
using ScientificFitting, CairoMakie, Distributions

t = 0:18                                     # start of the counting window in min
n = [48, 37, 35, 27, 27, 17, 22, 13, 16, 8, 13, 5, 11, 4, 7, 2, 6, 1, 5]

decay(p, t) = @. p.S * exp(-log(2) * t / p.T) + p.B
p0 = (S=40.0, T=4.0, B=3.0)
bounds = (S=(0, Inf), T=(0, Inf), B=(0, Inf))
result = fit(decay, p0, CountData(t, n); bounds)
```

```@example counts
plot_fit(result; xlabel="Time", xunit="min", ylabel="Counts in 10 s")
```

`CountData` takes the numbers as they were counted, without errors. The model returns the
expected count ``\mu`` for each window, and the Poisson distribution tells how far a count
scatters around it. [Theory](../statistics_data.md#Counts-and-histograms) shows the likelihood. The
bars ``\pm\sqrt n`` in the plot are a guide for the eye, the fit does not use them.

If the windows have different lengths, multiply the rate by the length inside the model. Never
divide the counts or subtract a background from them, because the result no longer follows a
Poisson distribution.

The measurement ends before the source has decayed, so the background is poorly known. The
interval ``B \pm`` standard error includes negative values, which are impossible. Quote the
95 % intervals of the report. They follow the likelihood and respect the bounds.

```@example counts
fit_report(result)
```

## Weights from the counts pull the curve down

A common recipe is a least-squares fit with ``\sigma = \sqrt n``.

```@example counts
weighted = fit(decay, p0, XYData(t, n; sigma_y=sqrt.(n)); bounds)
```

```@example counts
totals = (counted=sum(n), poisson=sum(fitted(result)), weighted=sum(fitted(weighted)))
map(v -> round(v; digits=1), totals)
```

The Poisson fit reproduces the total number of counts. The weighted fit loses 17 of them. A
count that is low by chance gets a small error and therefore a large weight. The loss equals
``\chi^2``, about one count per point, however large the counts are. The value of ``\chi^2``
itself looks normal and gives no warning.

Here the background is pushed to zero. The error of ``T`` is smaller than before mainly because
``B`` now rests on its bound and is treated as known.

## A histogram with bins of different width

A pulse-height spectrum has a Gaussian peak on a uniform background. The bins become wider where
there are few events.

```@example counts
edges = [0.0, 0.4, 0.9, 1.5, 2.2, 3.0, 4.0, 5.2, 6.6, 8.2, 10.0]     # V
events = [0, 3, 9, 24, 47, 69, 51, 24, 8, 4]

peak(p, u) = p.N .* pdf.(Normal(p.mu, p.sigma), u) .+ p.b
spectrum = fit(peak, (N=200.0, mu=3.8, sigma=1.0, b=1.0), HistogramData(edges, events);
    bounds=(N=(0, Inf), sigma=(0, Inf), b=(0, Inf)))
```

```@example counts
plot_fit(spectrum; xlabel="Pulse height", xunit="V", ylabel="Events per V")
```

The model returns events per volt, and `HistogramData` integrates it over each bin. ``N`` is
therefore the number of events in the peak, whatever the bins are. The value at the bin center
would be wrong where the curve bends within a bin. Because the widths differ, the plot shows
counts divided by the bin width.

Keep empty bins, because no events is also a measurement. The recipe above would give the first bin
the error zero, and the fit would be impossible.

```@example counts
diagnose(spectrum)
```

The size of the residuals is fine, their order is suspicious: the curve is too high in the first
three bins. With real data, check next whether the background is really uniform down to 0 V.
