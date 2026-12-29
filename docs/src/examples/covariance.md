# Correlated errors

A detector voltage decays after a pulse, ``U(t) = A\,\mathrm{e}^{-\lambda t} + C``, and we want
the decay rate ``\lambda``. Every reading has its own noise of 0.018 V. The baseline also drifts
by about 0.035 V and changes within a typical time ``\tau = 0.28`` s, so neighboring readings
are off in the same direction. The data are simulated with this noise.

A covariance matrix describes the drift. Its diagonal holds the variance of the drift, and the
element ``V_{ij}`` says how strongly the errors of readings ``i`` and ``j`` go together:

```math
V_{ij} = \sigma_\mathrm{drift}^2\,\mathrm{e}^{-|t_i - t_j|/\tau}
```

The noise of the single readings is independent. Give it as `sigma_y`, and it is added to the
matrix in `cov_y`.

```@example covariance
using ScientificFitting, CairoMakie

t = [0.0, 0.1190, 0.2381, 0.3571, 0.4762, 0.5952, 0.7143, 0.8333, 0.9524, 1.0714, 1.1905,
     1.3095, 1.4286, 1.5476, 1.6667, 1.7857, 1.9048, 2.0238, 2.1429, 2.2619, 2.3810, 2.5]
U = [2.16623, 1.90464, 1.68827, 1.57828, 1.34449, 1.22904, 1.10101, 1.05791, 0.97363,
     0.88257, 0.81542, 0.74456, 0.67276, 0.60263, 0.56175, 0.50169, 0.49266, 0.42593,
     0.41237, 0.41891, 0.39254, 0.32576]

drift = @. 0.035^2 * exp(-abs(t - t') / 0.28)

decay(p, t) = @. p.A * exp(-p.lambda * t) + p.C
p0 = (A=1.8, lambda=0.8, C=0.1)
result = fit(decay, p0, XYData(t, U; sigma_y=0.018, cov_y=drift))
```

```@example covariance
plot_fit(result; xlabel="Time", xunit="s", ylabel="Voltage", yunit="V")
```

The error bars show the total error of each reading, 0.039 V. The correlation is visible in the
lower panel, where several neighbors in a row lie on the same side of zero. With this
covariance matrix such runs are expected. [Theory](../statistics_data.md#Correlated-errors) explains
how the fit uses the matrix.

For your own instrument, record the baseline without a signal for a time much longer than
``\tau``. Subtract the mean, multiply readings that are a delay ``d`` apart, and average the
products. For ``d = 0`` this gives the total variance. For longer delays it follows
``\sigma_\mathrm{drift}^2\,\mathrm{e}^{-d/\tau}``, because the reading noise averages out.

## What happens if the correlation is ignored

```@example covariance
fit(decay, p0, XYData(t, U; sigma_y=hypot(0.018, 0.035)))
```

The error bars are the same as before, but the error of ``\lambda`` is too small by a factor 1.4.
A slow drift looks like a slightly different decay, and this fit does not know that. The
goodness of fit gives no warning, because the parameters absorb part of the drift.

## A common calibration error

Suppose the gain of the voltmeter is known to 2 %. All readings are then wrong by the same
factor, and the errors of two readings are fully correlated:

```@example covariance
gain = 0.02 * fitted(result)
fit(decay, p0, XYData(t, U; sigma_y=0.018, cov_y=drift + gain * gain'))
```

The curve stays the same. The error of ``A`` grows, and ``\lambda`` keeps its error because a
common factor does not change a decay rate. Independent errors of 2 % would be the wrong
description, since they would average out over the readings.

Compute the 2 % from the fitted curve as above. With `0.02 * U`, readings that happen to be low
get a smaller error and pull the curve down. A common zero error of 0.01 V
is the matrix `fill(0.01^2, length(t), length(t))`, and here it increases only the error of ``C``.

## Long series

A matrix for 20 000 readings needs 3 GB. For a drift of the form above, `exponential_whitening`
does the same without a matrix. We simulate such a series with ``\lambda = 1``:

```@example covariance
using Random

t_long = range(0, 2.5; length=20_000)
rho = exp(-step(t_long) / 0.28)
baseline = 0.035 * accumulate((b, z) -> rho * b + sqrt(1 - rho^2) * z, randn(Xoshiro(1), 20_000))
U_long = decay((A=2.0, lambda=1.0, C=0.2), t_long) + baseline

noise = exponential_whitening(t_long, 0.035, 0.28)
fit(decay, p0, XYData(t_long, U_long; whitening=noise))
```

The errors are about as large as with 22 readings. The drift has time for only a few independent
values in 2.5 s, and faster sampling does not change that. If the correlation is ignored, the
error of ``\lambda`` is now too small by a factor of about 40:

```@example covariance
fit(decay, p0, XYData(t_long, U_long; sigma_y=0.035))
```

If the single readings are noisy as well, as in the first example, give their error to the operator:
`exponential_whitening(t, 0.035, 0.28; sigma_y=0.018)`. For the 22 readings this is the same fit as
with the matrix.

```@example covariance
both = exponential_whitening(t, 0.035, 0.28; sigma_y=0.018)
fit(decay, p0, XYData(t, U; whitening=both))
```
