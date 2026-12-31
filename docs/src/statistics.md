# Statistics of a fit

What the numbers of a fit mean, and where they come from. Correlated errors, errors in ``x``, prior
knowledge and counts are on the next page, [Statistics of the data](@ref).

One example serves for everything: eight readings of a voltage ``U`` at the positions ``x``, each
with a standard uncertainty of 0.12 V, and a straight line.

```@example theory
using ScientificFitting, CairoMakie, LinearAlgebra

x = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]
U = [1.31, 2.13, 3.09, 3.90, 5.15, 5.95, 7.11, 7.86]
line(p, x) = @. p.m * x + p.b
result = fit(line, (m=1.0, b=0.0), XYData(x, U; sigma_y=0.12))
```

| Symbol | Meaning | In the code |
|:--|:--|:--|
| ``x_i, y_i, \sigma_i`` | measured points and standard uncertainties | `XYData(x, y; sigma_y)` |
| ``f(\theta, x)`` | model with parameters ``\theta`` | `model(p, x)` |
| ``\hat\theta`` | best fit | `result.params` |
| ``n``, ``k`` | number of points and of free parameters | `nobs(result)` |

## Least squares

Each reading is the true value plus an error, ``y_i = f(\theta, x_i) + \varepsilon_i``. For independent
Gaussian errors the probability of the data is a product of Gaussians. Read as a function of the
parameters it is called the likelihood ``L(\theta)``:

```math
-2\ln L(\theta) = \underbrace{\sum_{i=1}^n \left(\frac{y_i - f(\theta, x_i)}{\sigma_i}\right)^2}_{\chi^2(\theta)}
+ \sum_{i=1}^n \ln(2\pi\sigma_i^2).
```

The best fit makes the data as probable as possible. The second sum does not depend on ``\theta``, so
the best fit is the minimum of ``\chi^2``.

## Standard errors

Near its minimum ``\chi^2`` is a parabola:

```math
\chi^2(\theta) \approx \chi^2(\hat\theta) + (\theta - \hat\theta)^T\, \Sigma^{-1} (\theta - \hat\theta),
\qquad \Sigma = (J^T V^{-1} J)^{-1}, \qquad V = \mathrm{diag}(\sigma_i^2).
```

``J_{ij} = \partial f(\theta, x_i) / \partial\theta_j`` are the derivatives of the model at ``\hat\theta``, and ``\Sigma``
is the covariance matrix of the parameters, `vcov(result)`. The standard errors are the square roots of its diagonal. If the experiment were repeated,
``\hat\theta_j`` would scatter around the true value with this standard deviation. For the line, by hand
and from the package:

```@example theory
J = [x ones(8)]
sqrt.(diag(inv(J' * J / 0.12^2))), stderror(result)
```

This is exact if the model is linear in the parameters, and an approximation otherwise.
[Profile likelihood](@ref) does without it.

Slope and offset are correlated, since a steeper line needs a lower offset. A quantity ``g(\theta)``
computed from several parameters therefore needs the whole matrix. Its variance is
``\nabla g^T\, \Sigma\, \nabla g``.

## Goodness of fit

If the model is right, ``\chi^2`` is about as large as the number of degrees of freedom,
``\mathrm{ndf} = n - k``. The p-value is the probability of a ``\chi^2`` at least as large as the observed one:

```@example theory
result.chi2, result.ndf, result.pvalue
```

| p-value | Meaning |
|:--|:--|
| below about 0.01 | the model is wrong, or the uncertainties are too small |
| in between | nothing speaks against the model. It is not proved, and others may fit as well |
| above about 0.99 | the uncertainties are too large, or the readings are not independent |

Judge the p-value, not the ratio ``\chi^2/\mathrm{ndf}``. A ratio of 1.5 is harmless for 5 degrees of
freedom and excluded for 200. [`diagnose`](@ref) also checks the order of the residuals and single
points, which ``\chi^2`` does not see.

## Unknown errors

Without `sigma_y`, all points get the same unknown ``\sigma``, estimated from the scatter around the curve:

```math
s^2 = \frac{1}{n - k}\sum_i \bigl(y_i - f(\hat\theta, x_i)\bigr)^2 .
```

```@example theory
free = fit(line, (m=1.0, b=0.0), XYData(x, U))
sqrt(free.scale), stderror(free)
```

This has two consequences:

- The estimate assumes that the model is right, so ``\chi^2`` can no longer test it, and `pvalue` is `NaN`.
  [`diagnose`](@ref) still checks the order of the residuals and single points.
- The estimate is uncertain itself. Intervals use the t distribution with ``n-k`` degrees of freedom
  and become wider, here 2.45 instead of 1.96 standard errors to each side.

With `absolute_sigma=false` the given uncertainties fix only the ratios between the points, and a common
factor ``\sqrt{\chi^2/\mathrm{ndf}}`` is estimated in the same way. This is the default of `curve_fit` in SciPy. Do
not use it to repair a bad ``\chi^2``.

## Profile likelihood

For a nonlinear model the errors can be asymmetric. The profile of a parameter ``\theta_1`` is the minimum
over all others, with ``Q = -2\ln L``:

```math
Q_1(\theta_1) = \min_{\theta_2, \theta_3, \dots} Q(\theta_1, \theta_2, \theta_3, \dots).
```

The 95 % interval contains all values with ``Q_1(\theta_1) - Q(\hat\theta) < 3.84``. For 68.3 % the threshold
is 1. Both are quantiles of the ``\chi^2`` distribution with one degree of freedom. For a linear model
the result is ``\hat\theta_1 \pm 1.96\,\sigma_1`` again.

The effect is visible for the capacitor of the [Quickstart](quickstart.md) if the uncertainty is 0.12 V
instead of 0.08 V:

```@example theory
t = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
u = [5.52, 3.61, 2.39, 1.55, 1.28, 0.96, 0.71]
decay = fit((p, t) -> @.(p.A * exp(-t / p.tau) + p.b), (A=5.0, tau=2.0, b=0.0), XYData(t, u; sigma_y=0.12))
plot_profile(decay, :tau)
```

The solid curve is the profile, the dashed one the parabola. If they differ visibly, quote the two ends of
[`confint`](@ref) instead of ``\pm``. The interval does not depend on whether you fit ``\tau`` or ``1/\tau``.

## Two parameters

The region that contains *both* true values with a probability of 95 % is limited by a rise of 5.99, the
quantile for two degrees of freedom.

```@example theory
plot_profile(decay, :tau, :b)
```

A narrow, tilted region means that the data fix a combination of the two much better than each of them. More
points of the same kind do not change that. A separate measurement of one of them does.

## Confidence and prediction bands

The curve inherits the uncertainty of the parameters. At a position ``x`` its variance is

```math
\sigma_f^2(x) = \nabla_\theta f(\hat\theta, x)^T\; \Sigma\; \nabla_\theta f(\hat\theta, x).
```

- The *confidence band* ``f \pm 1.96\,\sigma_f`` contains the true curve at a given ``x`` with 95 %. Plots show
  this one. With many points it is narrow and most points lie outside, which is correct.
- The *prediction band* contains a new reading. Its variance is ``\sigma_f^2 + \sigma_y^2``.

```@example theory
predict(result, 2.25; interval=:confidence), predict(result, 2.25; interval=:prediction)
```

## Comparing models

**One model contains the other**, for example with and without an offset. If the simpler one is right,
the additional parameters lower ``-2\ln L`` by an amount that follows the ``\chi^2`` distribution, with one degree
of freedom each. A drop as large as here has a probability of only 0.9 %, so the offset is needed:

```@example theory
using Distributions

no_offset = fit((p, x) -> p.m .* x, (m=1.0,), XYData(x, U; sigma_y=0.12))
ccdf(Chisq(1), no_offset.minus2loglikelihood - result.minus2loglikelihood)
```

The test does not hold if the simpler model lies on a boundary of the other, such as a peak with height zero that
may only be positive.

**Otherwise** compare ``\mathrm{AIC} = -2\ln L + 2k`` for the *same* data. The smaller value is better. A
difference below 2 decides nothing, above 10 it is clear. For small samples with estimated errors use
`aicc`.

```@example theory
aic(result), aic(no_offset)
```

## Bootstrap

The intervals above rest on theorems for large samples or nearly linear models. The parametric bootstrap
replaces them by a simulation: take the best fit as the truth, draw new data with the stated errors, fit
them, and repeat.

```@example theory
using Random

simulated = parametric_bootstrap(decay; samples=1000, rng=Xoshiro(1))
confint(simulated), confint(decay)
```

Use it if there are few counts or if the profile looks strange. For a parameter on its bound, take the limit
from the profile instead.

## What the statistics cannot do

- Systematic errors enter only if you state them, as a covariance matrix or as a parameter with a prior.
- Outliers have full weight. Find their reason, or describe the tails in a [`CustomCost`](@ref).
- The fit finds the minimum next to the starting values. Several minima need several starts.
- All methods are frequentist. For posterior distributions use [Turing.jl](https://turinglang.org).

## Further reading

- G. Cowan, *Statistical Data Analysis*, Oxford 1998.
- R. Barlow, *Statistics*, Wiley 1989.
- S. S. Wilks, Ann. Math. Stat. 9, 60 (1938), for the thresholds.
