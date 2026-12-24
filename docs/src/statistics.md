# Statistics

What the numbers of a fit mean, and where they come from. One data set serves as the example:
eight readings of a voltage ``U`` at the positions ``x``, each with a standard uncertainty of
0.12 V. A straight line describes them.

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
| ``V`` | covariance matrix of the data | `cov_y` |
| ``J_{ij} = \partial f(\theta, x_i) / \partial\theta_j`` | derivatives of the model at ``\hat\theta`` | |
| ``\Sigma`` | covariance matrix of the parameters | `vcov(result)` |
| ``Q(\theta)`` | the quantity that is minimized, ``-2\ln L`` up to a constant | `objective(problem)` |

## Least squares

Every reading is the true value plus an error, ``y_i = f(\theta, x_i) + \varepsilon_i``. If the
errors are independent and Gaussian, the probability of the data is a product of Gaussians. It
is called the likelihood ``L(\theta)`` when it is read as a function of the parameters:

```math
-2\ln L(\theta) = \underbrace{\sum_{i=1}^n \left(\frac{y_i - f(\theta, x_i)}{\sigma_i}\right)^2}_{\chi^2(\theta)}
+ \sum_{i=1}^n \ln(2\pi\sigma_i^2).
```

The best fit makes the data as probable as possible. The second sum does not depend on
``\theta``, so this is the minimum of ``\chi^2``: least squares follows from Gaussian errors.
Each term is the square of a *pull*, the deviation in units of its own uncertainty.

Near the minimum the model is nearly linear in ``\theta``, and ``\chi^2`` is a parabola:

```math
\chi^2(\theta) \approx \chi^2(\hat\theta) + (\theta - \hat\theta)^T\, \Sigma^{-1} (\theta - \hat\theta),
\qquad \Sigma = (J^T V^{-1} J)^{-1}, \qquad V = \mathrm{diag}(\sigma_i^2).
```

``\Sigma`` is the covariance matrix of the parameters. The standard errors are the square roots of its
diagonal: if the experiment were repeated, ``\hat\theta_j`` would scatter around the true
value with this standard deviation. For a line the matrix is known by hand:

```@example theory
J = [x ones(8)]
sqrt.(diag(inv(J' * J / 0.12^2)))
```

```@example theory
stderror(result)
```

The relation is exact for models linear in the parameters. For all others it is an
approximation, and [Profile likelihood](@ref) replaces it.

Slope and offset are not independent, since a steeper line needs a lower offset. If you
compute something from several parameters, use the whole matrix: the variance of
``g(\theta)`` is ``\nabla g^T\, \Sigma\, \nabla g``.

```@example theory
vcov(result)
```

## Goodness of fit

If the model is right, each pull is about ±1 and ``\chi^2`` is about its number of degrees of
freedom ``\mathrm{ndf} = n - k``: every free parameter lets the curve follow one point.
The distribution of ``\chi^2`` is known, and the p-value is the probability of a ``\chi^2`` at least
as large as the observed one.

```@example theory
result.chi2, result.ndf, result.pvalue
```

A p-value of 0.42 is ordinary. Below about 0.01 the model is wrong or the uncertainties are too
small. Above 0.99 the uncertainties are too large, or the readings are not independent. The
ratio ``\chi^2/\mathrm{ndf}`` alone is hard to judge, because its natural scatter
``\sqrt{2/\mathrm{ndf}}`` depends on the number of points: 1.5 is harmless for 5 degrees of
freedom and excluded for 200.

A p-value is not the probability that the model is right, and a good one does not exclude
that another model fits as well. [`diagnose`](@ref) also checks the order of the residuals and
single points, which ``\chi^2`` does not see.

## Unknown errors

Without `sigma_y` the scatter around the curve has to tell how large the errors are. All points
get the same unknown ``\sigma``, estimated as

```math
s^2 = \frac{1}{n - k}\sum_i \bigl(y_i - f(\hat\theta, x_i)\bigr)^2 .
```

```@example theory
free = fit(line, (m=1.0, b=0.0), XYData(x, U))
sqrt(free.scale), stderror(free)
```

This has a price. The estimate assumes that the model is right, so ``\chi^2`` can no longer
test it, and `pvalue` is `NaN`. The estimate is itself uncertain, so intervals use the
t distribution with ``n-k`` degrees of freedom; for 6 degrees of freedom the 95 % interval is 2.45
instead of 1.96 standard errors wide on each side.

With `absolute_sigma=false` the given uncertainties fix only the ratios, and a common factor
``\sqrt{\chi^2/\mathrm{ndf}}`` is estimated in the same way. Use it if you know that some points
are twice as precise as others but not how precise. It is the default of `curve_fit` in SciPy.
Do not use it to repair a bad ``\chi^2``.

## Correlated errors

A common error, such as the calibration of an instrument, moves all points together. The data then have
a covariance matrix ``V`` with entries outside the diagonal, and

```math
\chi^2 = r^T V^{-1} r, \qquad r_i = y_i - f(\theta, x_i).
```

With ``V = \Lambda\Lambda^T`` the *whitened* residuals ``z = \Lambda^{-1} r`` are independent with variance
one, and the problem is an ordinary least-squares fit again. This is how it is computed.
An uncertainty of 0.1 V common to all readings adds ``0.1^2`` to every element:

```@example theory
common = fit(line, (m=1.0, b=0.0), XYData(x, U; sigma_y=0.12, cov_y=fill(0.1^2, 8, 8)))
stderror(result), stderror(common)
```

The offset becomes less certain and the slope does not change, as expected for a shift of the whole line.
Correlated points contain less information about the shift than their number suggests, and averaging does not
reduce it.

If ``V`` is large and has structure, a [`WhiteningOperator`](@ref) computes ``z`` without
storing the matrix; [`exponential_whitening`](@ref) does so for noise with a correlation length.

## Errors in x

Let the true positions be ``\xi_i``, and the measured ones ``x_i = \xi_i + \delta_i`` with standard
uncertainty ``\sigma_{x,i}``. The ``\xi_i`` are unknown and are fitted as well:

```math
Q = \sum_i \frac{(x_i - \xi_i)^2}{\sigma_{x,i}^2} + \frac{\bigl(y_i - f(\theta, \xi_i)\bigr)^2}{\sigma_{y,i}^2} .
```

Close to ``x_i`` the curve is nearly straight, ``f(\theta, \xi) \approx f(\theta, x_i) + f'_i\,(\xi - x_i)``. The minimum over
each ``\xi_i`` can then be written down:

```math
Q = \sum_i \frac{\bigl(y_i - f(\theta, x_i)\bigr)^2}{\sigma_{y,i}^2 + f_i'^2\,\sigma_{x,i}^2} .
```

An error in ``x`` thus acts like an additional error ``f'\sigma_x`` in ``y``. The denominator is the
*effective variance*. It depends on the parameters through the slope and is updated during the fit. For a
straight line the formula is exact and agrees with the method of York.

A Gaussian with this variance would also contain the term ``\ln(\sigma_y^2 + f'^2\sigma_x^2)``. The derivation
shows that it does not belong here: the ``\xi_i`` were fitted, not averaged over. Adding it favors small
slopes, and this bias does not decrease with more data. Programs that add it (kafe2 by
default) therefore give slightly different results.

The approximation needs a curve that is nearly straight over ``\pm\sigma_x``. It also takes ``x`` as the *reading* of
a true value. If ``x`` was *set* and the true value scatters around it, the result is slightly biased when
``f'\sigma_x`` is larger than ``\sigma_y``.

## Prior knowledge

A parameter is often known from elsewhere, say ``b = 0 \pm 0.05`` V from a measurement with the input
shorted. Such a value is one more measurement and adds one more term to the sum:

```math
Q = \chi^2(\theta) + \left(\frac{b - 0}{0.05}\right)^2 .
```

```@example theory
constrained = fit(line, (m=1.0, b=0.0), XYData(x, U; sigma_y=0.12); priors=Prior(:b, 0.0, 0.05))
```

The slope becomes more precise, because the offset can no longer compensate for it. The number of degrees of
freedom grows by one, and the p-value now also tests whether the two measurements agree. The
data must not have been used for the prior already.

A parameter known exactly is held with `fixed`. Limits such as ``\tau > 0`` are set with
`bounds`. A bound is not a measurement and does not make a parameter more precise. If the
fit ends on a bound, the parabola says nothing about that parameter, so it has no standard error.
The profile still gives an upper or a lower limit.

## Profile likelihood

For nonlinear models ``-2\ln L`` is not a parabola, and a symmetric ``\pm`` is misleading. The
profile of a parameter ``\theta_1`` is the minimum over all others:

```math
Q_1(\theta_1) = \min_{\theta_2, \theta_3, \dots} Q(\theta_1, \theta_2, \theta_3, \dots).
```

The interval at 95 % contains all values with ``Q_1(\theta_1) - Q(\hat\theta) < 3.84``, at 68.3 % the
threshold is 1. These are quantiles of the ``\chi^2`` distribution with one degree of freedom (Wilks' theorem). For a linear
model this is exactly ``\hat\theta_1 \pm 1.96\,\sigma_1``. In general it needs only that the parameters
can be transformed so that the likelihood becomes Gaussian, which holds much better than the parabola, and it does
not depend on whether you fit ``\tau`` or ``1/\tau``.

The others must be refitted. If they were left at their best values, the rise would be too steep
wherever parameters are correlated, and the interval too short:

```@example theory
Q = objective(FitProblem(line, (m=1.0, b=0.0), XYData(x, U; sigma_y=0.12)))
m, b = result.params
shifted = m + stderror(result)[1]
rise = profile(result, :m; level=0.683)
Q((m=shifted, b=b)) - Q((m=m, b=b)), rise.threshold
```

An example with a visible effect is an exponential decay with a background:

```@example theory
t = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
u = [5.52, 3.61, 2.39, 1.55, 1.28, 0.96, 0.71]
decay = fit((p, t) -> @.(p.A * exp(-t / p.tau) + p.b), (A=5.0, tau=2.0, b=0.0), XYData(t, u; sigma_y=0.12))
plot_profile(decay, :tau)
```

Quote ``\hat\tau`` with the two ends of [`confint`](@ref) if the solid and the dashed curve differ visibly.

For estimated errors ([Unknown errors](@ref)) ``Q`` is divided by ``s^2`` and the threshold is that of
the F distribution.

## Two parameters

The region that contains *both* true values with probability 95 % is limited by a rise of 5.99,
the quantile for two degrees of freedom. The rise of 1 that gives 68.3 % for one parameter gives only 39 % for two.

```@example theory
plot_profile(decay, :tau, :b)
```

A narrow, tilted region means that the data fix a combination of the two much better than each of them.
More points of the same kind do not change the shape. An additional measurement of one of them, used as a prior, does.

## Confidence and prediction bands

The fitted curve inherits the uncertainty of the parameters. At a position ``x`` its variance is

```math
\sigma_f^2(x) = \nabla_\theta f(\hat\theta, x)^T\; \Sigma\; \nabla_\theta f(\hat\theta, x).
```

``f \pm 1.96\,\sigma_f`` is the 95 % *confidence band*, which contains the true curve at each given ``x`` with this
probability. A new reading also has its own error; it lies in the wider *prediction band* with
``\sigma_f^2 + \sigma_y^2``.

```@example theory
predict(result, 2.25; interval=:confidence), predict(result, 2.25; interval=:prediction)
```

Plots show the confidence band. With many points it is much narrower than the scatter of the
points, and most of them lie outside. That is correct.

## Counts and histograms

A number of counted events ``n_i`` follows the Poisson distribution around its expected value ``\mu_i(\theta)``:

```math
-2\ln L = 2\sum_i \bigl(\mu_i - n_i\ln\mu_i + \ln n_i!\bigr) .
```

Least squares with ``\sigma_i = \sqrt{n_i}`` is the usual replacement. It gives points that fluctuate downwards
too much weight, so the fit lies too low, and it cannot use empty bins. [`CountData`](@ref) and
[`HistogramData`](@ref) use the Poisson likelihood, which has neither problem.

The role of ``\chi^2`` is taken by the *deviance*, twice the logarithm of the likelihood ratio between a curve through every point and the fit:

```math
\chi^2_P = 2\sum_i \left(\mu_i - n_i + n_i\ln\frac{n_i}{\mu_i}\right) .
```

For large counts it equals ``\sum (n_i-\mu_i)^2/\mu_i``. For ``\mu_i`` below about 5 it no longer follows the
``\chi^2`` distribution. The p-value therefore uses the exact mean and variance of each term.

In a histogram, ``\mu_i`` is the integral of the model over the bin. The model is the expected number of events
per unit of ``x``, and it can bend within a bin.

Do not subtract a background or divide by the measuring time before the fit: the result is
not Poisson distributed any more. Both belong into the model.

## Single events

If the individual values are known, a histogram is not necessary. For events ``x_1, \dots, x_n`` with
the normalized probability density ``f(\theta, x)``

```math
-2\ln L = -2\sum_i \ln f(\theta, x_i) .
```

The density must be normalized for every ``\theta``, otherwise the fit increases it without limit. If the
number of events is of interest as well, the model ``\lambda(\theta, x)`` is the expected number
per unit of ``x``, and the expected total over the observed range is added:

```math
-2\ln L = 2\int_a^b \lambda(\theta, x)\,dx - 2\sum_i \ln\lambda(\theta, x_i) .
```

This is the limit of a histogram with infinitely many bins. There are no residuals and no
``\chi^2``. To judge the fit, make a histogram of the events and compare.

## Comparing models

*One model contains the other*, for example with and without an offset. The simpler one never has the smaller ``\chi^2``. If it
is right, the difference follows the ``\chi^2`` distribution with as many degrees of freedom as there are
additional parameters.

```@example theory
using Distributions

no_offset = fit((p, x) -> p.m .* x, (m=1.0,), XYData(x, U; sigma_y=0.12))
ccdf(Chisq(1), no_offset.chi2 - result.chi2)
```

The offset is needed. This test requires that the simpler model does not lie on a boundary of the other, such as a peak with height
zero that may only be positive; there the p-value is too large.

*In all other cases* compare the Akaike criterion ``\mathrm{AIC} = -2\ln L + 2k`` for the *same* data. The smaller value is better, and
the size of the number itself means nothing. A difference below 2 decides nothing, above 10 it is
clear. `bic` charges ``\ln n`` instead of 2 per parameter. With estimated errors use `aicc`, which corrects for small samples.

```@example theory
aic(result), aic(no_offset)
```

## Bootstrap

All intervals above rest on theorems for large samples or nearly linear models. The parametric bootstrap
replaces them by a simulation: take the best fit as the truth, draw new data with the stated errors, fit them, and
repeat. The scatter of the results shows how well the procedure works for your experiment.

```@example theory
using Random

simulated = parametric_bootstrap(decay; samples=1000, rng=Xoshiro(1))
confint(simulated), confint(decay)
```

It assumes, like everything else on this page, that the model and the stated errors are right.
Use it if the profile looks strange, if there are few counts, or as a check that costs a minute. A
limit for a parameter on its bound should be taken from the profile.

## Limits

- All methods are frequentist. For posterior distributions use
  [Turing.jl](https://turinglang.org).
- The fit finds the minimum next to the starting values. Several minima need several starts.
- Outliers have full weight. Find the reason for them, or describe the tails of the distribution in a
  [`CustomCost`](@ref).
- Systematic errors enter only if you state them, as a covariance matrix or as an additional parameter with a prior.

## Further reading

- G. Cowan, *Statistical Data Analysis*, Oxford 1998.
- R. Barlow, *Statistics*, Wiley 1989.
- D. York et al., Am. J. Phys. 72, 367 (2004), for errors in both coordinates.
- S. Baker and R. Cousins, Nucl. Instrum. Meth. 221, 437 (1984), for Poisson counts.
- S. S. Wilks, Ann. Math. Stat. 9, 60 (1938), for the thresholds.
