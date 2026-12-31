# Statistics of the data

Which quantity ``Q(\theta) = -2\ln L`` is minimized for each kind of data. Standard errors, profiles and
model comparison work for all of them as in [Statistics of a fit](@ref), where the symbols are defined.

```@example data
using ScientificFitting

x = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]
U = [1.31, 2.13, 3.09, 3.90, 5.15, 5.95, 7.11, 7.86]
line(p, x) = @. p.m * x + p.b
result = fit(line, (m=1.0, b=0.0), XYData(x, U; sigma_y=0.12))
```

## Correlated errors

A common error, such as the calibration of an instrument, moves all points together. The covariance matrix
``V`` of the data then has entries outside the diagonal, and

```math
\chi^2 = r^T V^{-1} r, \qquad r_i = y_i - f(\theta, x_i).
```

With ``V = \Lambda\Lambda^T`` the *whitened* residuals ``z = \Lambda^{-1} r`` are independent with variance
one, and the problem is an ordinary least-squares fit again. An uncertainty of 0.1 V common to all readings
adds ``0.1^2`` to every element:

```@example data
common = fit(line, (m=1.0, b=0.0), XYData(x, U; sigma_y=0.12, cov_y=fill(0.1^2, 8, 8)))
stderror(result), stderror(common)
```

The offset becomes less certain and the slope does not change, as expected for a shift of the whole line. More
readings do not reduce a common error.

For long series with a correlation length, [`exponential_whitening`](@ref) computes ``z`` without storing
``V``. Any other structure can be given as a [`WhiteningOperator`](@ref).

## Errors in x

The true positions ``\xi_i`` are unknown, and only ``x_i = \xi_i + \delta_i`` with standard uncertainty
``\sigma_{x,i}`` is measured. The ``\xi_i`` are fitted as well:

```math
Q = \sum_i \frac{(x_i - \xi_i)^2}{\sigma_{x,i}^2} + \frac{\bigl(y_i - f(\theta, \xi_i)\bigr)^2}{\sigma_{y,i}^2} .
```

Close to ``x_i`` the curve is nearly straight, ``f(\theta, \xi) \approx f(\theta, x_i) + f'_i\,(\xi - x_i)``. The
minimum over each ``\xi_i`` can then be written down:

```math
Q = \sum_i \frac{\bigl(y_i - f(\theta, x_i)\bigr)^2}{\sigma_{y,i}^2 + f_i'^2\,\sigma_{x,i}^2} .
```

An error in ``x`` acts like an additional error ``f'\sigma_x`` in ``y``. For a straight line the formula is exact
and agrees with the method of York.

- The curve must be nearly straight over ``\pm\sigma_x``.
- ``x`` must be the *reading* of a true value. If ``x`` was *set* and the true value scatters around it, the
  result is slightly biased when ``f'\sigma_x`` is larger than ``\sigma_y``.
- There is no term ``\ln(\sigma_y^2 + f'^2\sigma_x^2)``, because the ``\xi_i`` are fitted and not averaged
  over. With it the slopes would be too small, however many points there are. kafe2 adds it by default and
  gives slightly different results.

## Prior knowledge

A parameter is often known from elsewhere, say ``b = 0 \pm 0.05`` V from a measurement with the input
shorted. This is one more measurement and adds one more term:

```math
Q = \chi^2(\theta) + \left(\frac{b - 0}{0.05}\right)^2 .
```

```@example data
fit(line, (m=1.0, b=0.0), XYData(x, U; sigma_y=0.12); priors=Prior(:b, 0.0, 0.05))
```

The slope becomes more precise too, because the offset can no longer compensate for it. The number of degrees of
freedom grows by one, and the p-value now also tests whether the two measurements agree. A prior must not come
from the data that are fitted.

`bounds` are not a measurement and make no parameter more precise. A parameter that ends on its bound has no
standard error, but its profile still gives a limit.

## Counts and histograms

A number of counted events ``n_i`` follows the Poisson distribution around its expected value ``\mu_i(\theta)``:

```math
-2\ln L = 2\sum_i \bigl(\mu_i - n_i\ln\mu_i + \ln n_i!\bigr) .
```

In a histogram ``\mu_i`` is the integral of the model over the bin.

The usual replacement, least squares with ``\sigma_i = \sqrt{n_i}``, gives points that fluctuate downwards too much
weight, so the fit lies too low. It also cannot use empty bins. The Poisson likelihood has neither problem.

The role of ``\chi^2`` is taken by the *deviance*:

```math
\chi^2_P = 2\sum_i \left(\mu_i - n_i + n_i\ln\frac{n_i}{\mu_i}\right) .
```

For large counts it equals ``\sum (n_i-\mu_i)^2/\mu_i``. For ``\mu_i`` below about 5 it no longer follows the
``\chi^2`` distribution, so the p-value uses the exact mean and variance of each term.

Do not subtract a background or divide by the measuring time before the fit. The result is not Poisson distributed
any more. Both belong into the model.

## Single events

For events ``x_1, \dots, x_n`` with the normalized probability density ``f(\theta, x)``

```math
-2\ln L = -2\sum_i \ln f(\theta, x_i) .
```

The density must be normalized for every ``\theta``, otherwise the fit increases it without limit. If the number of
events matters as well, use `EventData(events; extended=true, domain=(a, b))` with the observed range. The model ``\lambda(\theta, x)`` is then the expected number per
unit of ``x``:

```math
-2\ln L = 2\int_a^b \lambda(\theta, x)\,dx - 2\sum_i \ln\lambda(\theta, x_i) .
```

There are no residuals and no ``\chi^2``. To judge the fit, make a histogram of the events and compare.

## Further reading

- D. York et al., Am. J. Phys. 72, 367 (2004), for errors in both coordinates.
- S. Baker and R. Cousins, Nucl. Instrum. Meth. 221, 437 (1984), for Poisson counts.
