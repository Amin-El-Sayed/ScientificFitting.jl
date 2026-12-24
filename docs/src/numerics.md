# Numerics

How the minimum is found, and how the package decides that it is one.

## Cost and derivatives

Every fit minimizes one number, ``Q(\theta) = -2\ln L`` up to a constant: the sum of the contributions of all data
sets and priors. Derivatives come from [ForwardDiff.jl](https://juliadiff.org/ForwardDiff.jl/stable/) and are exact to
rounding. With `AutoFiniteDiff()`, and always in Python, they are central differences. The step is chosen
relative to the standard error of the parameter, so it does not matter whether a parameter is
``10^{-19}`` or ``10^{19}``.

All internal quantities are scaled in this way, by the standard error that each parameter would have alone. The result
does not depend on units.

## Minimization

- **Sums of squares** go to [CurveFit.jl](https://docs.sciml.ai/CurveFit/stable/) with a trust-region method. If the
  result is not a minimum, Newton's method continues from there, and at last a Levenberg-Marquardt method starts again. Poisson counts belong here, since their deviance is a sum of squares
  as well.
- **Everything else**, that is, single events, relative errors and custom costs, is minimized by Newton's method with adaptive damping.
  It also finishes fits that end on a bound.
- **Errors in x** change the weights with the slope. A fit without them supplies the starting values, then the complete
  ``Q`` is minimized, including the derivatives of the weights.
- **Correlated errors** are removed by a triangular solve with the Cholesky factor of ``V``. The inverse is never formed.

## When is a fit successful?

The message of a minimizer that it has converged only says that it stopped. Here the end point is examined
independently. With the gradient ``g`` and the curvature matrix ``H`` of ``Q`` at this point, the distance to the minimum of the local
parabola, in units of the standard errors, is

```math
d = \sqrt{\tfrac12\, g^T H^{-1} g}.
```

`Success` requires that

1. ``d < 10^{-3}``, so the parameters are accurate to a thousandth of their error;
2. ``H`` is positive definite in all free directions, so no combination of parameters is undetermined;
3. ``Q`` rises by about one if a parameter moves by its standard error, which excludes saddle points and runaway
   parameters.

Otherwise the fit is reported as failed, with the reason, and gives no uncertainties.

The covariance matrix is ``2H^{-1}``. For Gaussian errors ``H = 2J^TV^{-1}J``, the expected curvature, as in all regression programs. For
counts, events and custom costs it is the matrix of second derivatives, as in Minuit.

## Profiles and regions

For an interval, one parameter is held and the others are refitted. The square root of the rise of
``Q`` is a straight line for a linear model, so a secant search on it finds each end after a few refits. Regions are searched in the same way
in slices: for values of the first parameter between the ends of its own interval, the range of the second. This also
follows a region that is bent or has no limit on one side.

## Integrals over bins

The model is integrated over each bin with 10-point Gauss-Legendre quadrature. After the fit the grid is
halved. If the result changes, the fit is repeated on the finer grid. A peak that is much narrower than a bin and
was missed at the start can still escape; the starting width should not be far too small.

## Speed

A fit with few parameters takes a fraction of a millisecond. The first fit with a new model function takes about 0.1 s for
compilation. A dense covariance matrix costs ``O(n^2)`` memory and one factorization of ``O(n^3)``, so above ten thousand
points a [`WhiteningOperator`](@ref) is needed.

For models that take seconds per call, the number of calls matters. A fit of three parameters needs about 50 calls with automatic derivatives and
130 with differences.
