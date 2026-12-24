# Validation

## Reference problems

The test suite compares with results that were obtained independently:

- **NIST Statistical Reference Datasets**: all 27 problems of nonlinear regression, each from both starting points.
  Every fit reproduces the certified values or is reported as failed. With automatic derivatives all 54 succeed, with
  differences 53.
- **Closed solutions**: weighted lines, generalized least squares, constant rates, the mean and variance of
  Gaussian and exponential events.
- **York's data** for errors in both coordinates.
- **SciPy**: the tests of the Python package compare parameters and covariances with `curve_fit`.
- **Units**: scaling ``x``, ``y`` or parameters by factors from ``10^{-19}`` to ``10^{12}`` scales the result and changes nothing else.

Some of the formulas are also proved in Lean, for example that errors in ``x`` lead to the effective variance without a determinant. The
proofs are in the folder `proofs` of the repository.

## Do the intervals hold what they promise?

A 95 % interval must contain the true value in 95 % of all experiments. The following simulation runs when this page is built. It
repeats two experiments 1000 times each and counts. The statistical error of the numbers is 0.7 %.

```@example coverage
using ScientificFitting, Random

function coverage(model, truth, x; sigma, known, name, runs=1000)
    rng = Xoshiro(1)
    hits = map(1:runs) do _
        y = model(truth, x) .+ sigma .* randn(rng, length(x))
        result = fit(model, truth, known ? XYData(x, y; sigma_y=sigma) : XYData(x, y); bounds=(tau=(0, Inf),))
        map((:hessian, :profile)) do method
            lower, upper = confint(result, name; method)
            lower <= truth[name] <= upper
        end
    end
    return (hessian=count(first, hits) / runs, profile=count(last, hits) / runs)
end

decay(p, t) = @. p.A * exp(-t / p.tau)
t = 0.0:1.0:6.0
(errors_known = coverage(decay, (A=5.0, tau=2.0), t; sigma=0.8, known=true, name=:tau),
 errors_estimated = coverage(decay, (A=5.0, tau=2.0), t; sigma=0.8, known=false, name=:tau))
```

The noise is large here, 16 % of the amplitude, and only seven points are measured. The profile stays close to 95 % even so.
