# Reading a result

## In this order

1. **Did it converge?** `result` says so in the first line. If not, the numbers mean nothing.
2. **Does the curve describe the data?** Look at the plot and call `diagnose(result)`.
3. **What are the parameters?** Only now.

## What to quote

| | |
|:--|:--|
| Standard error, 68 % | `stderror(result)`, shown as `±` |
| Interval, 95 % | `confint(result, :tau)` |
| Derived quantity | variance ``\nabla g^T\,\Sigma\,\nabla g`` with `vcov(result)`, or use it as parameter of the model |
| Limit, one-sided 95 % | the upper end of `confint(result, :A; level=0.90)` |
| Goodness of fit | `result.chi2`, `result.ndf`, `result.pvalue` |

If the interval is not symmetric around the best value, quote both ends. `plot_profile(result, :tau)` shows the
reason. In a publication also state how the uncertainties of the data were obtained, and
the correlation of parameters that others will combine.

`fit_report(result)` prints everything at once.

## What `diagnose` finds

```@example diagnose
using ScientificFitting, CairoMakie

x = 0.0:0.5:7.5
y = [0.05, 0.55, 1.02, 1.44, 1.93, 2.31, 2.78, 3.10, 3.49, 3.82, 4.13, 4.42, 4.71, 4.93, 5.19, 5.42]
result = fit((p, x) -> p.a .* x .+ p.b, (a=1.0, b=0.0), XYData(x, y; sigma_y=0.15))
diagnose(result)
```

```@example diagnose
plot_fit(result)
```

``\chi^2`` alone leaves it open (p = 0.02), but the points form an arc: a line is the wrong model.

| Finding | Usual reason | What to do |
|:--|:--|:--|
| `:residuals_large` | wrong model, or uncertainties too small | Look for a pattern in the pulls. If there is none, check the uncertainties |
| `:residuals_small` | uncertainties too large, or a common error stated for each point | Put the common part into `cov_y` |
| `:residuals_ordered` | wrong shape of the model, drift | Extend the model, check the order of the measurement |
| `:outlier` | misreading, disturbance | Check the record. Never remove a point only because it lies far away |
| `:at_bound` | the data prefer a value beyond the bound | Is the bound right? Quote a limit |
| `:not_converged` | see below | |

Each check gives a false alarm in 2 % of the correct fits. No finding does not prove that the model is right.

## The fit failed

`result.message` gives the reason.

- **The data do not determine a parameter.** Two parameters have the same effect, such as `a` and `b` in
  `a * b * x`, or the data do not reach the region where the parameter matters. Hold one of them with `fixed`, or
  measure there.
- **No minimum found.** Compare the curve of the starting values with the data. In most cases they are far off.
- **The derivatives are not finite.** The model leaves its domain, as with the logarithm of a negative number.
  Set `bounds`, or fit `log(tau)`.

## Large correlations

A correlation close to ±1 is not an error. It says that the data fix a combination of two parameters better
than each of them. Often another form of the model separates them: fit the
value of a line at the center of the data instead of at zero, or the area of a peak instead of its height.
