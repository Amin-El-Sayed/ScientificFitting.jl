# Reading a result

1. **Did it converge?** The first line of `result` says so. If not, the numbers mean nothing.
2. **Does the curve describe the data?** Look at the plot and call `diagnose(result)`.
3. **What are the parameters?** Only now.

## What to quote

| | |
|:--|:--|
| Standard error, 68 % | `stderror(result)`, shown as `±` |
| Interval, 95 % | `confint(result, :tau)`. Quote both ends if it is not symmetric |
| Limit, one-sided 95 % | the upper end of `confint(result, :A; level=0.90)`, which leaves 5 % on each side |
| Goodness of fit | `result.chi2`, `result.ndf`, `result.pvalue` |
| Everything | `fit_report(result)` |

In a publication also state how the uncertainties of the data were obtained, and
the correlations, from `vcov(result)`, of parameters that others will combine.

For a quantity computed from several parameters, the errors of the parameters are not enough, because the parameters are
correlated. The simplest way is to make the quantity a parameter of the model, as in
[Photoelectric effect](examples/photoelectric.md#The-threshold-frequency).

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

The points form an arc, so a line is the wrong model.

| Message | Usual reason | What to do |
|:--|:--|:--|
| chi2/ndf is too large | wrong model, or uncertainties too small | Look for a pattern in the pulls. If there is none, check the uncertainties |
| chi2/ndf is too small | uncertainties too large, or a common error stated for each point | Check the uncertainties. Put a common part into `cov_y` |
| neighboring points deviate in the same direction | wrong shape of the model, drift | Extend the model, check the order of the measurement |
| a point lies too far from the fit | misreading, disturbance | Check the record. Never remove a point only because it lies far away |
| a parameter rests on its bound | the data prefer a value beyond the bound | Is the bound right? Quote a limit |

Each check gives a false alarm in 2 % of the correct fits. In programs use the codes in `diagnose(result).problems`, see [`diagnose`](@ref).

## The fit failed

`result.message` gives the reason.

| Reason | What to do |
|:--|:--|
| No minimum found | Plot the model with the starting values over the data. In most cases they are far off |
| The data do not determine a parameter | Two parameters do the same, such as `a` and `b` in `a * b * x`, or the data do not reach the region where one matters. Hold one with `fixed`, or measure there |
| The derivatives are not finite | The model leaves its domain, such as the logarithm of a negative number. Set `bounds` |

## Large correlations

A correlation close to ±1 is not an error. The data fix a combination of two parameters better than each
of them. Often another form of the model separates them: the value of a line at the center of the data instead of at
zero, or the area of a peak instead of its height.
