# Migration

## From SciPy, lmfit, iminuit, LsqFit

| There | Here |
|:--|:--|
| **SciPy** `curve_fit(f, x, y, p0, sigma)` | `fit(f, p0, XYData(x, y; sigma_y=sigma, absolute_sigma=false))` |
| `absolute_sigma=True` | the default |
| `sigma` as a matrix | `cov_y` |
| `pcov`, `np.sqrt(np.diag(pcov))` | `vcov(result)`, `stderror(result)` |
| `scipy.odr` with `sx`, `sy` | `sigma_x`, `sigma_y`. Its errors are always scaled: `absolute_sigma=false` |
| **lmfit** `vary=False`, `min`, `max` | `fixed`, `bounds` |
| `conf_interval` | `confint(result)` |
| `fit_report` | `fit_report(result)` |
| **iminuit** `LeastSquares`, `ExtendedBinnedNLL`, `UnbinnedNLL` | `XYData`, `HistogramData`, `EventData` |
| your own cost function | `CustomCost(cost; nobs)`, on the scale ``-2\ln L`` |
| `hesse`, `minos` | `stderror(result)`, `confint(result; level=0.683)` |
| `NormalConstraint` | `Prior` |
| **LsqFit** `curve_fit(f, x, y, wt, p0)` | `fit(f, p0, XYData(x, y; sigma_y=1 ./ sqrt.(wt)))` |
| `f(x, p)` | `f(p, x)` |

SciPy and lmfit scale the standard errors by ``\sqrt{\chi^2/\mathrm{ndf}}`` unless told otherwise. This package takes given
uncertainties as they are.

## From version 0.3

Version 0.5 has a new interface. The model is called as `f(p, x)`, as in CurveFit.jl and the SciML packages, and there
is one function `fit` for all kinds of data.

| 0.3 | 0.5 |
|:--|:--|
| `fit_model(f, x, y; p0, sigma_y)` | `fit(f, p0, XYData(x, y; sigma_y))` |
| `p[1]`, `param_names=["A"]` | `p0 = (A=1.0,)`, then `p.A` |
| `fit_poisson_model` | `CountData` |
| `fit_histogram_model`, `fit_histogram_density` | `HistogramData` |
| `fit_unbinned_model`, `fit_extended_unbinned_model` | `EventData`, `EventData(...; extended=true)` |
| `fit_custom` | `CustomCost` |
| `fit_multi_model`, `fit_indexed_model` | `fit([f, g], p0, [data1, data2])` |
| `scale_covariance=:always` | `XYData(...; absolute_sigma=false)` |
| `FixedParameter`, `ParameterPrior`, `ParameterConstraint` | `fixed=(:b,)`, `priors=Prior(...)` |
| `result.params`, `.param_stderr`, `.param_covariance` | `result.params`, `stderror(result)`, `vcov(result)` |
| `profile_interval(result, i)` | `confint(result, :A)`, now at 95 % |
| `contour`, `profile_matrix` | `profile(result, :A, :tau)`, `plot_profile(result)` |
| `diagnose_text`, `diagnostic_dashboard`, `report_text` | `diagnose(result)`, `fit_report(result)` |
| `fitplot`, `plot_residuals`, `FitPlotStyle` | `plot_fit(result; style)` |

**Different numbers.** With errors in `x` the logarithm of the variance is no longer part of the cost, see
[Errors in x](@ref). Before, the slopes of lines came out slightly too small. Intervals and bands are at 95 % by default instead of 68 %.

**No longer available:** nonlinear constraints between parameters (write the model with fewer
parameters instead), the choice of the minimizer, `fit_distribution` (use `EventData`), `inplace=true`, named error
components (add their matrices in `cov_y`), and `fit_likelihood_model` (use `CustomCost`).
