# Results And Diagnostics

Fit construction is covered by [Fitting](api_fitting.md).

## Results

### Fit Result Fields

`FitResult` and `LikelihoodFitResult` use the same parameter and status field
names.

| Field | Meaning |
|---|---|
| `problem` | Validated problem for the selected multistart candidate ([Fitting](api_fitting.md)). |
| `options` | Normalized solver options. |
| `backend` | Selected backend, for example `:lsqfit`, `:optimization`, `:native_minuit`, or `:fixed`. |
| `converged` | Whether the selected solver reported convergence. |
| `iterations` | Iteration count, or `missing` when unavailable. |
| `message` | Native solver termination message. |
| `params` | Best-fit parameter vector. |
| `param_stderr` | Square roots of the `param_covariance` diagonal: local one-standard-deviation estimates. |
| `param_covariance` | Local parameter covariance matrix. |
| `param_correlation` | Correlation matrix derived from that covariance. |
| `stats` | [`ScientificFitting.FitStatistics`](@ref). |
| `diagnostics` | Numerical checks computed during result construction. |
| `solver_result` | [`FitSolverResult`](@ref) with native details and the free-to-full parameter mapping when a scalar-objective backend solved the fit (`:optimization`, `:native_minuit`); `nothing` for the least-squares path (`:lsqfit`) and when every parameter is fixed (`:fixed`). |

Only `FitResult` has `model_y`, `residuals`, `weighted_residuals`, and
`jacobian`. With a non-diagonal covariance, `weighted_residuals` are whitened
coordinates, not pointwise pulls
([Residuals And Pulls](statistics.md#Residuals-And-Pulls)).

### Predictions Without A Plotting Backend

`predict(result, x)` evaluates a Gaussian fit on new coordinates; with
`uncertainty=true` it also returns the local standard uncertainty of the
fitted mean.

```@docs
ScientificFitting.predict
```

### Fit Statistics

| Field | Meaning |
|---|---|
| `cost` | Symbol identifying the minimized cost. |
| `cost_min` | Minimized cost including parameter terms. |
| `minus2loglik_min` | Value used for likelihood-derived summaries. It is a normalized ``-2\log L`` only when the objective follows that convention. |
| `chi2` | Chi-square or deviance goodness-of-fit statistic, otherwise `NaN`. |
| `chi2_ndf` | `chi2 / ndf` when defined. |
| `ndf` | Observations plus Gaussian parameter-term dimensions (one per scalar prior, `q` per correlated constraint on `q` parameters) minus free parameters ([Degrees Of Freedom](statistics.md#Degrees-Of-Freedom)). |
| `pvalue` | Upper-tail chi-square probability when a reference distribution exists; `NaN` without observation uncertainties ([Goodness Of Fit](statistics.md#Goodness-Of-Fit)). |
| `aic`, `bic` | Information criteria; meaningful only for compatible likelihood normalizations. |

An arbitrary custom loss has no likelihood interpretation, and for
[`fit_indexed_model`](@ref) and [`fit_multi_model`](@ref) `minus2loglik_min`
equals the chi-square objective only when no normalized Gaussian parameter
terms are present; see
[Observation Likelihoods](statistics.md#Observation-Likelihoods) and
[Model Comparison With AIC And BIC](statistics.md#Model-Comparison-With-AIC-And-BIC)
before comparing AIC or BIC.

```@docs
ScientificFitting.FitResult
ScientificFitting.LikelihoodFitResult
ScientificFitting.FitStatistics
ScientificFitting.FitDiagnostics
```

## [Parameter Covariance](@id parameter-covariance-reference)

`param_covariance` is a local quadratic approximation; its failure modes are
derived in [Local Parameter Covariance](statistics.md#Local-Parameter-Covariance)
and the `scale_covariance` policy in
[Covariance Scaling](statistics.md#Covariance-Scaling).

Use [`profile_interval`](@ref) for asymmetric one-parameter intervals and
[`profile_matrix`](@ref) when several parameters may be correlated or
non-parabolic.

## Profiles And Contours

Profiles fix the displayed parameter or parameter pair and re-optimize every
remaining free parameter
([Profiles And Contours](statistics.md#Profiles-And-Contours)). The same
functions accept `FitResult` and `LikelihoodFitResult`.

Common asymptotic thresholds on the ``-2\log L`` or chi-square scale:

| Coverage | One profiled parameter | Two profiled parameters |
|---:|---:|---:|
| 68.27% | `threshold = 1.00` | `levels = [2.30]` |
| 95.45% | `threshold = 4.00` | `levels = [6.18]` |

Defaults are `1.00` for profiles and `[2.30, 6.18]` for contours.

Failed refits become `Inf` by default and are surfaced by diagnostics; a
finite objective from a refit whose remaining free parameters did not converge
also counts as a failure.
Refits inherit the original solver limits and tolerances.

| Scan control | Meaning |
|---|---|
| `values` (`profile`, `profile_interval`), `xvalues`, `yvalues` (`contour`) | Explicit finite scan coordinates; replace the automatic range. |
| `npoints` | Resolution of an automatically generated axis. |
| `nsigma` | Half-width of the automatic range in local standard errors. |
| `threshold`, `levels` | Positive delta-cost thresholds for intervals or regions. |
| `adaptive` | Refine only threshold-crossing intervals or cells. |
| `max_refinements`, `max_points` | Bound adaptive work and total scan size. |
| `on_failure` (`profile`, `contour`) | `:inf` records a failed refit; `:throw` stops immediately. `profile_interval` and `profile_matrix` always use `:inf`. |

`profile_interval` linearly interpolates threshold crossings; a side that is
not bracketed is returned as `NaN`. The search stops at failed grid points
rather than interpolating across gaps. Pass a completed `ProfileResult` to
extract its interval without additional refits. `profile_matrix` accepts
`parameters` and `parameter_names`; `profile_tolerance` and
`contour_tolerance` compare scans with local quadratic geometry.

```@docs
ScientificFitting.profile
ScientificFitting.profile_interval
ScientificFitting.contour
ScientificFitting.profile_matrix
ScientificFitting.ProfileResult
ScientificFitting.ProfileInterval
ScientificFitting.ContourResult
ScientificFitting.ProfileMatrixResult
```

## Confidence Intervals

One-parameter intervals by local curvature, profile likelihood, or parametric
bootstrap, all on the scale of `param_stderr`; the methods are derived in
[Profiles And Contours](statistics.md#Profiles-And-Contours) and
[Bootstrap Intervals](statistics.md#Bootstrap-Intervals).

| Need | Function | Return value |
|---|---|---|
| Interval for one free parameter | [`confidence_interval`](@ref) | [`ConfidenceInterval`](@ref) |
| Simulated parameter distribution | [`parametric_bootstrap`](@ref) | [`BootstrapSamples`](@ref) |

| `method` | Limits | Additional fits |
|---|---|---|
| `:hessian` | `params[i] ± z * param_stderr[i]`, `z = quantile(Normal(), (1 + level) / 2)` | none |
| `:profile` (default) | Crossings of the profiled `delta_cost` with `quantile(Chisq(1), level)` | one profile scan |
| `:bootstrap` | Empirical `(1 - level) / 2` and `(1 + level) / 2` quantiles over the bootstrap refits | `nsamples` refits |

`level` is the nominal two-sided coverage probability in (0, 1); the default
0.6827 matches the one-sigma convention of `param_stderr` and `threshold = 1`
(``z \approx 1``), and 0.9545 corresponds to two sigma. `parameter` is the 1-based index into `result.params`, or a
`Symbol` or string for likelihood fits that store `parameter_names`. The scan
controls `values`, `npoints`, `nsigma`, `adaptive`, `max_refinements`,
`max_points`, and `on_failure` apply only to `:profile`, whose threshold
follows from `level`; `nsamples` and `rng` apply only to `:bootstrap`. A
profile side the scan does not bracket is `NaN`.

`parametric_bootstrap` simulates Gaussian `FitProblem` data with `sigma_y`,
`cov_y`, or no observation uncertainty, and the counts of
[`fit_poisson_model`](@ref), [`fit_histogram_model`](@ref), and
[`fit_histogram_density`](@ref); a `LikelihoodFitProblem` can supply its own
`bootstrap_resampler`. Pass a seeded `rng` for reproducible limits.

`DomainError` signals `level` outside (0, 1) or `nsamples < 1`.
`ArgumentError` signals an index outside `1:length(result.params)`, an unknown
name or a name lookup without stored names, a fixed parameter, an unknown
`method`, a keyword the selected method does not use, a non-finite
`param_stderr[i]` for `:hessian`, and a problem the bootstrap cannot simulate:
x uncertainties, error components, a `WhiteningOperator`, parameter priors or
constraints, or an objective without a resampler. `parametric_bootstrap`
raises `ErrorException` once more than 10% of the refits fail;
`confidence_interval` with `method=:bootstrap` raises it for any failed
refit, because percentiles over the surviving refits would be
selection-biased.

```@docs
ScientificFitting.confidence_interval
ScientificFitting.ConfidenceInterval
ScientificFitting.parametric_bootstrap
ScientificFitting.BootstrapSamples
```

## Diagnostics And Reports

| Need | Function | Return value |
|---|---|---|
| Programmatic findings | [`diagnose`](@ref) | [`ScientificFitting.DiagnosticReport`](@ref) |
| Full diagnostic text | [`diagnose_text`](@ref) | `String` |
| Short action list | [`diagnostic_dashboard`](@ref) | [`ScientificFitting.DiagnosticDashboard`](@ref) |
| Dashboard text | [`diagnostic_dashboard_text`](@ref) | `String` |
| Structured fit report | [`fit_report`](@ref) | [`ScientificFitting.FitReport`](@ref) |
| Console or notebook report | [`report_text`](@ref) | `String` |

Text output renders `:stop` as `critical - fix before use`; `:ok` is not proof
that the physical model is true.

`max_actions=0` suppresses the deduplicated action list without removing any
findings.
`fit_report(...; errors=:profile)` replaces local symmetric display errors with
profile intervals, performs the additional fits, and leaves unbracketed sides
as `NaN`. Its `profile_threshold`, `profile_npoints`, and `profile_nsigma`
keywords control those scans. `report_text(...; sigdigits=6)` controls
numerical formatting only.

```@docs
ScientificFitting.DiagnosticFinding
ScientificFitting.DiagnosticReport
ScientificFitting.DiagnosticDashboard
ScientificFitting.diagnose
ScientificFitting.diagnose_text
ScientificFitting.diagnostic_dashboard
ScientificFitting.diagnostic_dashboard_text
ScientificFitting.ParameterEstimate
ScientificFitting.FitReport
ScientificFitting.fit_report
ScientificFitting.report_text
```
