# Reference

```@docs
ScientificFitting
```

## Fitting

```@docs
fit
FitProblem
solve
FitResult
Prior
objective
```

## Data

```@docs
XYData
CountData
HistogramData
EventData
CustomCost
WhiteningOperator
exponential_whitening
```

## Results

```@docs
confint
profile
predict
parametric_bootstrap
diagnose
fit_report
residuals
fitted
```

## Statistics

```@docs
nobs
dof
aicc
bic
```

`coef`, `vcov`, `stderror`, `loglikelihood`, `dof_residual` and `aic` have the meaning defined in StatsAPI.jl.

## Plots

```@docs
plot_fit
plot_fit!
plot_profile
plot_theme
OKABE_ITO
```
