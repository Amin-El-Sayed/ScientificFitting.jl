# ScientificFitting

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/scientificfitting-logo-dark.svg">
  <img alt="ScientificFitting" src="docs/src/assets/scientificfitting-logo.svg" width="560">
</picture>

[![CI](https://github.com/Amin-El-Sayed/ScientificFitting.jl/actions/workflows/ci.yml/badge.svg)](https://github.com/Amin-El-Sayed/ScientificFitting.jl/actions/workflows/ci.yml)
[![Documentation](https://github.com/Amin-El-Sayed/ScientificFitting.jl/actions/workflows/pages.yml/badge.svg)](https://amin-el-sayed.github.io/ScientificFitting.jl/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Fit a model to measured data and find out how well the parameters are known. For Julia and
[Python](python/README.md).

```julia
using ScientificFitting, CairoMakie

t = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
u = [5.52, 3.61, 2.39, 1.55, 1.28, 0.96, 0.71]

decay(p, t) = @. p.A * exp(-t / p.tau) + p.b
result = fit(decay, (A=5.0, tau=1.0, b=0.0), XYData(t, u; sigma_y=0.08))
```

```text
Fit converged
  A   = 5.05 ± 0.11
  tau = 2.05 ± 0.12
  b   = 0.482 ± 0.099
  chi2/ndf = 3.239/4, p = 0.52
```

```julia
confint(result, :tau)       # 95 % interval from the profile likelihood
diagnose(result)            # does the model fit?
save("decay.pdf", plot_fit(result; style=:journal, xlabel="Time", xunit="s", ylabel="Voltage", yunit="V"))
```

- **Data** with errors in y and x, covariance matrices, relative errors; counts, histograms, single events; several
  data sets with shared parameters; your own likelihood.
- **Results** with standard errors, goodness of fit, profile-likelihood intervals and regions, bands, bootstrap,
  and a check of the residuals.
- **Figures** in the size and the fonts of a journal column, a thesis, or a screen.

Least-squares problems are solved by [CurveFit.jl](https://github.com/SciML/CurveFit.jl).

## Install

```julia
using Pkg
Pkg.add(["ScientificFitting", "CairoMakie"])
```

```bash
pip install "scientificfitting[plot]"
```

The [documentation](https://amin-el-sayed.github.io/ScientificFitting.jl/) has a quickstart, complete examples,
and the statistics behind the numbers.
