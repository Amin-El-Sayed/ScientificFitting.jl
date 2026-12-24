# ScientificFitting.jl

Fit a model to measured data and find out how well the parameters are known.

```@example home
using ScientificFitting, CairoMakie

x = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]
U = [1.31, 2.13, 3.09, 3.90, 5.15, 5.95, 7.11, 7.86]

result = fit((p, x) -> p.m .* x .+ p.b, (m=1.0, b=0.0), XYData(x, U; sigma_y=0.12))
```

```@example home
plot_fit(result; xlabel="Position", xunit="mm", ylabel="Voltage", yunit="V")
```

**The data** may have errors in ``y`` and in ``x``, a covariance matrix, or errors relative to the
model. They may be counts, histograms, or single events. Several data sets can share parameters.

**The result** has standard errors, a goodness-of-fit test, intervals from the profile likelihood,
confidence regions, prediction bands, and a check of the residuals.

**The figures** have the size and the fonts of a journal column, a thesis, or a screen.

The same functions exist [in Python](python.md).

## Where to go

- [Quickstart](quickstart.md): from the installation to a finished figure.
- [Which fit?](choosing.md): how to describe your data.
- [Reading a result](results.md): what the numbers say and what to do about a bad fit.
- [Statistics](statistics.md): the theory, derived once with one example.
- Examples: complete analyses, from [errors in both coordinates](examples/xy_errors.md) to a
  [mass spectrum](examples/mass_spectrum.md).

## Place in the ecosystem

[CurveFit.jl](https://docs.sciml.ai/CurveFit/stable/) of the SciML organization solves the
least-squares problems. ScientificFitting adds the description of the measurement and the statistics. For an
unweighted fit without questions about uncertainties, CurveFit.jl alone is enough.
[About](about.md) lists other packages and what this one does not do.
