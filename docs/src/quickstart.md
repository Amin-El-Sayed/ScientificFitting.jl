# Quickstart

## Install

```julia
using Pkg
Pkg.add(["ScientificFitting", "CairoMakie"])
```

CairoMakie is needed only for plots. Julia 1.10 or newer is required. There is also a
[Python package](python.md).

## Fit

A capacitor discharges through a resistor. The voltage is read once per second with an uncertainty of 0.08 V. We
want the time constant ``\tau``. The voltmeter has a small offset ``b``.

```@example quick
using ScientificFitting

t = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]                 # s
u = [5.52, 3.61, 2.39, 1.55, 1.28, 0.96, 0.71]          # V

decay(p, t) = @. p.A * exp(-t / p.tau) + p.b
result = fit(decay, (A=5.0, tau=1.0, b=0.0), XYData(t, u; sigma_y=0.08))
```

- The model takes the parameters first and then all ``x`` at once, hence the `@.`.
- The second argument names the parameters and gives their starting values. A rough guess is enough.
- Each parameter comes with its standard error.
- The last line tests the fit. `chi2` is the sum of the squared deviations in units of the uncertainty, `ndf` the
  number of points minus the number of parameters. A `chi2` of this size or larger is expected in half of all
  repetitions (``p = 0.5``), so the model fits.

```@example quick
result[:tau], stderror(result)
```

## Check

```@example quick
diagnose(result)
```

Nothing stands out: neither the size of the residuals, nor their order, nor a single point.

For a nonlinear model the error can be asymmetric. `confint` gives the 95 % interval from the likelihood itself:

```@example quick
confint(result, :tau)
```

## Plot

```@example quick
using CairoMakie

figure = plot_fit(result; xlabel="Time", xunit="s", ylabel="Voltage", yunit="V")
```

The lower part shows the *pulls*, the deviations in units of the uncertainty. About two of three should lie in the
shaded range.

For a paper, choose the style and save as PDF. The file has the width of a column, 86 mm, and must not be scaled.

```julia
save("decay.pdf", plot_fit(result; style=:journal, xlabel="Time", xunit="s", ylabel="Voltage", yunit="V"))
```

## Next

- The values on the curve and its uncertainty: `result(2.5)`, `predict(result, 2.5; interval=:confidence)`.
- Counts instead of voltages, errors in ``x``, or no known errors: [Which fit?](choosing.md)
- The fit fails or looks wrong: [Reading a result](results.md)
