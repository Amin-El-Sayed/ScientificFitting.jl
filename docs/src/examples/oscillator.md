# Damped oscillator

A Pohl wheel, a torsion pendulum, swings freely for one minute while its angle is recorded. We
want the decay rate ``\lambda`` and the angular frequency ``\omega``. The 300 points are a
measurement by the author. The displacement was read at a radius of 91.9 mm in steps of 1 mm, and
the standard error of a reading is not known.

With a weak friction proportional to the velocity, the angle follows

```math
\varphi(t) = A\,e^{-\lambda t}\cos(\omega t + \varphi_0) .
```

```@example oscillator
using ScientificFitting, CairoMakie, DelimitedFiles

table = readdlm("data/damped_oscillator/pohl_wheel_free_decay.csv", ','; skipstart=1)
seconds, phi = table[:, 1], table[:, 2]
t = seconds .- (first(seconds) + last(seconds)) / 2

turns = count(!=(0), diff(sign.(phi))) / 2
start = (A=1.6, lambda=0.003, omega=2pi * turns / (last(t) - first(t)), phi0=0.0)

damped(p, t) = @. p.A * exp(-p.lambda * t) * cos(p.omega * t + p.phi0)
simple = fit(damped, start, XYData(t, phi))
```

The frequency needs the best starting value. The angle changes its sign twice per period, so
counting the changes gives ``\omega`` to about 2 %. From a poor value the fit often ends with a
negative amplitude or a phase shifted by full turns, which describes the same curve.

The time is counted from the middle of the record, so ``A`` and ``\varphi_0`` belong to that moment.
This keeps the errors of ``\omega`` and ``\varphi_0`` nearly uncorrelated.

Without `sigma_y`, the size of the errors is
[estimated from the scatter](../statistics.md#Unknown-errors) around the curve. This is valid if
the model is right and the points deviate independently of each other.

```@example oscillator
plot_fit(simple; xlabel="Time", xunit="s", ylabel="Angle", yunit="rad")
```

## Waves in the pulls

The points are hidden behind the curve, so the upper panel looks like a good fit. The pulls in the
lower panel form waves, which are largest at both ends of the record.

```@example oscillator
diagnose(simple)
```

This check needs no known errors, because it only compares neighboring points. The model is
incomplete, and its standard errors cannot be used.

Deviations that grow towards both ends suggest a phase that slowly runs away. We let the frequency
change linearly, ``\omega(t) = \omega + \beta t``. The phase is the integral of the frequency, which
adds ``\beta t^2/2``.

```@example oscillator
drifting(p, t) = @. p.A * exp(-p.lambda * t) * cos(p.omega * t + p.beta * t^2 / 2 + p.phi0)
drift = fit(drifting, (; start..., beta=0.0), XYData(t, phi))
diagnose(drift)
```

The waves are gone, but the message stays, so it has another cause. The mean deviation shows what
is left.

```@example oscillator
round(sum(residuals(drift; weighted=false)) / length(phi); sigdigits=2)
```

The points lie too low by a third of a millimeter. The rest position of the wheel is rarely exactly
the zero of the scale, so the model needs an offset ``c``.

```@example oscillator
shifted(p, t) = drifting(p, t) .+ p.c
result = fit(shifted, (; start..., beta=0.0, c=0.0), XYData(t, phi))
```

```@example oscillator
diagnose(result)
```

```@example oscillator
plot_fit(result; xlabel="Time", xunit="s", ylabel="Angle", yunit="rad")
```

The pulls now scatter without a pattern, and the standard errors can be quoted. The decay rate is
almost the same as in the first fit. The phase ``\varphi_0`` has moved by more than ten of the
standard errors of the first fit.

## The reading step is not the standard error

The third column of the file contains an error for each angle, 1 mm divided by the radius.

```@example oscillator
stated = fit(shifted, (; start..., beta=0.0, c=0.0), XYData(t, phi; sigma_y=table[:, 3]))
diagnose(stated)
```

Rounding to a step ``d`` causes a standard error of
``d/\sqrt{12}``, here 0.29 mm or 0.0031 rad. The scatter of the last fit is 0.0041 rad, so there
are other small errors too. With the full step as `sigma_y`, all standard errors are
2.6 times too large.

## What the drift means

The frequency rises by ``\beta \cdot 60\,\mathrm{s} = 0.005`` rad/s during the record, only 0.15 %.
The amplitude falls at the same time, and a frequency that depends
on the amplitude describes these data almost equally well. A second record that starts with a
smaller amplitude can separate the two. If the amplitude is the cause, the frequency is higher from
the beginning.
