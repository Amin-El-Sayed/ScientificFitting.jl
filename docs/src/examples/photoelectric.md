# Photoelectric effect

Light of frequency ``\nu`` releases electrons from a metal if the photon energy ``h\nu`` exceeds
the work function ``\Phi``. The voltage ``U`` that just stops the fastest electrons follows
``e\,U = h\nu - \Phi``. We want ``h`` and ``\Phi`` from voltage readings at 18 frequencies. The data are
made up for this example.

Below the threshold there are no electrons, and the eight readings there show only the
zero of the instrument. We describe the zero by a line ``m\nu + b``, because it may drift during
the scan, and assume that it continues above the threshold.

```@example photo
using ScientificFitting, CairoMakie

nu_dark = [0.350, 0.380, 0.410, 0.440, 0.470, 0.495, 0.515, 0.532]      # PHz
U_dark = [0.0312, -0.0434, 0.01855, 0.0594, -0.02685, 0.04495, -0.0057, 0.05784]      # V
dark = XYData(nu_dark, U_dark;
    sigma_y=[0.038, 0.040, 0.041, 0.043, 0.045, 0.047, 0.050, 0.052],
    sigma_x=[0.0045, 0.0042, 0.0040, 0.0038, 0.0036, 0.0034, 0.0032, 0.0030])

nu_light = [0.565, 0.590, 0.620, 0.655, 0.690, 0.730, 0.775, 0.825, 0.880, 0.940]
U_light = [0.12324, 0.13123, 0.34230, 0.52185, 0.57404, 0.85602, 0.94333, 1.23891, 1.35237, 1.70871]
light = XYData(nu_light, U_light;
    sigma_y=[0.048, 0.050, 0.052, 0.054, 0.057, 0.060, 0.064, 0.068, 0.073, 0.080],
    sigma_x=[0.0029, 0.0028, 0.0027, 0.0026, 0.0025, 0.0025, 0.0024, 0.0024, 0.0023, 0.0023])

zero_line(p, nu) = @. p.m * nu + p.b
emission(p, nu) = @. p.h * nu - p.Phi + p.m * nu + p.b
result = fit([zero_line, emission], (h=4.0, Phi=2.0, m=0.0, b=0.0), [dark, light])
```

With ``\nu`` in PHz (1000 THz) and energies in eV, ``h`` has the unit eV fs. Both data sets are
fitted together and share ``m`` and ``b``, so the error of the zero is contained in the
errors of ``h`` and ``\Phi``.

```@example photo
plot_fit(result; labels=["Below threshold", "Emission"],
    xlabel="Frequency", xunit="PHz", ylabel="Voltage", yunit="V")
```

The 95 % interval of ``h`` in J s:

```@example photo
confint(result, :h) .* 1.602176634e-34
```

It contains the exact value ``6.626 \cdot 10^{-34}`` J s.

## The threshold frequency

The threshold is ``\nu_0 = \Phi / h``. The errors of ``\Phi`` and ``h`` are strongly correlated,
because a steeper line through the same points reaches a lower voltage at ``\nu = 0``, which is
``-\Phi/e``:

```@example photo
plot_profile(result, :h, :Phi; labels=(h="h (eV fs)", Phi="Φ (eV)"))
```

Combining the two errors as if they were independent would make the error of ``\nu_0`` five times
too large. The simplest way to the right error is to make ``\nu_0`` a parameter of the model, with
``\Phi = h\nu_0``:

```@example photo
from_threshold(p, nu) = @. p.h * (nu - p.nu0) + p.m * nu + p.b
fit([zero_line, from_threshold], (h=4.0, nu0=0.55, m=0.0, b=0.0), [dark, light])
```

This is the same fit with the same `chi2`, written in other parameters.

## The work function with the exact ``h``

Since 2019 the values of ``h`` and ``e`` are exact by definition. If the work function is the goal,
hold ``h`` at this value:

```@example photo
h = 6.62607015e-34 / 1.602176634e-34      # eV fs
fit([zero_line, emission], (h=h, Phi=2.0, m=0.0, b=0.0), [dark, light]; fixed=(:h,))
```

The error of ``\Phi`` drops to about a quarter. Do the fit with free ``h`` first. If its interval clearly misses
the exact value, check the frequency and voltage scales, because an error there also shifts ``\Phi``.

## What a real photocell adds

This page takes both electrodes to have the same work function. In a real cell the contact
potential between them shifts all stopping voltages. The line then gives the work function of the
anode, which collects the electrons, and ``\nu_0`` is no longer the frequency at which emission begins.
The slope ``h`` is not affected.

Decide which points lie below the threshold before the fit, for example from the photocurrent.
Sorting them by how well they match one of the lines would bias ``\Phi``.
