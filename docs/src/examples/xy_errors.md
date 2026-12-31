# Errors in x and y

A voltage sensor is calibrated on a linear stage. Position and voltage are both measured with
limited resolution, 0.050 mm and 0.033 V. We want the sensitivity ``m`` and the offset ``b`` of
``U = m x + b``.

```@example xy
using ScientificFitting, CairoMakie

x = [0.2240, 0.3698, 0.6835, 0.8413, 0.9811, 1.2948, 1.4586, 1.7364, 1.8641,
     2.0579, 2.3356, 2.5954, 2.7172, 2.9949, 3.1047, 3.3885, 3.6362, 3.7640]
U = [1.450, 1.694, 1.838, 1.978, 2.218, 2.366, 2.502, 2.746, 2.946,
     3.066, 3.274, 3.490, 3.618, 3.774, 4.014, 4.218, 4.322, 4.530]

line(p, x) = @. p.m * x + p.b
result = fit(line, (m=1.0, b=1.0), XYData(x, U; sigma_y=0.033, sigma_x=0.050))
```

```@example xy
plot_fit(result; xlabel="Position", xunit="mm", ylabel="Voltage", yunit="V")
```

An error in ``x`` moves a point along the curve, so it acts like an additional error
``f'(x)\,\sigma_x`` in ``y``. Here that is ``0.85 \cdot 0.050 = 0.043`` V, more than the
error of the voltmeter. [Theory](../statistics_data.md#Errors-in-x) derives this.

## What happens without `sigma_x`

```@example xy
wrong = fit(line, (m=1.0, b=1.0), XYData(x, U; sigma_y=0.033))
```

The parameters hardly change, but their errors are too small by a factor 1.6 and the fit seems
to be bad (``p < 0.05``). Leaving out a known error is not a safe simplification.

## Limits

The model must be nearly straight over the width ``\sigma_x``. At a kink or a threshold, or if
``\sigma_x`` is as wide as the structure you want to resolve, the approximation fails. If only
``x`` has an error, exchange the axes and fit ``x`` as a function of ``y``.
