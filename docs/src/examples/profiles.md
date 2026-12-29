# Prior knowledge and profiles

A sensor responds to a sudden step with ``U(t) = A\,(1 - e^{-t/\tau}) + c``. The recording stops
after 2.2 s, long before the final value is reached. We want the amplitude ``A``, the time
constant ``\tau``, and errors that account for the missing part. The baseline ``c`` was
measured separately, without a step: ``0.10 \pm 0.08`` V. The data are made up for this example.

```@example profiles
using ScientificFitting, CairoMakie

t = [0.150000, 0.270588, 0.391176, 0.511765, 0.632353, 0.752941,
     0.873529, 0.994118, 1.114706, 1.235294, 1.355882, 1.476471,
     1.597059, 1.717647, 1.838235, 1.958824, 2.079412, 2.200000]
U = [0.345641, 0.470693, 0.593535, 0.839840, 0.969673, 1.129630,
     1.165946, 1.315719, 1.477930, 1.631653, 1.729280, 1.759687,
     1.878716, 1.988480, 2.172411, 2.176549, 2.346881, 2.447489]
data = XYData(t, U; sigma_y=0.045 .+ 0.008t, sigma_x=0.010 .+ 0.004t)

response(p, t) = @. p.A * (1 - exp(-t / p.tau)) + p.c
start = (A=4.0, tau=3.0, c=0.1)
positive = (A=(0, Inf), tau=(0, Inf))
result = fit(response, start, data; bounds=positive, priors=Prior(:c, 0.10, 0.08))
```

`bounds` keeps ``A`` and ``\tau`` positive. The [`Prior`](@ref) enters the fit like one more data
point, here a measurement of ``c`` ([theory](../statistics_data.md#Prior-knowledge)).

```@example profiles
plot_fit(result; xlabel="Time", xunit="s", ylabel="Voltage", yunit="V")
```

The curve is known well wherever there are data. Its parameters are not: ``A`` and ``\tau`` have
errors of about 20 %.

## The interval of the amplitude is asymmetric

[`confint`](@ref) gives the 95 % interval of ``A`` in volts. For comparison, `method=:hessian`
takes the symmetric interval from the standard error.

```@example profiles
confint(result, :A)
```

```@example profiles
confint(result, :A; method=:hessian)
```

The symmetric interval includes small amplitudes that contradict the data and leaves out large
ones that agree with them. The profile shows why. For each value of ``A`` the other
parameters are fitted again, and the curve shows how much worse the fit becomes
([theory](../statistics.md#Profile-likelihood)).

```@example profiles
plot_profile(result, :A; labels=(A="A (V)",))
```

If the profile follows the dashed parabola, quote the standard error. Here it does not, so quote
the interval. For the usual notation with an upper and a lower error, take the 68.3 % interval:

```@example profiles
confint(result, :A; level=0.683)
```

This is ``A = 4.8^{+1.0}_{-0.6}`` V. `confint(result)` returns the intervals of all parameters,
and `fit_report(result)` prints them in a table.

## A large amplitude needs a long time constant

```@example profiles
plot_profile(result, :A, :tau; labels=(A="A (V)", tau="τ (s)"))
```

At early times the curve is nearly the straight line ``U \approx (A/\tau)\,t + c``. The data
therefore fix the ratio ``A/\tau`` much better than ``A`` or ``\tau`` alone, and the
[region of both](../statistics.md#Two-parameters) is long and narrow. If you quote ``A`` and
``\tau``, show this region with them.

To determine both, record for longer. We checked this with points calculated from the fitted
curve. Four times as many points before 2.2 s nearly halve the error of ``A``. The same 18
points spread over 7 s, about two time constants, make it seven times smaller.

## Use a prior for a measured value, `fixed` for an exact one

`fixed` holds a parameter at its starting value, here ``c = 0.1`` V:

```@example profiles
fit(response, start, data; bounds=positive, fixed=(:c,))
```

The errors of ``A`` and ``\tau`` are now smaller by a third or more, but this fit treats the
baseline as exactly known. It was measured with an error of 0.08 V, so the fit with the prior is
the right one. Hold a parameter only if its error is negligible compared with what the
data themselves say about it.

A prior must come from an independent measurement. If the baseline had been estimated from the
same recording, those data would count twice.
