# Shared parameters

Three readout channels are calibrated with the same reference voltage ``x``. Each has its own
offset ``b``, and we would like to use one gain ``g`` for all of them, ``y = g x + b``. Do the
data allow that? The data are made up for this example, with errors that grow with the voltage.

Every channel has its own model and its own data. All models receive the same parameters `p`
and take what they need. A parameter that appears in several models is shared.

```@example shared
using ScientificFitting, CairoMakie

x_A = 0.0:10.0
y_A = [0.744750, 2.444135, 4.420060, 6.098325, 8.141240, 9.763075,
       11.660295, 13.287080, 15.417610, 17.051490, 19.047875]
x_B = 0.5:9.5
y_B = [0.391920, 2.378570, 4.007500, 5.927490, 7.877840,
       9.433180, 11.431380, 13.147100, 15.144640, 16.759710]
x_C = 0.0:1.25:10.0
y_C = [0.159600, 2.417162, 5.013387, 7.207425, 9.690625,
       12.237350, 14.323312, 16.937275, 19.023650]

data = [XYData(x_A, y_A; sigma_y=0.075 .+ 0.008 .* x_A),
        XYData(x_B, y_B; sigma_y=0.085 .+ 0.006 .* x_B),
        XYData(x_C, y_C; sigma_y=0.080 .+ 0.009 .* x_C)]

channel_A(p, x) = @. p.g * x + p.b_A
channel_B(p, x) = @. p.g * x + p.b_B
channel_C(p, x) = @. p.g * x + p.b_C

one_gain = fit([channel_A, channel_B, channel_C], (g=1.8, b_A=0.0, b_B=0.0, b_C=0.0), data)
```

```@example shared
plot_fit(one_gain; labels=["A", "B", "C"], xlabel="Reference", xunit="V", ylabel="Output", yunit="V")
```

The fit converges, but the p-value is only about 0.001. The lower panel shows the reason. The
pulls of channel C rise from about ``-2`` to about ``+2``, so its line is too flat. The common
gain is a compromise that suits none of the channels.

## A separate gain for channel C

We let the gain of channel C differ from the others by ``\delta_C``. Fitting the difference has
an advantage over fitting a second gain: its error comes out directly, with all correlations
included.

```@example shared
own_gain_C(p, x) = @. (p.g + p.delta_C) * x + p.b_C

two_gains = fit([channel_A, channel_B, own_gain_C],
    (g=1.8, b_A=0.0, b_B=0.0, b_C=0.0, delta_C=0.0), data)
```

```@example shared
plot_fit(two_gains; labels=["A", "B", "C"], xlabel="Reference", xunit="V", ylabel="Output", yunit="V")
```

Now the fit describes all three channels. The difference ``\delta_C`` is 5.6 standard errors
away from zero. The decrease of ``\chi^2`` says the same:

```@example shared
one_gain.chi2 - two_gains.chi2
```

If the gains were equal, one additional parameter would lower ``\chi^2`` by 1 on average, and by
more than 3.84 in only 5 % of all experiments. [Theory](../statistics.md#Comparing-models)
explains this test. We chose channel C after looking at the plot, which makes a large decrease
somewhat more likely. With a decrease this large it does not matter.

Channels A and B can share a gain. Channel C needs its own calibration.

## An error common to all channels

The fit treats the data sets as independent of each other. An error of the reference voltage
affects all three in the same way. If its scale is known to 0.5 %, add a shared factor ``k`` with
a [prior](../statistics_data.md#Prior-knowledge) of ``1 \pm 0.005``:

```@example shared
scaled = [(p, x) -> model(p, p.k .* x) for model in (channel_A, channel_B, own_gain_C)]

fit(scaled, (g=1.8, b_A=0.0, b_B=0.0, b_C=0.0, delta_C=0.0, k=1.0), data;
    priors=Prior(:k, 1.0, 0.005))
```

The error of ``g`` is now larger, since no amount of data can improve the reference. The
difference ``\delta_C`` hardly changes, because a wrong reference changes all gains by the same
factor.
