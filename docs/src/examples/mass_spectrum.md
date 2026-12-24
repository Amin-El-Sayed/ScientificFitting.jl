# Mass spectrum

The LHCb experiment at CERN recorded decays ``B^\pm \to K^\pm K^+ K^-`` in proton collisions. The
mass computed from three kaon tracks peaks at the mass of the ``B`` meson if the tracks come
from one decay. Random combinations of tracks form a smooth background. How many candidates
belong to the peak?

These are measured data from 2011, published as
[CERN Open Data](https://doi.org/10.7483/OPENDATA.LHCB.AOF7.JH09). The histogram contains the
7368 candidates of the file `B2HHH_MagnetUp.root` between 5200 and 5600 MeV/c² with three tracks
identified as kaons. The [preparation script](data/lhcb_mass/prepare.jl) contains the cuts.

```@example mass
using ScientificFitting, CairoMakie, Distributions

edges = 5200:5:5600          # MeV/c²
counts = [
    12, 16, 19, 19, 24, 26, 40, 64, 67, 92, 152, 228, 333, 419, 571, 683,
    738, 747, 711, 570, 434, 291, 219, 147, 88, 57, 35, 36, 25, 19, 16, 15,
    13, 12, 12, 3, 16, 17, 13, 10, 11, 11, 9, 7, 10, 13, 9, 12,
    11, 6, 10, 6, 8, 8, 12, 13, 10, 8, 8, 12, 9, 7, 14, 13,
    11, 9, 7, 9, 12, 7, 9, 4, 15, 3, 10, 9, 7, 4, 3, 3,
]
data = HistogramData(edges, counts)

gauss(m, mu, sigma) = pdf(Normal(mu, sigma), m)
spectrum(p, m) = @. p.N * (p.f * gauss(m, p.mu, p.sigma) + (1 - p.f) * gauss(m, p.mu, p.r * p.sigma)) +
    p.b * exp(-(m - 5200) / p.tau)

p0 = (N=6500.0, mu=5284.0, sigma=14.0, f=0.8, r=2.0, b=3.0, tau=400.0)
bounds = (N=(0, Inf), sigma=(0, Inf), f=(0, 1), r=(1, Inf), b=(0, Inf), tau=(0, Inf))
result = fit(spectrum, p0, data; bounds)
```

```@example mass
plot_fit(result; xlabel="Mass of the three kaons", xunit="MeV/c²", ylabel="Candidates per 5 MeV/c²",
    yscale=log10)
```

The model returns candidates per MeV/c², and `HistogramData` integrates it over each bin. This
makes ``N`` the number of candidates in the peak. The detector measures some candidates more
precisely than others, so the peak is a sum of two Gaussians with the same center. A fraction
``f`` has the width ``\sigma``, the rest the width ``r\sigma``. The bound ``r \ge 1`` keeps the two
from changing roles.

The background is an exponential that starts with ``b`` candidates per MeV/c² at the left edge.
The window starts at 5200 MeV/c² because decays with a pion that was missed appear below about
5140 MeV/c². They would need a third term.

## One width is too few

Hold ``f = 1`` and ``r = 1`` to get a single Gaussian from the same model.

```@example mass
single = fit(spectrum, merge(p0, (f=1.0, r=1.0)), data; bounds, fixed=(:f, :r))
```

```@example mass
map(v -> round(v; digits=1), (one_width=aic(single), two_widths=aic(result)))
```

The smaller AIC belongs to the better description, and a difference of almost 30 is
[clear](../statistics.md#Comparing-models). The single Gaussian misses the tails of the peak and
assigns them to the background. Its yield is lower by about 150 candidates, more than the
standard error. That error holds only if the model is right. If several models describe the data
well, also report how much the yield differs between them.

## Signal against background

```@example mass
plot_profile(result, :N, :b; labels=(N="Signal N", b="Background b (per MeV/c²)"))
```

A higher background under the peak leaves fewer candidates for the signal, so the region is tilted.
The dashed ellipses from the covariance matrix nearly agree with the
[profile likelihood](../statistics.md#Two-parameters). The errors in the form ``\pm`` are
therefore good enough for ``N`` and ``b``.

## What yield and position mean

``N`` counts the peak in this selection. To find how often a ``B`` meson decays in this way, you also
need the number of ``B`` mesons produced and the fraction that the detector and the cuts keep. Decays through a neutral charm meson,
``B^\pm \to D K^\pm`` with ``D \to K^+K^-``, end in the same three kaons and are included.

The peak lies 5 MeV/c² above the known mass of 5279.4 MeV/c², more than 20 standard errors. The error
of ``\mu`` contains only the counting statistics. The momenta come from the file without a further
calibration, and a common error of 0.1 % in them would shift the peak by this amount.
