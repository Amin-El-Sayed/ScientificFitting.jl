# Plots

```@setup plots
using ScientificFitting, CairoMakie
t = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
u = [5.52, 3.61, 2.39, 1.55, 1.28, 0.96, 0.71]
decay(p, t) = @. p.A * exp(-t / p.tau) + p.b
result = fit(decay, (A=5.0, tau=1.0, b=0.0), XYData(t, u; sigma_y=0.08))
labels = (xlabel="Time", xunit="s", ylabel="Voltage", yunit="V")
```

`plot_fit(result)` draws the data, the curve with its 95 % confidence band, and the pulls. Load a Makie backend
first: `using CairoMakie`.

## Three styles

| `style` | Width | Text | For |
|:--|--:|:--|:--|
| `:journal` | 86 mm | 8 pt, sans serif | one column of a paper. The parameters belong into the caption |
| `:thesis` | 150 mm | 10 pt, LaTeX fonts | the text width of an A4 page |
| `:screen` | 254 mm | 16 pt, sans serif, grid | slides and notebooks, the default |

```@example plots
plot_fit(result; style=:journal, labels...)
```

```@example plots
plot_fit(result; style=:thesis, labels...)
```

The sizes are real. Include the PDF without scaling, and the text matches the document:

```julia
save("fit.pdf", plot_fit(result; style=:thesis, xlabel="Time", xunit="s"))
```

Another width, such as two columns: `width=178`. Text and lines keep their size. `dark=true` is for dark slides.

## Several data sets

All are drawn together, with different markers and line styles, so that they can be told apart in gray as well.
`labels` names them, `dataset=2` selects one. The colors are those of Okabe and Ito, which
color-blind readers can distinguish; `OKABE_ITO` has all eight.

## Profiles

```@example plots
plot_profile(result)
```

On the diagonal is the profile of each parameter, below it are the regions of 68.3 % and 95 % for each pair. Dashed
is what the covariance matrix alone would give. If the two agree, `±` is all you need.
`plot_profile(result, :tau)` and `plot_profile(result, :A, :tau)` draw one of them.

## Your own figure

`plot_fit!` draws into a figure of yours and returns the axes, which can be changed like all others in Makie.

```@example plots
figure = with_theme(plot_theme(:screen)) do
    figure = Figure(size=(720, 380))
    (; axis) = plot_fit!(figure[1, 1], result; residuals=false, panel=false, labels...)
    vlines!(axis, result[:tau]; linestyle=:dot, color=:black)
    other = Axis(figure[1, 2]; xlabel="Time (s)", ylabel="Residual (V)")
    scatter!(other, t, residuals(result; weighted=false))
    figure
end
```

All options are described in [`plot_fit`](@ref) and [`plot_profile`](@ref).
