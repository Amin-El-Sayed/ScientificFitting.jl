using CairoMakie, Documenter, ScientificFitting

CairoMakie.activate!(; type="svg")

# `julia docs/make.jl examples/xy_errors.md` builds one page, for writing.
pages = [
    "Home" => "index.md",
    "Quickstart" => "quickstart.md",
    "Guide" => [
        "Which fit?" => "choosing.md",
        "Reading a result" => "results.md",
        "Plots" => "plots.md",
        "Python" => "python.md",
        "Coming from other packages" => "migration.md",
    ],
    "Examples" => [
        "Errors in x and y" => "examples/xy_errors.md",
        "Counts and histograms" => "examples/counts.md",
        "Correlated errors" => "examples/covariance.md",
        "Shared parameters" => "examples/shared_parameters.md",
        "Prior knowledge and profiles" => "examples/profiles.md",
        "Damped oscillator" => "examples/oscillator.md",
        "Photoelectric effect" => "examples/photoelectric.md",
        "Mass spectrum" => "examples/mass_spectrum.md",
    ],
    "Theory" => [
        "Statistics of a fit" => "statistics.md",
        "Statistics of the data" => "statistics_data.md",
        "Numerics" => "numerics.md",
        "Validation" => "validation.md",
    ],
    "Reference" => "reference.md",
    "About" => "about.md",
]

only_page = isempty(ARGS) ? nothing : first(ARGS)
makedocs(;
    modules=[ScientificFitting],
    sitename="ScientificFitting.jl",
    format=Documenter.HTML(; prettyurls=false, collapselevel=1, edit_link=nothing, repolink=nothing,
        size_threshold=nothing, assets=["assets/favicon.ico", "assets/scientificfitting.css"]),
    pages=only_page === nothing ? pages : [only_page],
    pagesonly=true,
    checkdocs=only_page === nothing ? :exports : :none,
    warnonly=only_page !== nothing,
    remotes=nothing,
)
