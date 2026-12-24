# The Julia side of the Python package in python/. It converts arguments and results; all
# calculations are in the core.
module ScientificFittingPythonCallExt

using PrecompileTools: @compile_workload, @setup_workload
using PythonCall
using Random: Xoshiro, default_rng
using ScientificFitting
using ScientificFitting: NamedStart, OKABE_ITO, PLOT_STYLES, PlotData, SciMLBase, _panel, _parameter_rows, _plot_data, aic, aicc, bic,
    dof, loglikelihood, nobs, stderror
using SparseArrays: SparseMatrixCSC

# ---- one entry point, with warnings and errors in a form Python can raise

struct Collector <: Base.CoreLogging.AbstractLogger
    messages::Vector{String}
end
Base.CoreLogging.min_enabled_level(::Collector) = Base.CoreLogging.Warn
Base.CoreLogging.shouldlog(::Collector, args...) = true
Base.CoreLogging.handle_message(logger::Collector, level, message, args...; kwargs...) =
    (push!(logger.messages, string(message)); nothing)

_message(error::Union{ArgumentError, DimensionMismatch, ErrorException}) = error.msg
_message(error::DomainError) = "$(error.msg), got $(sprint(show, error.val; context=:limit => true))"
_message(error) = nothing

"""`(value, error message or nothing, warnings)` of the function `name` of this module."""
function call(name::String, args...)
    logger = Collector(String[])
    value, message = try
        Base.CoreLogging.with_logger(() -> FUNCTIONS[name](args...), logger), nothing
    catch error
        text = _message(error)
        text === nothing && rethrow()
        nothing, text
    end
    return pytuple((value, message, pylist(logger.messages)))
end

# ---- arguments

struct PythonFunction
    f::Py
end
_python(x::AbstractVector{Float64}) = x
_python(x::AbstractVector{<:Tuple}) = [point[i] for point in x, i in eachindex(first(x))]
(model::PythonFunction)(p, x) = pyconvert(Vector{Float64}, model.f(pylist(p), _python(x)))
(cost::PythonFunction)(p) = pyconvert(Float64, cost.f(pylist(p)))

_symbols(names) = [Symbol(pyconvert(String, name)) for name in Py(names)]

"""Number, vector or matrix from a NumPy array, or a sparse matrix from SciPy."""
function _array(v)
    v = Py(v)
    pyis(v, pybuiltins.None) && return nothing
    if pyhasattr(v, "indptr")
        rows, columns = pyconvert(Tuple{Int, Int}, v.shape)
        return SparseMatrixCSC(rows, columns, pyconvert(Vector{Int}, v.indptr) .+ 1,
            pyconvert(Vector{Int}, v.indices) .+ 1, pyconvert(Vector{Float64}, v.data))
    end
    dimensions = pyconvert(Int, v.ndim)
    dimensions == 0 && return pyconvert(Float64, v.item())
    return pyconvert(dimensions == 1 ? Vector{Float64} : Matrix{Float64}, v)
end
# One row per point.
_coordinates(x) = (values = _array(x); values isa Matrix ? [Tuple(row) for row in eachrow(values)] : values)

function _whitening(v)
    v = Py(v)
    pyis(v, pybuiltins.None) && return nothing
    f, a, b = v
    pyis(f, pybuiltins.None) || return WhiteningOperator((out, r) -> (out .= pyconvert(Vector{Float64}, f(r)); nothing);
        logdet_covariance=pyconvert(Float64, a), marginal_sigma=_array(b))
    x, sigma, correlation_length, sigma_y = a
    return exponential_whitening(_array(x), pyconvert(Float64, sigma), pyconvert(Float64, correlation_length);
        sigma_y=_array(sigma_y))
end

function _data(description)
    kind, first, second, options = Py(description)
    kind, options = pyconvert(String, kind), pyconvert(Dict{Symbol, Py}, options)
    kind == "CustomCost" && return CustomCost(PythonFunction(first); nobs=pyconvert(Int, second))
    kind == "CountData" && return CountData(_coordinates(first), _array(second))
    kind == "HistogramData" && return HistogramData(_array(first), _array(second))
    if kind == "EventData"
        domain = _array(options[:domain])
        return EventData(_coordinates(first); extended=domain !== nothing, domain)
    end
    convert = Dict(:whitening => _whitening, :absolute_sigma => v -> pyconvert(Bool, v))
    return XYData(_coordinates(first), _array(second); (key => get(convert, key, _array)(v) for (key, v) in options)...)
end

function _prior(description)
    names, mean, sigma = Py(description)
    names, mean, sigma = _symbols(names), _array(mean), _array(sigma)
    sigma isa Matrix && return Prior(names, mean, sigma)
    return Prior(only(names), mean, sigma isa Vector ? Tuple(sigma) : sigma)
end

function run_fit(models, names, start, data, bounds, fixed, priors, maxiters)
    p0 = NamedStart(_symbols(names), _array(start))
    datasets = [_data(d) for d in Py(data)]
    functions = Any[d isa CustomCost ? nothing : PythonFunction(f) for (f, d) in zip(Py(models), datasets)]
    limits = [Symbol(pyconvert(String, name)) => (pyconvert(Float64, lo), pyconvert(Float64, hi)) for (name, lo, hi) in Py(bounds)]
    problem = FitProblem(functions, p0, datasets; bounds=limits, fixed=_symbols(fixed),
        priors=[_prior(d) for d in Py(priors)], autodiff=AutoFiniteDiff())
    result = solve(problem; maxiters)
    return pytuple((pyjl(result), pydict(values=result.values, errors=stderror(result), covariance=result.covariance,
        chi2=result.chi2, ndf=result.ndf, pvalue=result.pvalue, scale=result.scale, nobs=nobs(result),
        loglikelihood=loglikelihood(result), aic=aic(result), aicc=aicc(result), bic=bic(result),
        success=SciMLBase.successful_retcode(result), message=result.message, text=_text(result),
        rows=pylist(map(pytuple, _parameter_rows(result))))))
end

# ---- results

_text(object) = sprint(show, MIME("text/plain"), object)
_fields(object, names) = pydict(String(name) => getproperty(object, name) for name in names)

run_intervals(result, ::Nothing, level, options...) = pylist(map(pytuple, confint(result; level, _method(options...)...)))
run_intervals(result, name::String, level, options...) = pytuple(confint(result, Symbol(name); level, _method(options...)...))
_method() = (;)
_method(method::String) = (; method=Symbol(method))

function run_predict(result, x, interval, level, dataset, sigma_y)
    values = predict(result, _coordinates(x); interval=interval === nothing ? nothing : Symbol(interval), level,
        dataset, sigma_y=_array(sigma_y))
    return interval === nothing ? values : _fields(values, (:prediction, :lower, :upper))
end

function run_bootstrap(result, samples, seed)
    bootstrap = parametric_bootstrap(result; samples, rng=seed === nothing ? default_rng() : Xoshiro(seed))
    return pytuple((pyjl(bootstrap), bootstrap.samples, bootstrap.failed))
end

run_profile(result, name, level, points) = _fields(profile(result, Symbol(name); level, points), (:values, :rise, :interval, :threshold))
run_region(result, name1, name2, level, points) =
    _fields(profile(result, Symbol(name1), Symbol(name2); level, points), (:x, :y, :best, :threshold))

function run_diagnose(result)
    diagnosis = diagnose(result)
    return pytuple((pydict(String(key) => text for (key, text) in diagnosis.problems),
        pydict(String(key) => p for (key, p) in pairs(diagnosis.pvalues)), _text(diagnosis)))
end

run_plot_data(result, datasets, level, xlims, logx) = pylist(map(d -> _fields(d, fieldnames(PlotData)),
    _plot_data(result, pyconvert(Vector{Int}, datasets); level, xlims=xlims === nothing ? nothing : _array(xlims), logx)))
run_panel(result) = pylist(map(line -> _fields(line, keys(line)), _panel(result)))
run_symbol(name) = pytuple(ScientificFitting._symbol_parts(name))
run_settings() = pytuple((pydict(String(name) => _fields(style, keys(style)) for (name, style) in pairs(PLOT_STYLES)),
    _fields(OKABE_ITO, keys(OKABE_ITO))))

const FUNCTIONS = Dict{String, Any}("fit" => run_fit, "intervals" => run_intervals, "predict" => run_predict,
    "bootstrap" => run_bootstrap, "profile" => run_profile, "region" => run_region, "diagnose" => run_diagnose,
    "report" => (result, level) -> sprint((io, r) -> fit_report(io, r; level), result), "plot_data" => run_plot_data,
    "panel" => run_panel, "symbol" => run_symbol, "settings" => run_settings,
    "residuals" => (result, weighted) -> residuals(result; weighted), "fitted" => fitted)

@setup_workload begin
    scope = pydict()
    pyexec("""
    import numpy as np
    x = np.arange(6.0)
    y = np.array([0.8, 2.9, 4.7, 6.8, 8.7, 10.9])
    n = np.array([4.0, 6.0, 8.0, 7.0, 9.0, 11.0])
    edges = np.arange(7.0)
    sigma = np.asarray(0.2)
    start = np.array([1.0, 1.0])
    line = lambda p, x: p[0] * np.asarray(x) + p[1]
    cost = lambda p: (p[0] - 1) ** 2 + (p[1] - 2) ** 2
    density = lambda p, x: np.exp(-((np.asarray(x) - p[0]) / p[1]) ** 2 / 2) / abs(p[1]) / 2.5066282746310002
    """, scope, scope)
    names, none = pylist(["a", "b"]), pybuiltins.None
    # As Python calls it, so that the conversion of the arguments is compiled as well.
    function run(name, args...)
        value, message, _ = pyjl(@__MODULE__).call(name, args...)
        pyis(message, none) || error(string(message))
        return value
    end
    get(name) = scope[name]
    datasets = [("XYData", get("x"), get("y"), pydict(sigma_y=get("sigma"), sigma_x=none)),
        ("XYData", get("x"), get("y"), pydict()),
        ("XYData", get("x"), get("y"), pydict(sigma_y=get("sigma"), sigma_x=get("sigma"))),
        ("CountData", get("x"), get("n"), pydict()), ("HistogramData", get("edges"), get("n"), pydict()),
        ("EventData", get("y"), none, pydict(domain=none)), ("CustomCost", get("cost"), 3, pydict())]
    @compile_workload begin
        for data in datasets, bounds in (pylist(), pylist([("b", -5.0, 50.0)]))
            result, values = run("fit", pylist([get(data[1] == "EventData" ? "density" : "line")]), names, get("start"), pylist([pytuple(data)]), bounds, pylist(), pylist(), 500)
            get("np").array(values["covariance"])
            run("intervals", result, none, 0.95, "profile")
            run("intervals", result, "a", 0.95, "profile")
            data[1] == "CustomCost" && continue
            run("report", result, 0.95)
            run("diagnose", result)
            run("panel", result)
            data[1] == "EventData" && continue
            run("plot_data", result, pylist([1]), 0.95, none, false)
        end
    end
end

end
