# Numbers as they are quoted: the error with two significant digits, the value with as
# many decimals, and a common power of ten for very large or small ones.

"""Strings for `value`, `errors...` with the decimals that suit the smallest error, and the power of ten."""
function _digits(value, errors...)
    reference = minimum(e for e in errors if isfinite(e) && e > 0; init=Inf)
    isfinite(reference) || return [_plain(value)], 0
    largest = max(abs(value), maximum(e for e in errors if isfinite(e)))
    decimals = 1 - floor(Int, log10(reference))
    # 0.0998 becomes 0.10, which has one decimal less.
    decimals = 1 - floor(Int, log10(round(reference; digits=decimals)))
    exponent = largest < 1e-3 || (largest >= 1e5 && decimals < 0) ? floor(Int, log10(largest)) : 0
    decimals += exponent
    return [_fixed(v / exp10(exponent), decimals) for v in (value, errors...)], exponent
end

function _fixed(value, decimals)
    isfinite(value) || return string(value)
    rounded = round(value; digits=decimals) + 0.0      # no negative zero
    return Printf.format(Printf.Format("%.$(max(decimals, 0))f"), rounded)
end
# Two significant digits, for probabilities and ratios.
_round(value) = Printf.format(Printf.Format("%.2g"), value)
"""A p-value as it is quoted, with its sign: `= 0.42`, `< 0.001`, `> 0.999`."""
_probability(p) = p < 1e-3 ? "< 0.001" : p > 1 - 1e-3 ? "> 0.999" : "= $(_round(p))"
_plain(value) = string(isinteger(value) && abs(value) < 1e6 ? Int(value) : round(value; sigdigits=6))

"""`value ± error` as a string."""
function _quote(value, error)
    isfinite(error) || return _plain(value)
    (text, exponent) = _digits(value, error)
    length(text) == 1 && return text[1]
    return exponent == 0 ? "$(text[1]) ± $(text[2])" : "($(text[1]) ± $(text[2]))e$exponent"
end

"""An interval with the decimals of the quoted value, or those that suit its width if this has no error."""
function _quote_interval(value, error, (lower, upper))
    isfinite(error) || (error = minimum(filter(d -> 0 < d < Inf, [value - lower, upper - value]); init=Inf) / 2)
    isfinite(error) || return "[$(_plain(lower)), $(_plain(upper))]"
    text, exponent = _digits(value, error)
    decimals = length(text) == 1 || !occursin('.', text[2]) ? 0 : length(split(text[2], '.')[2])
    ends = [_fixed(v / exp10(exponent), decimals) for v in (lower, upper)]
    return "[$(ends[1]), $(ends[2])]" * (exponent == 0 ? "" : "e$exponent")
end

"""Name, value with error or the reason why there is none, for each parameter."""
function _parameter_rows(result::FitResult)
    parameters, sigma = result.problem.parameters, stderror(result)
    ok = SciMLBase.successful_retcode(result)
    return map(eachindex(parameters.names)) do i
        j = findfirst(==(i), parameters.free)
        note = j === nothing ? " (held)" : result.minimum.active[j] ? " (at bound)" :
            result.minimum.undetermined[j] ? " (undetermined)" : ""
        return string(parameters.names[i]), _quote(result.values[i], ok ? sigma[i] : NaN) * note
    end
end

function _goodness(result::FitResult)
    (; chi2, ndf, pvalue, scale) = result
    isnan(chi2) && return ""
    result.problem.scale_known && return "chi2/ndf = $(Printf.format(Printf.Format("%.4g"), chi2))/$ndf" *
        (isnan(pvalue) ? "" : ", p $(_probability(pvalue))")
    relative = any(term -> term.noise.scale === :relative, result.problem.terms)
    return "errors estimated from the scatter: " *
        (relative ? "stated ones times " : "sigma_y = ") * "$(round(sqrt(scale); sigdigits=3)), ndf = $ndf"
end

function Base.show(io::IO, ::MIME"text/plain", result::FitResult)
    ok = SciMLBase.successful_retcode(result)
    print(io, ok ? "Fit converged" : "Fit failed: $(result.message)")
    rows = _parameter_rows(result)
    width = maximum(length ∘ first, rows)
    for (name, value) in rows
        print(io, "\n  ", rpad(name, width), " = ", value)
    end
    goodness = _goodness(result)
    ok && !isempty(goodness) && print(io, "\n  ", goodness)
    return nothing
end
Base.show(io::IO, result::FitResult) = print(io, "FitResult(",
    join([name * " = " * value for (name, value) in _parameter_rows(result)], ", "), ")")

function Base.show(io::IO, problem::FitProblem)
    print(io, "FitProblem(", join(problem.parameters.names, ", "), "; ",
        join([string(nameof(typeof(data))) for data in problem.data], ", "), ")")
end
Base.show(io::IO, data::XYData) = print(io, "XYData with $(length(data.y)) points")
Base.show(io::IO, data::CountData) = print(io, "CountData with $(length(data.counts)) points")
Base.show(io::IO, data::HistogramData) = print(io, "HistogramData with $(length(data.counts)) bins")
Base.show(io::IO, data::EventData) = print(io, "EventData with $(length(data.events)) events")
Base.show(io::IO, data::CustomCost) = print(io, "CustomCost for $(data.nobs) observations")

function Base.show(io::IO, ::MIME"text/plain", diagnosis::Diagnosis)
    isempty(diagnosis.problems) ? print(io, "No problems found") :
        join(io, [text for (_, text) in diagnosis.problems], "\n")
    any(isfinite, diagnosis.pvalues) || return nothing
    print(io, "\nResiduals, p-values: ", join(["$name $(isnan(p) ? "-" : chopprefix(_probability(p), "= "))" for (name, p) in pairs(diagnosis.pvalues)], ", "))
end
Base.show(io::IO, diagnosis::Diagnosis) =
    print(io, "Diagnosis(", isempty(diagnosis.problems) ? "no problems" : join(first.(diagnosis.problems), ", "), ")")

"""
    fit_report([io,] result; level=0.95)

Print everything needed to quote and judge a fit: data, parameters with standard errors
and profile intervals, goodness of fit, information criteria, strong correlations, and the
findings of [`diagnose`](@ref).
"""
fit_report(result::FitResult; level::Real=0.95) = fit_report(stdout, result; level)
function fit_report(io::IO, result::FitResult; level::Real=0.95)
    if !SciMLBase.successful_retcode(result)
        show(io, MIME"text/plain"(), result)
        println(io)
        return nothing
    end
    println(io, join([string(data) for data in result.problem.data], ", "))
    intervals = try
        confint(result; level)
    catch error
        error isa ErrorException || rethrow()
        println(io, "Warning: ", error.msg)
        nothing
    end
    rows, sigma = _parameter_rows(result), stderror(result)
    names = [["parameter"]; first.(rows)]
    values = [["value ± standard error"]; last.(rows)]
    ends = intervals === nothing ? fill("", length(names)) : [["$(_plain(100level)) % interval"];
        [isnan(first(c)) && isnan(last(c)) ? "" : _quote_interval(v, s, c) for (v, s, c) in zip(result.values, sigma, intervals)]]
    widths = maximum(length, names), maximum(length, values)
    for (name, value, interval) in zip(names, values, ends)
        println(io, rstrip("  " * rpad(name, widths[1]) * "  " * rpad(value, widths[2]) * "  " * interval))
    end
    goodness = _goodness(result)
    isempty(goodness) || println(io, goodness)
    println(io, "AIC = $(round(aic(result); digits=2)), BIC = $(round(bic(result); digits=2))")
    C, all_names = result.covariance, result.problem.parameters.names
    strong = [(i, j, C[i, j] / (sigma[i] * sigma[j])) for i in eachindex(sigma) for j in 1:(i - 1)]
    strong = [(i, j, r) for (i, j, r) in strong if abs(r) > 0.9]
    isempty(strong) || println(io, "strong correlations: ",
        join(["$(all_names[j]) and $(all_names[i]) $(round(r; digits=3))" for (i, j, r) in strong], ", "))
    show(io, MIME"text/plain"(), diagnose(result))
    println(io)
    return nothing
end
