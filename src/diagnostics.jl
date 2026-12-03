function _safe_condition_number(matrix)
    isempty(matrix) && return NaN
    # A covariance with infinite variances (unidentified directions) has no
    # finite condition number.
    all(isfinite, matrix) || return Inf
    values = svdvals(Matrix{Float64}(matrix))
    isempty(values) && return NaN
    smallest = minimum(values)
    return smallest > 0 ? maximum(values) / smallest : Inf
end

"""
    _stable_symmetric_inverse(H; rtol=1e-12) -> Matrix{Float64}

Inverse of the symmetric curvature matrix `H` (Fisher matrix or cost Hessian;
callers apply the factor 2 or the chi2/ndf scale), with unidentified
directions reported as infinite uncertainty.

Identifiability is judged on the unit-free matrix `S = D H D` with
`D = diag(H)^(-1/2)` (entries with `H[i,i] <= 0` use `D[i,i] = 1`), so that
rescaling a parameter does not change the verdict. An eigenvalue of `S` with
`|λ| <= max(rtol * maximum(|λ|), eps())` is a null direction: the cost is
flat along it to working precision.

- No null direction: the inverse via Cholesky when `H` is positive definite,
  otherwise the full eigen inverse (negative variances then expose a saddle).
- Null directions present: a parameter whose component in any null
  eigenvector exceeds `sqrt(eps())` in magnitude is unidentified. Its
  variance is `Inf` and its covariances with every other parameter are `NaN`
  (undefined, not zero). The remaining block is the inverse restricted to
  the identified eigendirections, which is exact for parameters orthogonal
  to the null space.

A non-finite `H` gives an all-`NaN` matrix.
"""
function _stable_symmetric_inverse(matrix; rtol::Real=1e-12)
    sym = Symmetric(Matrix{Float64}(matrix))
    all(isfinite, sym) || return fill(NaN, size(sym))
    d = [h > 0 ? inv(sqrt(h)) : 1.0 for h in diag(sym)]
    eigen_decomp = eigen(Symmetric(d .* sym .* d'))
    values = eigen_decomp.values
    vectors = eigen_decomp.vectors
    cutoff = max(maximum(abs, values; init=0.0) * rtol, eps(Float64))
    null = abs.(values) .<= cutoff
    if !any(null)
        factor = cholesky(sym; check=false)
        issuccess(factor) && return factor \ Matrix{Float64}(I, size(sym))
    end
    identified = .!null
    Vd = d .* vectors[:, identified]
    cov = Matrix{Float64}(Vd * Diagonal(1.0 ./ values[identified]) * Vd')
    unidentified = vec(any(abs.(vectors[:, null]) .> sqrt(eps(Float64)); dims=2))
    cov[unidentified, :] .= NaN
    cov[:, unidentified] .= NaN
    for i in findall(unidentified)
        cov[i, i] = Inf
    end
    return cov
end

function _active_bound_indices(bounds, params::AbstractVector; atol::Real=1e-8)
    bounds === nothing && return Int[]
    lower, upper = bounds
    active = Int[]
    for i in eachindex(params)
        if isfinite(lower[i]) && abs(params[i] - lower[i]) <= atol * max(1.0, abs(lower[i]))
            push!(active, i)
        elseif isfinite(upper[i]) && abs(params[i] - upper[i]) <= atol * max(1.0, abs(upper[i]))
            push!(active, i)
        end
    end
    return active
end

function _finding(severity::Symbol, code::Symbol, title, evidence, recommendation)
    severity in (:info, :warning, :critical) ||
        throw(ArgumentError("diagnostic severity must be :info, :warning, or :critical"))
    return DiagnosticFinding(severity, code, String(title), String(evidence), String(recommendation))
end

function _basic_diagnostic_findings(
    converged::Bool,
    ndf::Int,
    cov_cond::Float64,
    hess_cond::Float64,
    active_bounds::Vector{Int};
    gof=nothing,
)
    findings = DiagnosticFinding[]

    if !converged
        push!(
            findings,
            _finding(
                :critical,
                :optimizer_not_converged,
                "Optimizer did not converge",
                "The optimizer did not report a successful convergence code.",
                "Do not trust parameter errors yet. Try better initial values, parameter scaling, bounds, multistart, or a simpler model.",
            ),
        )
    end

    if ndf <= 0
        push!(
            findings,
            _finding(
                :warning,
                :nonpositive_ndf,
                "No meaningful degrees of freedom",
                "ndf = $ndf, so reduced chi-square and p-values are not statistically meaningful.",
                "Use more observations, reduce the number of free parameters, or treat this as interpolation/calibration instead of a goodness-of-fit test.",
            ),
        )
    end

    if gof !== nothing && !isfinite(gof)
        push!(
            findings,
            _finding(
                :warning,
                :gof_unavailable,
                "Goodness-of-fit statistic is unavailable",
                "The fit does not provide a finite chi-square-like goodness-of-fit statistic.",
                "Use residual diagnostics, profiles, simulation, or a likelihood-specific goodness-of-fit test instead of interpreting p-values.",
            ),
        )
    end

    # Condition thresholds (same for the Hessian check below): 1e16 is roughly
    # 1/eps(Float64), where the inverse carries no significant digits (critical);
    # 1e12 still leaves ~4 digits (warning).
    if !isnan(cov_cond) && cov_cond > 1e12
        severity = cov_cond > 1e16 ? :critical : :warning
        push!(
            findings,
            _finding(
                severity,
                :ill_conditioned_covariance,
                "Parameter covariance is ill-conditioned",
                "condition(covariance) = $(_fmt_scientific(cov_cond)).",
                "Check parameter degeneracies, units/scaling, too-flexible models, and whether profile intervals are more reliable than local covariance errors.",
            ),
        )
    end

    if !isnan(hess_cond) && hess_cond > 1e12
        severity = hess_cond > 1e16 ? :critical : :warning
        push!(
            findings,
            _finding(
                severity,
                :ill_conditioned_hessian,
                "Cost Hessian is ill-conditioned",
                "condition(Hessian) = $(_fmt_scientific(hess_cond)).",
                "Rescale parameters, inspect correlations and contours, and avoid interpreting symmetric local errors as final uncertainty.",
            ),
        )
    end

    if !isempty(active_bounds)
        push!(
            findings,
            _finding(
                :warning,
                :active_bounds,
                "One or more parameters are at bounds",
                "Active parameter indices: $(join(active_bounds, ", ")).",
                "Check whether the bound is physical. If yes, use profile intervals; if not, widen bounds or improve the model/start values.",
            ),
        )
    end

    return findings
end

function _local_covariance_validity_findings(cov::AbstractMatrix)
    isempty(cov) && return DiagnosticFinding[]
    covariance = Matrix{Float64}(cov)
    all(isfinite, covariance) || return DiagnosticFinding[
        _finding(
            :critical,
            :invalid_local_covariance,
            "Local parameter covariance is not finite",
            "The curvature-based parameter covariance contains non-finite values.",
            "Do not report symmetric parameter errors. Check convergence, parameter scaling, and the objective near the fitted point; use profiles only after a valid minimum is established.",
        ),
    ]

    eigenvalues = eigvals(Symmetric((covariance + covariance') / 2))
    scale = maximum(abs, eigenvalues; init=0.0)
    tolerance = max(scale, 1.0) * 1e-10
    minimum_eigenvalue = minimum(eigenvalues)
    minimum_eigenvalue >= -tolerance && return DiagnosticFinding[]

    return DiagnosticFinding[
        _finding(
            :critical,
            :nonpositive_parameter_covariance,
            "Local parameter covariance is not positive semidefinite",
            "minimum covariance eigenvalue = $(_fmt_scientific(minimum_eigenvalue)).",
            "Do not report symmetric parameter errors. Verify that the fitted point is a minimum, inspect the objective/profile shape, and reconsider model identifiability or parameter scaling.",
        ),
    ]
end

"""
Check a smooth interior solution against independently computed local curvature.

For a cost on the chi-square/-2logL scale, `Cov = 2 inv(H)`, so the
quadratic estimate of remaining cost decrease is `g' * Cov * g / 4`.
Least-squares fits use their Gauss-Newton approximation to this curvature.
This is a stationarity check, not a global-minimum guarantee. Active bounds,
nonlinear constraints and unavailable/nonpositive curvature need other tests.
"""
function _stationarity_finding(problem, options, params, cov, cost, objective)
    free = _free_indices(problem)
    isempty(free) && return nothing
    has_constraints(problem.constraints) && return nothing
    isempty(intersect(free, _active_bound_indices(problem.bounds, params))) || return nothing
    local_cov = Symmetric(cov[free, free])
    all(isfinite, local_cov) && isposdef(local_cov) || return nothing
    gradient = DifferentiationInterface.gradient(objective, _optimization_ad(problem), params[free])
    edm = dot(gradient, local_cov * gradient) / 4
    # MIGRAD accepts up to 10 times its nominal EDM goal (0.002 * tol).
    # Match that verdict, rather than rejecting valid near-tolerance solutions.
    # Other solvers report convergence relative to the cost magnitude, so the
    # accepted EDM scales with max(|cost|, 1); the 64*eps floor keeps the limit
    # above pure roundoff in the cost evaluation.
    requested = options.solver isa NativeMinuitSolver ? 0.02options.tol :
                options.tol * max(abs(cost), 1.0)
    limit = max(requested, 64eps(Float64) * max(abs(cost), 1.0))
    isfinite(edm) && edm <= limit && return nothing
    return _finding(:critical, :not_stationary, "Returned point is not stationary",
        "Fresh-curvature EDM = $(_fmt_scientific(edm)); numerical limit = $(_fmt_scientific(limit)). The backend convergence flag was rejected.",
        "Inspect parameter scaling and the model derivatives, or try another starting point/solver. Do not interpret this point as a profile minimum.")
end

"""Keep the numerical rejection visible without claiming the backend itself failed."""
function _record_stationarity!(diagnostics, finding)
    finding === nothing && return nothing
    push!(diagnostics.findings, finding)
    return nothing
end

function _fit_diagnostics(problem, params::AbstractVector, cov::AbstractMatrix, converged::Bool, ndf::Int;
                          hessian=nothing, gof=nothing, covariance_computed::Bool=true)
    # Fixed coordinates have zero variance by construction, not a degeneracy.
    free_idx = _free_indices(problem)
    free_cov = cov[free_idx, free_idx]
    cov_cond = covariance_computed ? _safe_condition_number(free_cov) : NaN
    hess_cond = hessian === nothing ? NaN : _safe_condition_number(hessian)
    active_bounds = _active_bound_indices(problem.bounds, params)
    findings = _basic_diagnostic_findings(converged, ndf, cov_cond, hess_cond, active_bounds; gof=gof)
    covariance_findings = covariance_computed ? _local_covariance_validity_findings(free_cov) : DiagnosticFinding[]
    if !covariance_computed && !isempty(free_idx)
        push!(findings, _finding(:info, :covariance_not_computed,
            "Local parameter errors were not computed",
            "parameter_covariance=:none; free-parameter errors are unavailable, not zero.",
            "Use explicit profile ranges or a distribution-specific uncertainty method. A non-smooth or support-limited likelihood need not obey the usual chi-square profile thresholds."))
    end
    append!(findings, covariance_findings)
    return FitDiagnostics(cov_cond, hess_cond, active_bounds, findings)
end

function _fmt_scientific(x::Real)
    !isfinite(x) && return string(x)
    return string(round(Float64(x); sigdigits=4))
end

function _data_pull_values(result::FitResult)
    n = length(result.problem.y)
    return result.weighted_residuals[1:n]
end

function _run_count(values::AbstractVector)
    isempty(values) && return 0
    signs = sign.(values)
    filtered = [s for s in signs if s != 0]
    isempty(filtered) && return 0
    runs = 1
    for i in 2:length(filtered)
        filtered[i] != filtered[i - 1] && (runs += 1)
    end
    return runs
end

function _longest_same_sign_run(values::AbstractVector)
    best_start = 0
    best_stop = 0
    best_sign = 0
    current_start = 0
    current_sign = 0

    for (i, value) in enumerate(values)
        value_sign = isfinite(value) ? sign(value) : 0
        if value_sign == 0
            current_start = 0
            current_sign = 0
            continue
        end

        if value_sign != current_sign
            current_start = i
            current_sign = value_sign
        end

        if best_start == 0 || (i - current_start) > (best_stop - best_start)
            best_start = current_start
            best_stop = i
            best_sign = current_sign
        end
    end

    best_start == 0 && return (start=0, stop=0, sign=0, length=0)
    return (start=best_start, stop=best_stop, sign=best_sign, length=best_stop - best_start + 1)
end

function _lag1_autocorrelation(values::AbstractVector)
    length(values) < 3 && return NaN
    centered = values .- mean(values)
    denom = sum(abs2, centered)
    denom <= 0 && return NaN
    return sum(centered[1:(end - 1)] .* centered[2:end]) / denom
end

function _parameter_correlation_findings(result)
    corr = result.param_correlation
    n = size(corr, 1)
    n < 2 && return DiagnosticFinding[]

    best_abs_corr = 0.0
    best_pair = (0, 0)
    for i in 1:(n - 1), j in (i + 1):n
        value = abs(corr[i, j])
        if isfinite(value) && value > best_abs_corr
            best_abs_corr = value
            best_pair = (i, j)
        end
    end

    best_pair[1] == 0 && return DiagnosticFinding[]
    # Heuristic cutoffs: above |corr| = 0.95, intervals from the local
    # covariance start to degrade; above 0.995, the pair is effectively
    # degenerate.
    if best_abs_corr > 0.995
        severity = :critical
    elseif best_abs_corr > 0.95
        severity = :warning
    else
        return DiagnosticFinding[]
    end

    return DiagnosticFinding[
        _finding(
            severity,
            :strong_parameter_correlation,
            "Parameters are strongly correlated",
            "max |correlation| = $(_fmt_scientific(best_abs_corr)) between parameters $(best_pair[1]) and $(best_pair[2]).",
            "Inspect a contour/profile plot. Re-center or rescale the independent variable, reparameterize the model, or add data that breaks the degeneracy.",
        ),
    ]
end

function _local_covariance_risk_findings(findings::Vector{DiagnosticFinding})
    triggers = String[]
    any(f -> f.code == :active_bounds, findings) &&
        push!(triggers, "active parameter bounds")
    any(f -> f.code == :ill_conditioned_covariance, findings) &&
        push!(triggers, "ill-conditioned parameter covariance")
    any(f -> f.code == :ill_conditioned_hessian, findings) &&
        push!(triggers, "ill-conditioned cost Hessian")
    any(f -> f.code == :strong_parameter_correlation, findings) &&
        push!(triggers, "strong parameter correlation")

    isempty(triggers) && return DiagnosticFinding[]
    return DiagnosticFinding[
        _finding(
            :warning,
            :local_covariance_requires_profile_check,
            "Local parameter errors need a profile check",
            "Triggered by: $(join(triggers, ", ")).",
            "Use profile or contour intervals before treating symmetric covariance errors as final uncertainties.",
        ),
    ]
end

function _goodness_of_fit_findings(stats::FitStatistics)
    findings = DiagnosticFinding[]

    # chi2/ndf itself carries no fixed acceptable interval; the sample-size
    # aware statements live in the p-value checks below.
    if isfinite(stats.pvalue)
        if stats.pvalue < 1e-3
            push!(
                findings,
                _finding(
                    :critical,
                    :tiny_pvalue,
                    "Tiny chi-square probability",
                    "P(chi2) = $(_fmt_scientific(stats.pvalue)).",
                    "Under the stated assumptions this fit is statistically implausible. Inspect residuals and the uncertainty model.",
                ),
            )
        elseif stats.pvalue < 0.01
            push!(
                findings,
                _finding(
                    :warning,
                    :small_pvalue,
                    "Small chi-square probability",
                    "P(chi2) = $(_fmt_scientific(stats.pvalue)).",
                    "Treat the result as suspicious unless you can explain the residual pattern or uncertainty model.",
                ),
            )
        elseif stats.pvalue > 0.99
            push!(
                findings,
                _finding(
                    :warning,
                    :huge_pvalue,
                    "Chi-square probability is suspiciously high",
                    "P(chi2) = $(_fmt_scientific(stats.pvalue)).",
                    "The uncertainties may be too large, correlations may be ignored, or the data may not be independent.",
                ),
            )
        end
    end

    return findings
end

"""Max-|pull| checks. Without observation uncertainties the "pulls" are raw
residuals in units of y, so their magnitude has no statistical meaning and no
finding is produced; the sign and correlation checks stay scale-invariant."""
function _pull_magnitude_findings(result::FitResult, pulls::AbstractVector)
    findings = DiagnosticFinding[]
    _is_unweighted(result.problem) && return findings
    n = length(pulls)
    max_pull_index = argmax(abs.(pulls))
    max_abs_pull = abs(pulls[max_pull_index])
    max_pull_x = result.problem.x[max_pull_index]
    # Bonferroni over n points: family-wise two-sided alpha = 0.05. The largest
    # of n standard-normal pulls stays below this limit at least 95% of the
    # time (exact only for independent pulls; for correlated post-fit pulls the
    # bound is conservative).
    pull_limit = quantile(Normal(), 1 - 0.05 / (2n))
    pull_evidence = "max |pull| = $(_fmt_scientific(max_abs_pull)) at point $max_pull_index (x = $(_fmt_scientific(max_pull_x))); the 5% family limit for $n points is $(_fmt_scientific(pull_limit))."
    # A single pull beyond 5 sigma is critical regardless of n (conventional
    # discovery-level threshold); below that, only the family-wise limit
    # escalates to a warning.
    if isfinite(max_abs_pull) && max_abs_pull > max(5.0, pull_limit)
        push!(
            findings,
            _finding(
                :critical,
                :extreme_pull,
                "Extreme pull detected",
                pull_evidence,
                "Inspect the corresponding data point, uncertainty, units, and possible outlier handling before trusting the fit.",
            ),
        )
    elseif isfinite(max_abs_pull) && max_abs_pull > pull_limit
        push!(
            findings,
            _finding(
                :warning,
                :large_pull,
                "Large pull detected",
                pull_evidence,
                "Inspect residuals near the largest pull. One point may dominate the result or the uncertainty model may be too optimistic.",
            ),
        )
    end
    return findings
end

function _xy_diagnostic_findings(result::FitResult)
    pulls = _data_pull_values(result)
    isempty(pulls) && return DiagnosticFinding[]
    n = length(pulls)
    findings = _pull_magnitude_findings(result, pulls)

    # Wald-Wolfowitz runs test on the pull signs. The z-statistic keeps the
    # false-positive rate sample-size independent; a fixed run-length or
    # run-count threshold does not. One-sided cutoff z < -2 (~2.3% false
    # positives; only too-few runs indicate structure); m >= 8 keeps the normal
    # approximation of the run count usable. The lag-1 check below uses the
    # same convention, two-sided (|z| > 2, n >= 8).
    signs = filter(!=(0), sign.(pulls))
    n_plus = count(>(0), signs)
    n_minus = count(<(0), signs)
    m = n_plus + n_minus
    if m >= 8 && n_plus >= 1 && n_minus >= 1
        runs = _run_count(pulls)
        runs_mean = 2 * n_plus * n_minus / m + 1
        runs_var = 2 * n_plus * n_minus * (2 * n_plus * n_minus - m) / (m^2 * (m - 1))
        z_runs = runs_var > 0 ? (runs - runs_mean) / sqrt(runs_var) : NaN
        if isfinite(z_runs) && z_runs < -2
            longest_run = _longest_same_sign_run(pulls)
            run_start_x = result.problem.x[longest_run.start]
            run_stop_x = result.problem.x[longest_run.stop]
            direction = longest_run.sign > 0 ? "positive" : "negative"
            push!(
                findings,
                _finding(
                    :warning,
                    :structured_residual_signs,
                    "Residual signs look structured",
                    "Observed $runs sign runs where $(_fmt_scientific(runs_mean)) ± $(_fmt_scientific(sqrt(runs_var))) are expected (z = $(_fmt_scientific(z_runs))). Longest run: $(longest_run.length) $direction pulls from point $(longest_run.start) to $(longest_run.stop) (x = $(_fmt_scientific(run_start_x)) to $(_fmt_scientific(run_stop_x))).",
                    "Look for missing model structure, drift, a calibration offset, or correlated uncertainty in that interval.",
                ),
            )
        end
    end

    # Under the null, the lag-1 autocorrelation has standard deviation ~ 1/sqrt(n).
    rho1 = _lag1_autocorrelation(pulls)
    z_rho = rho1 * sqrt(n)
    if n >= 8 && isfinite(z_rho) && abs(z_rho) > 2
        push!(
            findings,
            _finding(
                :warning,
                :autocorrelated_pulls,
                "Neighboring pulls are correlated",
                "lag-1 correlation = $(_fmt_scientific(rho1)) (z = $(_fmt_scientific(z_rho))).",
                "Use a covariance model, inspect acquisition order/time dependence, or fit a model with the missing systematic component.",
            ),
        )
    end

    return findings
end

function _deduplicate_findings(findings::Vector{DiagnosticFinding})
    seen = Set{Symbol}()
    out = DiagnosticFinding[]
    for finding in findings
        finding.code in seen && continue
        push!(seen, finding.code)
        push!(out, finding)
    end
    return out
end

function _severity_rank(severity::Symbol)
    severity == :critical && return 3
    severity == :warning && return 2
    return 1
end

function _sort_findings(findings::Vector{DiagnosticFinding})
    return sort(findings; by=f -> (-_severity_rank(f.severity), string(f.code)))
end

function _diagnostic_summary(findings::Vector{DiagnosticFinding})
    critical = count(f -> f.severity == :critical, findings)
    warning = count(f -> f.severity == :warning, findings)
    if critical > 0
        return "$critical critical issue(s), $warning warning(s). Fix the issue before using this result for conclusions."
    elseif warning > 0
        return "$warning warning(s). Inspect before trusting uncertainties or conclusions."
    end
    return "No major diagnostic issues detected by the current checks."
end

"""
    diagnose(result)

Return a `DiagnosticReport` for a fit result. Each finding carries a severity,
a code, numeric evidence, and a recommended action; the report's `summary`
reflects only the checks that ran.

For a `FitResult`, the report combines the findings recorded at fit time with
parameter-correlation, goodness-of-fit, and residual-pattern checks (largest
pull against a Bonferroni limit, a sign-runs test, and lag-1 autocorrelation).
Without observation uncertainties the residuals carry the unit of y: the
largest-pull check is skipped and, with `pvalue = NaN`, so are the p-value
checks; the scale-invariant sign and autocorrelation checks still run.
For any other result with a `diagnostics` field, such as a
`LikelihoodFitResult`, the residual-pattern checks are omitted because there
are no x-y residuals; the correlation check runs only when the result has a
`param_correlation` field, and the goodness-of-fit checks only when its
`stats` is a `FitStatistics`. A result without a `diagnostics` field throws an
`ArgumentError`.
"""
function diagnose(result::FitResult)
    findings = DiagnosticFinding[]
    append!(findings, result.diagnostics.findings)
    append!(findings, _parameter_correlation_findings(result))
    append!(findings, _local_covariance_risk_findings(findings))
    append!(findings, _goodness_of_fit_findings(result.stats))
    append!(findings, _xy_diagnostic_findings(result))
    findings = _sort_findings(_deduplicate_findings(findings))
    return DiagnosticReport(findings, _diagnostic_summary(findings))
end

function diagnose(result)
    hasproperty(result, :diagnostics) || throw(ArgumentError("diagnose expects a fit result with diagnostics"))
    findings = copy(result.diagnostics.findings)
    if hasproperty(result, :param_correlation)
        append!(findings, _parameter_correlation_findings(result))
    end
    append!(findings, _local_covariance_risk_findings(findings))
    if hasproperty(result, :stats) && result.stats isa FitStatistics
        append!(findings, _goodness_of_fit_findings(result.stats))
    end
    findings = _sort_findings(_deduplicate_findings(findings))
    return DiagnosticReport(findings, _diagnostic_summary(findings))
end

function _diagnostic_report_lines(report::DiagnosticReport)
    lines = String["Fit diagnosis", report.summary]
    if isempty(report.findings)
        push!(lines, "No action required by the current diagnostic checks.")
        return lines
    end

    for finding in report.findings
        push!(lines, "")
        push!(lines, "[$(uppercase(String(finding.severity)))] $(finding.title)")
        push!(lines, "  evidence: $(finding.evidence)")
        push!(lines, "  action: $(finding.recommendation)")
    end
    return lines
end

"""
    diagnose_text(report::DiagnosticReport)
    diagnose_text(result)

Render structured diagnostics as plain text. Passing a fit result first calls
`diagnose(result)`. Use this for terminal output, notebook logs, and
documentation snapshots where Makie should not be required.
"""
function diagnose_text(report::DiagnosticReport)
    return join(_diagnostic_report_lines(report), "\n")
end

diagnose_text(result) = diagnose_text(diagnose(result))

function Base.show(io::IO, report::DiagnosticReport)
    print(io, diagnose_text(report))
end

function _diagnostic_status(findings::Vector{DiagnosticFinding})
    any(f -> f.severity == :critical, findings) && return :stop
    any(f -> f.severity == :warning, findings) && return :review
    return :ok
end

function _diagnostic_status_label(status::Symbol)
    status == :ok && return "ok - no immediate issue"
    status == :review && return "review - inspect diagnostics"
    status == :stop && return "critical - fix before use"
    return string(status)
end

function _severity_counts(findings::Vector{DiagnosticFinding})
    counts = Dict(:critical => 0, :warning => 0, :info => 0)
    for finding in findings
        counts[finding.severity] = get(counts, finding.severity, 0) + 1
    end
    return counts
end

function _action_key(action::String)
    return lowercase(strip(action))
end

function _diagnostic_next_actions(findings::Vector{DiagnosticFinding}; max_actions::Int)
    max_actions >= 0 || throw(DomainError(max_actions, "max_actions must be non-negative"))
    max_actions == 0 && return String[]
    actions = String[]
    seen = Set{String}()
    for finding in _sort_findings(findings)
        key = _action_key(finding.recommendation)
        key in seen && continue
        push!(seen, key)
        push!(actions, finding.recommendation)
        length(actions) >= max_actions && break
    end
    return actions
end

"""
    diagnostic_dashboard(result_or_report; max_actions=5)

Create a compact dashboard from `diagnose(...)` findings. The dashboard does
not add new statistical tests; it summarizes the current findings into a lab
workflow status and prioritized next actions. `max_actions` limits the number
of prioritized next actions; duplicate recommendations are dropped and higher
severities come first.

The `status` field of the returned dashboard is:

- `:ok`: no current warnings or critical findings,
- `:review`: warnings exist and should be inspected before using the result,
- `:stop`: at least one critical finding exists and must be fixed before the
  result is used for conclusions.
"""
function diagnostic_dashboard(report::DiagnosticReport; max_actions::Int=5)
    return DiagnosticDashboard(
        report,
        _diagnostic_status(report.findings),
        _severity_counts(report.findings),
        _diagnostic_next_actions(report.findings; max_actions=max_actions),
    )
end

diagnostic_dashboard(result; max_actions::Int=5) =
    diagnostic_dashboard(diagnose(result); max_actions=max_actions)

function _diagnostic_dashboard_lines(dashboard::DiagnosticDashboard)
    counts = dashboard.severity_counts
    lines = String[
        "Fit diagnostic dashboard",
        "status = $(_diagnostic_status_label(dashboard.status))",
        "critical = $(get(counts, :critical, 0)), warning = $(get(counts, :warning, 0)), info = $(get(counts, :info, 0))",
        dashboard.report.summary,
    ]

    if isempty(dashboard.next_actions)
        push!(lines, "No next action required by the current diagnostic checks.")
        return lines
    end

    push!(lines, "")
    push!(lines, "Next actions:")
    for (i, action) in enumerate(dashboard.next_actions)
        push!(lines, "  $i. $action")
    end
    return lines
end

"""
    diagnostic_dashboard_text(dashboard::DiagnosticDashboard)
    diagnostic_dashboard_text(result; max_actions=5)

Render a compact diagnostic dashboard as plain text. The output contains an
overall status, severity counts, and prioritized next actions. `max_actions`
is forwarded to `diagnostic_dashboard`.
"""
diagnostic_dashboard_text(dashboard::DiagnosticDashboard) =
    join(_diagnostic_dashboard_lines(dashboard), "\n")

diagnostic_dashboard_text(result; max_actions::Int=5) =
    diagnostic_dashboard_text(diagnostic_dashboard(result; max_actions=max_actions))

function Base.show(io::IO, dashboard::DiagnosticDashboard)
    print(io, diagnostic_dashboard_text(dashboard))
end

"""
    _diagnostic_values(result::FitResult, kind::Symbol)

Renderer-independent data for one diagnostic kind (`:residual`, `:pull`, or
`:ratio`): coordinates, values, marginal error bars (or `nothing`), a panel
title, an axis label, and the reference-line value (0.0, or 1.0 for `:ratio`).
The `:pull` kind reuses only the observation part of the stored whitened
residual vector, labelled "whitened residuals" because the entries are not
per-point pulls under correlated covariance; auxiliary parameter constraints
are not additional measurement points.
"""
function _diagnostic_values(result::FitResult, kind::Symbol)
    x, yhat = result.problem.x, result.model_y
    if kind == :residual
        values = result.residuals
        errors = _yerror_for_plot(result.problem, result.params)
        _validate_diagnostic_plot_values(kind, x, values, errors)
        return x, values, errors, "Residuals", "y - fit", 0.0
    elseif kind == :pull
        values = view(result.weighted_residuals, 1:length(x))
        _validate_diagnostic_plot_values(kind, x, values, nothing)
        return x, values, nothing, "Whitened residuals", "whitened residual", 0.0
    elseif kind == :ratio
        all(isfinite, yhat) || throw(ArgumentError("ratio diagnostic requires finite model predictions"))
        all(!iszero, yhat) || throw(ArgumentError("ratio diagnostic is undefined when a model prediction is zero"))
        ratio = result.problem.y ./ yhat
        yerr = _yerror_for_plot(result.problem, result.params)
        ratio_err = yerr === nothing ? nothing : yerr ./ abs.(yhat)
        _validate_diagnostic_plot_values(kind, x, ratio, ratio_err)
        return x, ratio, ratio_err, "Ratio", "data / fit", 1.0
    end
    throw(ArgumentError("diagnostic plot kind must be :residual, :pull, or :ratio"))
end

function _validate_diagnostic_plot_values(kind::Symbol, x, values, errors)
    all(isfinite, x) || throw(ArgumentError("diagnostic plot x values must be finite"))
    all(isfinite, values) || throw(ArgumentError("$(kind) diagnostic values must be finite"))
    if errors !== nothing
        all(isfinite, errors) || throw(ArgumentError("$(kind) diagnostic errors must be finite"))
        all(>=(0.0), errors) || throw(DomainError(errors, "$(kind) diagnostic errors must be non-negative"))
    end
    return nothing
end
