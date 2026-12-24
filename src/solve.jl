# Two minimizers, one verdict. Sums of squares go to CurveFit.jl. A damped Newton method
# solves everything else, and finishes sums of squares whose minimum lies on a bound.
# Neither solver's own convergence claim is used: `_inspect` measures the distance to
# the minimum in standard errors.

const TOLERANCE = 1e-3      # allowed distance to the minimum, in standard errors
const ROUNDS = 3            # restarts with updated units before the next algorithm
const REFINEMENTS = 10      # halvings of the grid for integrals over bins

"""Local quadratic picture of Q at `q`."""
struct Minimum
    q::Vector{Float64}
    cost::Float64
    active::Vector{Bool}          # parameters resting on a bound
    distance::Float64             # to the minimum of the quadratic picture, in standard errors
    undetermined::Vector{Bool}    # parameters the data do not fix
    inverse::Matrix{Float64}      # inverse curvature; zero rows for active parameters
    unit::Vector{Float64}         # standard error of each parameter with the others held
    success::Bool
end

function _inspect(problem::FitProblem, q::Vector{Float64}, unit::Vector{Float64})
    k = length(q)
    steps = _steps(problem, q, unit)
    g, H = _curvatures(problem, q, steps)
    cost = _objective(problem, q)
    if !(all(isfinite, g) && all(isfinite, H))
        return Minimum(q, cost, falses(k), Inf, trues(k), fill(NaN, k, k), unit, false)
    end
    active = _active(q, g, steps)
    F = findall(!, active)
    noise = _derivative_noise(problem.autodiff, steps)
    # A product J'J is exact to rounding. A Hessian also contains the remaining gradient.
    flat = max(all(term -> term isa Union{GaussianTerm, ErrorsInXTerm, PriorTerm}, problem.terms) ? 1e-13 : 1e-10, noise^2)
    inverse, undetermined = zeros(k, k), falses(k)
    inverse[F, F], undetermined[F], weakest = _pseudoinverse(H[F, F], flat)
    for j in F
        undetermined[j] |= !_rises(problem, q, cost, j, steps)
    end
    scale = _scale(problem, cost, length(F))
    distance = sqrt(max(dot(g, inverse, g), 0.0) / 2scale)
    # Rounding limits how well the minimum can be located.
    success = !any(undetermined) && distance <= max(TOLERANCE, noise / sqrt(weakest), sqrt(16eps() * abs(cost) / scale))
    return Minimum(q, cost, active, distance, undetermined, inverse, unit, success)
end

_active(q, g, steps) = @. (q <= steps.lower && g > 0) || (q >= steps.upper && g < 0)

"""
Inverse of a curvature matrix on the directions with curvature above `flat` times the
largest, the parameters that take part in the others, and the smallest curvature kept.
"""
function _pseudoinverse(M::Matrix{Float64}, flat)
    s = [M[j, j] > 0 ? inv(sqrt(M[j, j])) : 1.0 for j in axes(M, 1)]
    E = eigen(Symmetric(s .* M .* s'))
    good = E.values .> flat * maximum(abs, E.values; init=1.0)
    V = s .* E.vectors[:, good]
    return Matrix(Symmetric(V * Diagonal(inv.(E.values[good])) * V')), vec(any(abs.(E.vectors[:, .!good]) .> 1e-6; dims=2)),
        minimum(E.values[good]; init=1.0)
end

# One standard error away the cost must have risen by about 1. It does not at a saddle
# point, or where a parameter runs to infinity and the curvature vanishes.
function _rises(problem::FitProblem, q, cost, j, steps::Steps)
    scale = _scale(problem, cost, 0)
    return all((-1, 1)) do side
        moved = q[j] + side * steps.unit[j]
        steps.lower[j] <= moved <= steps.upper[j] || return true
        return _objective(problem, _with(q, j => moved)) - cost > 1e-4 * scale
    end
end

"""
Factor between Q and -2 log L: 1, or chi2/ndf if the size of the errors is unknown. For
nearly exact data it does not fall below errors of 1e-9 of the values, where rounding begins.
"""
function _scale(problem::FitProblem, cost, k)
    problem.scale_known && return 1.0
    n = sum(_nobs, problem.terms)
    n > k || return NaN
    return max(cost / (n - k), 1e-18 * sum(term -> sum(abs2, _whiten(term.noise, term.y)), problem.terms) / n)
end

function _steps(problem::FitProblem, q::Vector{Float64}, unit::Vector{Float64})
    scale = problem.scale_known ? 1.0 : _scale(problem, _objective(problem, q), 0)
    magnitude = max(maximum(abs.(q) ./ unit), maximum(_magnitude, problem.terms) / sqrt(scale))
    return Steps(unit, isfinite(magnitude) ? magnitude : 1.0, problem.parameters.lower, problem.parameters.upper)
end

# Standard error of each parameter with the others held: its natural unit. `guess` sets
# the steps of differences, so it must come from an earlier estimate, never from a
# fitted value that may be close to zero by accident.
function _units(problem::FitProblem, q::Vector{Float64}, guess::Vector{Float64})
    curvature = _diagonal_curvature(problem, q, _steps(problem, q, guess))
    scale = problem.scale_known ? 1.0 : _scale(problem, _objective(problem, q), 0)
    return [isfinite(c) && c != 0 ? sqrt(scale / abs(c)) : NaN for c in curvature]
end

_guess(start) = [v == 0 ? 1.0 : abs(v) for v in start]

# Differences see nothing if the first step is wider than a peak or below rounding. Then
# other step sizes are tried, alternately smaller and larger.
function _start_units(problem::FitProblem, start::Vector{Float64})
    guess = _guess(start)
    unit = _units(problem, start, guess)
    problem.autodiff isa AutoForwardDiff && return ifelse.(isnan.(unit), guess, unit)
    for power in (-2, 2, -4, 4, -6, 6, -8, 8, -10, 10, -12, 12, -15, 15)
        any(isnan, unit) || break
        trial = _units(problem, start, ifelse.(isnan.(unit), guess .* exp10(power), unit))
        unit = ifelse.(isnan.(unit), trial, unit)
    end
    unseen = isnan.(unit)
    unit = ifelse.(unseen, guess, unit)
    for _ in 1:20
        better = _units(problem, start, unit)
        better = ifelse.(unseen, guess, ifelse.(isnan.(better), unit ./ 10, better))
        settled = all(@. unit / 2 < better < 2unit)
        unit = better
        settled && break
    end
    return unit
end

function _diagonal_curvature(problem::FitProblem, q, steps)
    any(term -> term isa CostTerm, problem.terms) && return diag(_curvatures(problem, q, steps)[2]) ./ 2
    return vec(sum(abs2, _stacked_jacobian(problem, q, steps); dims=1))
end

_stacked_residual(problem, q) =
    (p = _expand(problem.parameters, q); reduce(vcat, [_residual(t, _mean(t, p)) for t in problem.terms]))
function _stacked_jacobian(problem, q, steps)
    blocks = map(problem.terms) do term
        mean = z -> _mean(term, _expand(problem.parameters, z))
        _residual_jacobian(term, mean(q), _jacobian(problem.autodiff, mean, q, steps))
    end
    return reduce(vcat, blocks)
end

"""Least squares by CurveFit.jl, in parameters scaled to unit standard error."""
function _least_squares(problem::FitProblem, q::Vector{Float64}, unit::Vector{Float64}, algorithm, maxiters)
    # The annotation gives both closures one concrete type, so that CurveFit.jl is compiled once.
    size::Float64 = problem.scale_known ? 1.0 : sqrt(_scale(problem, _objective(problem, q), 0))
    n = sum(_nobs, problem.terms)
    # CurveFit.jl does not see the bounds. A step across one counts as failed.
    function residual(u, _)
        z = u .* unit
        inside = all(problem.parameters.lower .<= z .<= problem.parameters.upper)
        return inside ? _stacked_residual(problem, z) ./ size : fill(NaN, n)
    end
    jacobian(u, _) = _stacked_jacobian(problem, u .* unit, _steps(problem, u .* unit, unit)) .* unit' ./ size
    f = NonlinearFunction{false}(residual; jac=jacobian)
    return solve(NonlinearCurveFitProblem(f, q ./ unit, [0.0]), algorithm; maxiters, STOPPING...).u .* unit
end

"""Newton's method with adaptive damping; steps stay inside the bounds."""
function _newton(problem::FitProblem, q::Vector{Float64}, unit, _, maxiters)
    cost, unit, damping, growth = _objective(problem, q), copy(unit), 1e-3, 2.0
    for _ in 1:maxiters
        steps = _steps(problem, q, unit)
        g, H = _curvatures(problem, q, steps)
        all(isfinite, g) && all(isfinite, H) || return q
        F = findall(!, _active(q, g, steps))
        isempty(F) && return q
        s = [H[j, j] > 0 ? sqrt(2 / H[j, j]) : unit[j] for j in F]
        scaled = s .* H[F, F] .* s'
        all(isfinite, scaled) || return q
        E = eigen(Symmetric(scaled))
        c = E.vectors' * (s .* g[F])
        while true
            shift = max(damping, damping - 1.001minimum(E.values))
            full = copy(q)
            full[F] .-= s .* (E.vectors * (c ./ (E.values .+ shift)))
            trial = clamp.(full, steps.lower, steps.upper)
            step = trial .- q
            predicted = -(dot(g, step) + dot(step, H, step) / 2)
            # 1e-10 in units of -2 log L is a step of 1e-5 standard errors.
            negligible = predicted <= max(16eps() * abs(cost), 1e-10 * _scale(problem, cost, 0))
            # A step cut off at a bound may point uphill; a shorter one does not.
            negligible && trial == full && return q
            trial_cost = _objective(problem, trial)
            ratio = negligible ? -Inf : (cost - trial_cost) / predicted
            if ratio > 1e-4
                q, cost = trial, trial_cost
                unit[F] = s .* sqrt(_scale(problem, cost, 0))
                damping, growth = max(damping * max(0.1, 1 - (2ratio - 1)^3), 1e-14), 2.0
                break
            end
            damping, growth = damping * growth, 2growth
            damping > 1e20 && return q
        end
    end
    return q
end

# A least-squares solver only approaches a bound. Points next to one are put on it.
function _snap(problem::FitProblem, q, unit)
    (; lower, upper) = problem.parameters
    near = @. ifelse(abs(q - lower) < 1e-6unit, lower, ifelse(abs(q - upper) < 1e-6unit, upper, q))
    return near != q && _objective(problem, near) <= _objective(problem, q) ? near : q
end

# Stop after several steps in a row shorter than 1e-5 standard errors. A rejected step has length
# zero, so one is not enough; the default of 32 costs many more model calls.
const STOPPING = (abstol=1e-5,
    termination_condition=AbsNormSafeBestTerminationMode(norm; max_stalled_steps=8))

# Of the methods in CurveFit.jl, TrustRegion needs the fewest model calls. Both are named
# because compiling the candidates of the default takes minutes.
const TRUST_REGION, LEVENBERG_MARQUARDT = (_least_squares, TrustRegion()), (_least_squares, LevenbergMarquardt())
const NEWTON = (_newton, nothing)

"""
Minimize from `start` by one method after the other until `_inspect` accepts the result. With
`near=true` the start is close to the minimum, where Newton's method is fastest.
"""
function _minimize(problem::FitProblem, start::Vector{Float64}, maxiters, start_unit=_start_units(problem, start); near=false)
    best, best_unit, best_cost = nothing, start_unit, _objective(problem, start)
    sum_of_squares = all(term -> term isa ResidualTerm, problem.terms)
    methods = !sum_of_squares ? (NEWTON,) : near ? (NEWTON, TRUST_REGION, LEVENBERG_MARQUARDT) :
        (TRUST_REGION, NEWTON, LEVENBERG_MARQUARDT)
    for (step, algorithm) in methods
        q, unit = step === _newton ? (best === nothing ? start : best.q, best_unit) : (start, start_unit)
        for _ in 1:ROUNDS
            q = _snap(problem, step(problem, q, unit, algorithm, maxiters), unit)
            all(isfinite, q) && isfinite(_objective(problem, q)) || break
            updated = _units(problem, q, unit)
            unit = ifelse.(isnan.(updated), unit, updated)
            minimum = _inspect(problem, q, unit)
            (minimum.success || minimum.cost < best_cost) && ((best, best_unit, best_cost) = (minimum, unit, minimum.cost))
            minimum.success && return minimum
        end
    end
    return best === nothing ? _inspect(problem, start, start_unit) : best
end

"""
    solve(problem::FitProblem; start=nothing, maxiters=500) -> FitResult

Minimize the cost of `problem`. `start` replaces the starting values, for example
to finish a fit found by another minimizer. Held parameters keep their value from `p0`, and
values outside the bounds are moved to the bound. Without `start`, a fit with errors in `x` or
relative errors is preceded by one with constant errors in `y` only. `maxiters` limits the
iterations of one attempt; an attempt without success is repeated a few times, also with
other methods.

`result.retcode` is `ReturnCode.Success` only if the result is within 1e-3 standard
errors of a stationary point of the cost (or within rounding error), and if the data
determine every free parameter. This is checked separately and does not rely on the
solver's own report.
"""
function solve(problem::FitProblem; start=nothing, maxiters::Integer=500)
    parameters = problem.parameters
    p = start === nothing ? parameters.start : _parameter_values(parameters, start)
    q = clamp.(p[parameters.free], parameters.lower, parameters.upper)
    start === nothing || _check_start(problem, q)
    if start === nothing && any(term -> term isa Union{ErrorsInXTerm, RelativeNoiseTerm}, problem.terms)
        first = _minimize(_with_terms(problem, map(_simplified, problem.terms)), q, maxiters).q
        isfinite(_objective(problem, first)) && (q = first)
    end
    minimum = _minimize(problem, q, maxiters)
    for _ in 1:REFINEMENTS
        terms = map(term -> _refine(term, _expand(parameters, minimum.q)), problem.terms)
        all(terms .=== problem.terms) && return FitResult(problem, minimum, true)
        problem = _with_terms(problem, terms)
        minimum = _minimize(problem, isfinite(_objective(problem, minimum.q)) ? minimum.q : q, maxiters)
    end
    return FitResult(problem, minimum, false)
end

_with_terms(problem::FitProblem, terms) =
    FitProblem(problem.parameters, problem.data, terms, problem.scale_known, problem.autodiff)

"""
    fit(model, p0, data; maxiters=500, kwargs...) -> FitResult
    fit(models, p0, datasets; ...)
    fit(cost::CustomCost, p0; ...)

Fit `model(p, x)` to `data`, starting at `p0`. Equivalent to building a
[`FitProblem`](@ref) with `kwargs` and calling [`solve`](@ref).

```julia
line(p, x) = @. p.m * x + p.b
result = fit(line, (m=1.0, b=0.0), XYData(x, y; sigma_y=0.2))
```
"""
fit(model, p0, data::FitData; kwargs...) = _fit((model, p0, data); kwargs...)
fit(models::AbstractVector, p0, data::AbstractVector{<:FitData}; kwargs...) = _fit((models, p0, data); kwargs...)
fit(cost::CustomCost, p0; kwargs...) = _fit((cost, p0); kwargs...)
_fit(arguments; maxiters::Integer=500, kwargs...) = solve(FitProblem(arguments...; kwargs...); maxiters)

function _explain_call(io, error, _, _)
    XYData in (error.f, get(error.args, 2, nothing)) && print(io,
        "\nThe uncertainties are called sigma_y and sigma_x, for example XYData(x, y; sigma_y=0.2).")
    error.f in (plot_fit, plot_fit!, plot_profile, plot_theme) && isempty(methods(error.f)) &&
        print(io, "\nPlots need a Makie backend. Run `using CairoMakie` first.")
    error.f === fit || return
    print(io, "\nUse fit(model, p0, XYData(x, y; sigma_y=...)) with p0 = (a=1.0,) (note the comma) or a vector. ",
        "Several data sets need one model each: fit([f, g], p0, [data1, data2]).")
end
