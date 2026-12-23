# Two minimizers, one verdict. Sums of squares go to CurveFit.jl; anything else to a
# Newton step with adaptive damping. Neither solver's own convergence claim is used:
# `_inspect` measures the distance to the minimum in standard errors.

const TOLERANCE = 1e-3      # allowed distance to the minimum, in standard errors
const FLAT = 1e-10          # smaller relative curvature means that a direction is undetermined
const ROUNDS = 3            # restarts with updated units before the next algorithm
const REFINEMENTS = 10      # halvings of the grid for integrals over bins

"""Local quadratic picture of Q at `q`, in parameters scaled to unit curvature."""
struct Minimum
    q::Vector{Float64}
    cost::Float64
    active::Vector{Bool}          # parameters resting on a bound
    distance::Float64             # to the minimum of the quadratic picture, in standard errors
    undetermined::Vector{Bool}    # parameters the data do not fix
    inverse::Matrix{Float64}      # inverse curvature; zero rows for active parameters
    success::Bool
end

function _inspect(problem::FitProblem, q::Vector{Float64}, sigma::Vector{Float64})
    k = length(q)
    lower, upper = problem.parameters.lower[problem.parameters.free], problem.parameters.upper[problem.parameters.free]
    g, H = _curvatures(problem, q, sigma)
    cost = _objective(problem, q)
    if !(all(isfinite, g) && all(isfinite, H))
        return Minimum(q, cost, falses(k), Inf, trues(k), fill(NaN, k, k), false)
    end
    active = @. (q <= lower && g > 0) || (q >= upper && g < 0)
    F = findall(!, active)
    inverse, undetermined = zeros(k, k), falses(k)
    inverse[F, F], undetermined[F] = _pseudoinverse(H[F, F])
    rise = dot(g, inverse, g) / 2 / _scale(problem, cost, length(F))
    # For nearly exact data rounding is larger than TOLERANCE. Differences over 1e-3
    # standard errors amplify it by about that factor.
    precision = problem.autodiff isa AutoFiniteDiff ? 1e-10 : 1e-13
    rounding = precision * maximum(abs.(q) ./ sigma)
    distance = sqrt(max(rise, 0.0))
    for j in F
        undetermined[j] |= !_rises(problem, q, cost, j, sigma[j], lower[j], upper[j])
    end
    success = !any(undetermined) && distance <= max(TOLERANCE, rounding)
    return Minimum(q, cost, active, distance, undetermined, inverse, success)
end

# One standard error away the cost must have risen by about 1. It does not at a saddle
# point, or where a parameter runs to infinity and the curvature vanishes.
function _rises(problem::FitProblem, q, cost, j, sigma, lower, upper)
    scale = _scale(problem, cost, 0)
    return all((-1, 1)) do side
        lower <= q[j] + side * sigma <= upper || return true
        return _objective(problem, _shift(q, j => side * sigma)) - cost > 1e-3 * scale
    end
end

"""Inverse on the directions with positive curvature, and which parameters lie in the others."""
function _pseudoinverse(M::Matrix{Float64})
    s = [M[j, j] > 0 ? inv(sqrt(M[j, j])) : 1.0 for j in axes(M, 1)]
    E = eigen(Symmetric(s .* M .* s'))
    good = E.values .> FLAT * maximum(abs, E.values; init=1.0)
    V = s .* E.vectors[:, good]
    return V * Diagonal(inv.(E.values[good])) * V', vec(any(abs.(E.vectors[:, .!good]) .> 1e-6; dims=2))
end

"""Factor between Q and -2 log L: 1, or chi2/ndf if the size of the errors is unknown."""
function _scale(problem::FitProblem, cost, k)
    problem.scale_known && return 1.0
    n = sum(_nobs, problem.terms)
    n > k || return NaN
    values = sqrt(sum(term -> sum(abs2, _whiten(term.noise, term.y)), problem.terms))
    return max(cost / (n - k), (10eps() * values)^2)
end

# Standard error of each parameter with the others held: its natural unit. `guess` sets
# the steps of finite differences, so it must come from an earlier estimate, never from
# a fitted value that may be close to zero by accident.
function _units(problem::FitProblem, q::Vector{Float64}, guess::Vector{Float64})
    scale = problem.scale_known ? 1.0 : _scale(problem, _objective(problem, q), 0)
    curvature = _diagonal_curvature(problem, q, guess)
    return [isfinite(c) && c > 0 ? sqrt(scale / c) : u for (c, u) in zip(curvature, guess)]
end

function _start_units(problem::FitProblem, start::Vector{Float64})
    guess = _units(problem, start, [v == 0 ? 1.0 : abs(v) for v in start])
    return problem.autodiff isa AutoFiniteDiff ? _units(problem, start, guess) : guess
end

function _diagonal_curvature(problem::FitProblem, q, sigma)
    any(term -> term isa CostTerm, problem.terms) && return diag(_curvatures(problem, q, sigma)[2]) ./ 2
    return vec(sum(abs2, _stacked_jacobian(problem, q, sigma); dims=1))
end

_stacked_residual(problem, q) =
    (p = _expand(problem.parameters, q); reduce(vcat, [_residual(t, _mean(t, p)) for t in problem.terms]))
function _stacked_jacobian(problem, q, sigma)
    blocks = map(problem.terms) do term
        mean = z -> _mean(term, _expand(problem.parameters, z))
        _residual_jacobian(term, mean(q), _jacobian(problem.autodiff, mean, q, sigma))
    end
    return reduce(vcat, blocks)
end

# Concrete callables, so that CurveFit.jl is compiled once for all models.
struct ScaledResidual
    problem::FitProblem
    unit::Vector{Float64}
    size::Float64
end
(r::ScaledResidual)(u, _) = _stacked_residual(r.problem, u .* r.unit) ./ r.size
struct ScaledJacobian
    problem::FitProblem
    unit::Vector{Float64}
    size::Float64
end
(J::ScaledJacobian)(u, _) = _stacked_jacobian(J.problem, u .* J.unit, J.unit) .* J.unit' ./ J.size

function _least_squares(problem::FitProblem, q::Vector{Float64}, unit, algorithm, maxiters)
    size = problem.scale_known ? 1.0 : sqrt(_scale(problem, _objective(problem, q), 0))
    f = NonlinearFunction{false}(ScaledResidual(problem, unit, size); jac=ScaledJacobian(problem, unit, size))
    free = problem.parameters.free
    lower, upper = problem.parameters.lower[free], problem.parameters.upper[free]
    u = if any(isfinite, lower) || any(isfinite, upper)
        _run(NonlinearCurveFitProblem(f, q ./ unit, [0.0]; lb=lower ./ unit, ub=upper ./ unit), algorithm, maxiters)
    else
        _run(NonlinearCurveFitProblem(f, q ./ unit, [0.0]), algorithm, maxiters)
    end
    return clamp.(u .* unit, lower, upper)
end

# Function barrier: with an abstract problem or algorithm type, inference walks through
# every algorithm of NonlinearSolve.jl and the package image grows a hundredfold.
_run(problem, algorithm, maxiters) = solve(problem, algorithm; maxiters).u::Vector{Float64}

"""Newton's method with adaptive damping; steps stay inside the bounds."""
function _newton(problem::FitProblem, q::Vector{Float64}, unit, _, maxiters)
    free = problem.parameters.free
    lower, upper = problem.parameters.lower[free], problem.parameters.upper[free]
    cost, unit, damping, growth = _objective(problem, q), copy(unit), 1e-3, 2.0
    for _ in 1:maxiters
        g, H = _curvatures(problem, q, unit)
        all(isfinite, g) && all(isfinite, H) || return q
        F = findall(j -> !((q[j] <= lower[j] && g[j] > 0) || (q[j] >= upper[j] && g[j] < 0)), eachindex(q))
        isempty(F) && return q
        for j in F
            H[j, j] > 0 && (unit[j] = sqrt(2 / H[j, j]))
        end
        s = unit[F]
        scaled = s .* H[F, F] .* s'
        all(isfinite, scaled) || return q
        E = eigen(Symmetric(scaled))
        c = E.vectors' * (s .* g[F])
        while true
            shift = max(damping, damping - 1.001minimum(E.values))
            step = zeros(length(q))
            step[F] = -s .* (E.vectors * (c ./ (E.values .+ shift)))
            trial = clamp.(q .+ step, lower, upper)
            step = trial .- q
            predicted = -(dot(g, step) + dot(step, H, step) / 2)
            predicted <= 16eps() * max(abs(cost), 1.0) && return q
            trial_cost = _objective(problem, trial)
            ratio = (cost - trial_cost) / predicted
            if ratio > 1e-4
                q, cost = trial, trial_cost
                damping, growth = max(damping * max(0.1, 1 - (2ratio - 1)^3), 1e-14), 2.0
                break
            end
            damping, growth = damping * growth, 2growth
            damping > 1e20 && return q
        end
    end
    return q
end

function _minimize(problem::FitProblem, start::Vector{Float64}, maxiters)
    sum_of_squares = all(term -> term isa ResidualTerm, problem.terms)
    # TrustRegion needs the fewest model calls; LevenbergMarquardt takes over where it stalls.
    stages = sum_of_squares ? ((_least_squares, TrustRegion()), (_least_squares, LevenbergMarquardt())) :
             ((_newton, nothing),)
    start_unit = _start_units(problem, start)
    best = _inspect(problem, start, start_unit)
    for (step, algorithm) in stages
        q, unit = start, start_unit
        for _ in 1:ROUNDS
            q = step(problem, q, unit, algorithm, maxiters)
            all(isfinite, q) && isfinite(_objective(problem, q)) || break
            unit = _units(problem, q, unit)
            q = _snap(problem, q, unit)
            minimum = _inspect(problem, q, unit)
            (minimum.success || minimum.cost < best.cost) && (best = minimum)
            minimum.success && return minimum
        end
    end
    return best
end

# CurveFit.jl approaches a bound without reaching it. Within 1e-3 standard errors the
# parameter is on the bound.
function _snap(problem::FitProblem, q::Vector{Float64}, unit)
    free = problem.parameters.free
    lower, upper = problem.parameters.lower[free], problem.parameters.upper[free]
    snapped = [x - lo <= TOLERANCE * u ? lo : hi - x <= TOLERANCE * u ? hi : x
               for (x, lo, hi, u) in zip(q, lower, upper, unit)]
    return isfinite(_objective(problem, snapped)) ? snapped : q
end

"""
    solve(problem::FitProblem; start=nothing, maxiters=500) -> FitResult

Minimize the cost of `problem`. `start` replaces the starting values, for example
to finish a fit found by another minimizer. Without it, a fit with errors in `x` or
relative errors is preceded by one with constant errors in `y` only.

`result.retcode` is `ReturnCode.Success` only if the result is within 1e-3 standard
errors of a stationary point of the cost (or within rounding error), and if the data determine every free
parameter. This is checked separately and does not rely on the solver's own report.
"""
function solve(problem::FitProblem; start=nothing, maxiters::Integer=500)
    parameters = problem.parameters
    p = start === nothing ? parameters.start : _parameter_values(parameters, start)
    q = clamp.(p[parameters.free], parameters.lower[parameters.free], parameters.upper[parameters.free])
    if start === nothing && any(term -> term isa Union{ErrorsInXTerm, RelativeNoiseTerm}, problem.terms)
        first = _minimize(_with_terms(problem, map(_simplified, problem.terms)), q, maxiters).q
        isfinite(_objective(problem, first)) && (q = first)
    end
    start === nothing || _check_start(problem, q)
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

function _explain_fit(io, error, _, _)
    error.f === fit || return
    print(io, "\nUse fit(model, p0, XYData(x, y; sigma_y=...)) with p0 = (a=1.0,) (note the comma) or a vector. ",
        "Several data sets need one model each: fit([f, g], p0, [data1, data2]).")
end
