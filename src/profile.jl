# Profile likelihood: the cost minimized over all other parameters. An interval or a
# region contains the values whose cost exceeds the minimum by less than a threshold.
# Both are found by the same search along a straight line of the parameters held.

function _require_success(result::FitResult)
    SciMLBase.successful_retcode(result) && return nothing
    throw(ArgumentError("the fit did not succeed, so there are no intervals: $(result.message)"))
end

"""
Rise of `-2 log L` that bounds a region for `d` parameters at confidence `level`. If the
size of the errors was estimated from few points, the F distribution accounts for that.
"""
function _threshold(result::FitResult, level, d)
    0 < level < 1 || throw(DomainError(level, "level must lie between 0 and 1"))
    return result.problem.scale_known ? quantile(Chisq(d), level) : d * quantile(FDist(d, result.ndf), level)
end

"""Position of a parameter among the free ones."""
function _free_index(result::FitResult, key)
    parameters = result.problem.parameters
    i = _index(parameters.names, key)
    j = findfirst(==(i), parameters.free)
    j === nothing && throw(ArgumentError("$(parameters.names[i]) was held fixed and has no uncertainty"))
    return j
end

"""Minimum over the other parameters, starting at `guess`, with those numbered `held` kept there."""
function _refit(result::FitResult, guess::Vector{Float64}, held)
    problem, parameters = result.problem, result.problem.parameters
    others = setdiff(eachindex(guess), held)
    isempty(others) && return _objective(problem, guess), guess
    isfinite(_objective(problem, guess)) || return Inf, guess
    reduced = Parameters(parameters.names, parameters.shape, _expand(parameters, guess),
        parameters.free[others], parameters.lower[others], parameters.upper[others])
    minimum = _minimize(FitProblem(reduced, problem.data, problem.terms, problem.scale_known, problem.autodiff),
        guess[others], 500, result.minimum.unit[others]; near=true)
    q = copy(guess)
    q[others] = minimum.q
    # Other parameters may become undetermined on the way, for example the position of
    # a peak without height. The cost is still right.
    return (minimum.distance <= 10TOLERANCE ? minimum.cost : NaN), q
end

"""
The line `t -> origin + t * direction` in the parameters `held`. The others are fitted.
Their start is on the line through the previous point, on the line that is exact for a
linear model, or at the origin, whichever has the lowest cost. The origin is the best fit or
a point with the least cost for some of the parameters held.
"""
struct Line
    result::FitResult
    held::Vector{Int}
    origin::Vector{Float64}
    cost::Float64                 # at the origin
    direction::Vector{Float64}
    previous::Vector{Float64}     # direction to the previous point
    limit::Float64                # largest t inside the bounds
end

function Line(result::FitResult, held, direction, q=result.minimum.q, cost=result.minimum.cost)
    C = result.minimum.inverse
    full = zeros(length(q))
    full[held] = direction
    others = setdiff(eachindex(q), held)
    if !any(result.minimum.active[held])
        full[others] = C[others, held] * (C[held, held] \ direction)
    end
    (; lower, upper) = result.problem.parameters
    limit = minimum(held) do j
        d = full[j]
        d > 0 ? (upper[j] - q[j]) / d : d < 0 ? (lower[j] - q[j]) / d : Inf
    end
    return Line(result, held, q, cost, full, copy(full), limit)
end

"""
Square root of the rise of the profiled cost from the origin to `t`, which is proportional to
`t` in a linear model.
"""
function _rise!(line::Line, t)
    (; result, held, origin) = line
    (; lower, upper) = result.problem.parameters
    best = result.minimum
    alone = zeros(length(origin))
    alone[held] = line.direction[held]
    guesses = [clamp.(origin .+ t .* d, lower, upper) for d in (line.previous, line.direction, alone)]
    if all(guess -> isinf(_objective(result.problem, guess)), guesses)
        # The model may still have values here if the other parameters move first.
        others = setdiff(eachindex(origin), held)
        append!(guesses, [_with(guess, j => clamp(guess[j] + side * best.unit[j], lower[j], upper[j]))
            for guess in guesses for j in others for side in (-1, 1)])
    end
    cost, q = _refit(result, argmin(guess -> _objective(result.problem, guess), guesses), held)
    isfinite(cost) || return cost
    cost - best.cost > -0.01result.scale || error("the profile found a better fit than the result; fit again with ",
        "start=$(_expand(result.problem.parameters, q))")
    others = setdiff(eachindex(q), held)
    line.previous[others] = (q[others] .- origin[others]) ./ t
    return sqrt(max(cost - line.cost, 0.0) / result.scale)
end

"""The `t` at which the rise reaches `target`; the limit of the line if it does not, `NaN` if refits fail there."""
function _crossing!(line::Line, target, step)
    # Rise at the largest t known to lie inside and the smallest known to lie outside.
    inside, outside = (0.0, 0.0), (Inf, Inf)
    previous, t = inside, min(step, line.limit)
    for iteration in 1:50
        rise = _rise!(line, t)
        abs(rise - target) <= 1e-6target && return t
        if rise < target
            (t == line.limit || t > 1e6step) && return line.limit
            inside = (t, rise)
        else
            outside = (t, rise)      # also if the model or the refit fails, to search closer to the best fit
        end
        # At a jump the model ends, which is a limit, or a refit has gone wrong, which is none.
        outside[1] - inside[1] <= 1e-6step && return isinf(outside[2]) ? outside[1] : NaN
        # The secant is exact in a linear model. Without an outer end it may grow tenfold.
        secant = t + (target - rise) * (t - previous[1]) / (rise - previous[2])
        previous = (t, rise)
        t = if isinf(outside[1])
            min(secant > t ? min(secant, 10t) : 10t, line.limit)
        elseif inside[1] < secant < outside[1] && iteration % 5 != 0
            secant
        else
            (inside[1] + outside[1]) / 2
        end
    end
    return NaN
end

"""Profile interval of the free parameter number `j`."""
function _profile_interval(result::FitResult, j, threshold)
    (; q, unit, inverse) = result.minimum
    target = sqrt(threshold)
    sigma = inverse[j, j] > 0 ? sqrt(2result.scale * inverse[j, j]) : unit[j]
    ends = map((-1, 1)) do side
        t = _crossing!(Line(result, [j], [side * 1.0]), target, target * sigma)
        isnan(t) && @warn "a refit for the interval of $(result.problem.parameters.names[result.problem.parameters.free[j]]) did not converge"
        q[j] + side * t
    end
    return ends
end

struct ProfileResult
    name::Symbol
    best::Float64
    values::Vector{Float64}
    rise::Vector{Float64}         # of -2 log L above the minimum
    interval::Tuple{Float64, Float64}
    level::Float64
    threshold::Float64
end

struct ContourResult
    names::Tuple{Symbol, Symbol}
    best::Tuple{Float64, Float64}
    x::Vector{Float64}
    y::Vector{Float64}
    level::Float64
    threshold::Float64
end

"""
    profile(result, name; level=0.95, points=41)
    profile(result, name1, name2; level=0.95, points=72)

Profile likelihood of one parameter, or the confidence region of two.

At each value of the named parameters all others are fitted again. With one name the
result has the `values`, the `rise` of `-2 log L` above its minimum, and the `interval`
at `level`. The values reach a little beyond the interval. If the size of the errors was
estimated, the rise is that of the sum of squares divided by the estimated scale.

With two names `x` and `y` are points on the border of the region that contains both
true values with probability `level`; the ellipse of a linear model has the threshold 5.99
at 95 %. The region is found in slices: at values of `name1` between the ends of its profile, the range
of `name2`. A side on which the data give no limit is cut off, with a warning.
"""
function profile(result::FitResult, name::ParameterKey; level::Real=0.95, points::Integer=41)
    _require_success(result)
    points >= 3 || throw(DomainError(points, "points must be at least 3"))
    j, threshold = _free_index(result, name), _threshold(result, level, 1)
    interval = _profile_interval(result, j, threshold)
    parameters, best = result.problem.parameters, result.minimum.q[j]
    width = [isfinite(v) ? abs(v - best) : NaN for v in interval]
    all(isnan, width) && (width .= sqrt(threshold) * result.minimum.unit[j])
    width = [isnan(w) ? maximum(filter(!isnan, width)) : w for w in width]
    lo = max(best - 1.25width[1], parameters.lower[j])
    hi = min(best + 1.25width[2], parameters.upper[j])
    values = sort!([range(lo, hi; length=points - 1); best])
    rise = similar(values)
    for side in (-1, 1)
        line = Line(result, [j], [side * 1.0])
        for i in sort(findall(v -> side * (v - best) > 0, values); by=i -> abs(values[i] - best))
            rise[i] = _rise!(line, abs(values[i] - best))^2
        end
    end
    rise[values .== best] .= 0.0
    return ProfileResult(parameters.names[parameters.free[j]], best, values, rise, interval, level, threshold)
end

function profile(result::FitResult, name1::ParameterKey, name2::ParameterKey; level::Real=0.95, points::Integer=72)
    _require_success(result)
    points >= 8 || throw(DomainError(points, "points must be at least 8"))
    held, threshold = [_free_index(result, name1), _free_index(result, name2)], _threshold(result, level, 2)
    held[1] == held[2] && throw(ArgumentError("a region needs two different parameters"))
    (; q, cost, unit, inverse, active) = result.minimum
    names = Tuple(result.problem.parameters.names[result.problem.parameters.free[held]])
    x_ends, y_ends = [_region_ends(result, j, threshold) for j in held]
    # Standard error of the second parameter at a fixed value of the first, for the first step.
    sigma = any(active[held]) ? unit[held[2]] : sqrt(2result.scale / inv(inverse[held, held])[2, 2])
    slices = cld(points, 2) + 1
    # Dense near the ends, where the border of an ellipse is steep.
    positions = [cospi(i / (slices - 1)) for i in 0:(slices - 1)]
    x = [c > 0 ? q[held[1]] + c * (x_ends[2] - q[held[1]]) : q[held[1]] - c * (x_ends[1] - q[held[1]]) for c in positions]
    lower, upper = fill(NaN, slices), fill(NaN, slices)
    for side in (-1, 1)
        line = Line(result, held[1:1], [side * 1.0])
        for i in sort(findall(c -> side * c > 0 || c == 0 == side - 1, positions); by=i -> abs(positions[i]))
            t = abs(x[i] - q[held[1]])
            rise = t == 0 ? 0.0 : _rise!(line, t)
            isfinite(rise) || continue
            origin = t == 0 ? q : clamp.(q .+ t .* line.previous, result.problem.parameters.lower, result.problem.parameters.upper)
            rest = threshold - rise^2
            lower[i], upper[i] = map((-1, 1)) do direction
                rest > 1e-5threshold || return clamp(origin[held[2]], y_ends...)
                vertical = Line(result, held, [0.0, direction], origin, cost + rise^2 * result.scale)
                border = origin[held[2]] + direction * _crossing!(vertical, sqrt(rest), sqrt(rest) * sigma)
                return clamp(border, y_ends...)
            end
        end
    end
    any(isnan, [lower; upper]) && @warn "some refits for the region did not converge; their points are NaN"
    return ContourResult(names, Tuple(q[held]), [x; reverse(x); x[1]], [upper; reverse(lower); upper[1]], level, threshold)
end

"""
Ends of a region in one of its parameters. Without a limit it is cut off five standard errors
away, or farther, so that the region at 68.3 % still lies inside.
"""
function _region_ends(result::FitResult, j, threshold)
    q, ends = result.minimum.q[j], _profile_interval(result, j, threshold)
    all(isfinite, ends) && return ends
    name = result.problem.parameters.names[result.problem.parameters.free[j]]
    sigma = result.minimum.inverse[j, j] > 0 ? sqrt(2result.scale * result.minimum.inverse[j, j]) : result.minimum.unit[j]
    inner = _profile_interval(result, j, _threshold(result, 0.683, 2))
    width = max(5sigma, maximum(1.2abs(e - q) for e in (ends..., inner...) if isfinite(e); init=0.0))
    any(isinf, ends) && @warn "the data do not limit $name on both sides; the region is cut off there"
    return map((e, side) -> isfinite(e) ? e : q + side * width, ends, (-1, 1))
end
