struct BootstrapResult
    result::FitResult
    samples::Matrix{Float64}      # (free parameter, sample)
    scales::Vector{Float64}       # estimated size of the errors of each sample, 1 if known
    failed::Int
end

"""
    parametric_bootstrap(result; samples=1000, rng=Random.default_rng())

Simulate the experiment `samples` times with the fitted parameters as truth, fit
each simulated data set, and return the fitted parameters. `confint` of the result
gives intervals that do not rely on the shape of the likelihood; `samples` has one
column per successful fit and one row per free parameter, `failed` counts the others.

All data are simulated with their stated errors, including values from priors. This
is not possible for a [`CustomCost`](@ref), for [`EventData`](@ref) without a domain, and
for a prior with different uncertainties on the two sides.
"""
function parametric_bootstrap(result::FitResult; samples::Integer=1000, rng::AbstractRNG=default_rng())
    _require_success(result)
    samples >= 2 || throw(DomainError(samples, "samples must be at least 2"))
    problem, best = result.problem, result.minimum
    simulate = [_simulator(term, result.values, result.scale) for term in problem.terms]
    fits = map(1:samples) do _
        simulated = _with_terms(problem, Term[draw(rng) for draw in simulate])
        isfinite(_objective(simulated, best.q)) || return nothing
        minimum = _minimize(simulated, best.q, 500, best.unit; near=true)
        minimum.success || return nothing
        return minimum.q, _scale(simulated, minimum.cost, length(best.q) - count(minimum.active))
    end
    good = filter(!isnothing, fits)
    isempty(good) && error("none of the simulated data sets could be fitted")
    return BootstrapResult(result, reduce(hcat, first.(good)), last.(good), samples - length(good))
end

"""
    confint(bootstrap; level=0.95)
    confint(bootstrap, name; level=0.95)

Intervals from a [`parametric_bootstrap`](@ref): quantiles of the simulated fits. If the
size of the errors was estimated, the deviation of each simulated fit is first scaled to
the size estimated from the data, which makes the interval exact for linear models.

The simulation takes the fitted values as the truth. If a parameter was fitted to its
bound, for example a count rate of zero, that gives no limit; use `confint(result)`.
"""
function confint(bootstrap::BootstrapResult; level::Real=0.95)
    return _each_parameter(j -> _confint(bootstrap, j, level), bootstrap.result.problem.parameters)
end
confint(bootstrap::BootstrapResult, name::ParameterKey; level::Real=0.95) =
    _confint(bootstrap, _free_index(bootstrap.result, name), level)

function _confint(bootstrap::BootstrapResult, j, level)
    0 < level < 1 || throw(DomainError(level, "level must lie between 0 and 1"))
    (; result, samples, scales, failed) = bootstrap
    failed > 0.05size(samples, 2) &&
        @warn "$failed simulated fits failed; intervals from the remaining $(size(samples, 2)) may be too narrow"
    result.minimum.active[j] &&
        @warn "the parameter was fitted to its bound, so the bootstrap gives no limit; use confint(result)"
    (; lower, upper) = result.problem.parameters
    best = result.minimum.q[j]
    values = @. clamp(best + (samples[j, :] - best) * sqrt(result.scale / scales), lower[j], upper[j])
    return Tuple(quantile(values, [(1 - level) / 2, (1 + level) / 2]))
end

# `_simulator(term, p, scale)` returns a function that draws the same kind of term with new data.
_simulator(term::Term, p, scale) = throw(ArgumentError(
    "a bootstrap needs a description of how the data arise; it is not possible for a CustomCost or for EventData without a domain"))

function _simulator(term::GaussianTerm, p, scale)
    mean, draw = _mean(term, p), _noise_simulator(term.noise, length(term.y), scale)
    return rng -> GaussianTerm(term.model, term.x, mean .+ draw(rng), term.noise)
end

# The true x are estimated by moving each measured point towards the curve.
function _simulator(term::ErrorsInXTerm, p, scale)
    m = _mean(term, p)
    _, slope = _split(term, m)
    pull = _factor(term, slope)' \ _residual(term, m)
    x = term.x .+ _times(term.variance_x, slope .* pull)
    y = term.model(p, x)
    n = length(y)
    draw_y, draw_x = _noise_simulator(term.noise, n, scale), _noise_simulator(_noise(term.variance_x), n, scale)
    return rng -> ErrorsInXTerm(term.model, x .+ draw_x(rng), y .+ draw_y(rng), term.noise,
        term.variance_y, term.variance_x, term.autodiff)
end
_noise(v::Vector) = Noise(1 ./ sqrt.(v), sum(log, v), :absolute)
_noise(V::Matrix) = Noise(cholesky(Symmetric(V)), 0.0, :absolute)

function _simulator(term::RelativeNoiseTerm, p, scale)
    f, vy, v = _values_and_variances(term, p)
    x = term.x
    if term.variance_x !== nothing
        _, slope = _values_and_slopes(term.autodiff, z -> term.model(p, z), x, sqrt.(term.variance_x))
        x = @. x + term.variance_x * slope * (term.y - f) / v
        f = term.model(p, x)
        vy = @. term.variance_y + (term.relative * f)^2
    end
    n = length(f)
    return function (rng)
        measured_x = term.variance_x === nothing ? x : x .+ sqrt.(term.variance_x) .* randn(rng, n)
        return RelativeNoiseTerm(term.model, measured_x, f .+ sqrt.(vy) .* randn(rng, n), term.variance_y,
            term.relative, term.variance_x, term.autodiff)
    end
end

function _simulator(term::PoissonTerm, p, scale)
    mean = _mean(term, p)
    return rng -> PoissonTerm(term.mean, [m > 0 ? Float64(rand(rng, Poisson(m))) : 0.0 for m in mean])
end

# A prior is an earlier measurement, which would also come out differently.
function _simulator(term::PriorTerm, p, scale)
    (; keys, below, above) = term.prior
    value = p[term.indices]
    # Quantiles of the simulated fits would give the mirrored interval.
    below.logdet == above.logdet || throw(ArgumentError(
        "a bootstrap is not possible with an asymmetric prior; use confint(result)"))
    draw = _noise_simulator(below, length(value), 1.0)
    return rng -> PriorTerm(term.indices, Prior(keys, value .+ draw(rng), below, above))
end

# Events follow the density by inverting its integral, tabulated on a fine grid.
function _simulator(term::EventTerm, p, scale)
    term.total === nothing && return invoke(_simulator, Tuple{Term, Any, Any}, term, p, scale)
    edges = term.total.edges
    grid = sort!(unique([(edges[1:(end - 1)] .+ diff(edges) .* (0:31)' ./ 32)[:]; edges[end]]))
    density = term.model(p, (grid[1:(end - 1)] .+ grid[2:end]) ./ 2)
    cumulative = [0.0; cumsum(density .* diff(grid))]
    expected = only(term.total(p))
    return function (rng)
        events = map(1:rand(rng, Poisson(expected))) do _
            u = rand(rng) * cumulative[end]
            i = clamp(searchsortedlast(cumulative, u), 1, length(density))
            grid[i] + (u - cumulative[i]) / density[i]
        end
        return EventTerm(term.model, events, term.total)
    end
end

"""Function that draws `n` errors with the covariance of `noise`, times `scale`."""
function _noise_simulator(noise::Noise, n, scale)
    color = _coloring(noise.whitener, n)
    return rng -> sqrt(scale) .* color(randn(rng, n))
end
_coloring(weights::Vector{Float64}, n) = z -> z ./ weights
_coloring(factor::Cholesky, n) = z -> factor.L * z
function _coloring(factor::SparseArrays.CHOLMOD.Factor, n)
    L, order = sparse(factor.L), invperm(factor.p)
    return z -> (L * z)[order]
end
function _coloring(operator::WhiteningOperator, n)
    W = lu(_whiten(operator, Matrix(1.0I, n, n)))
    return z -> W \ z
end
