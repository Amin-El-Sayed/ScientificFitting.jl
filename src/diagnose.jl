# Three questions about the residuals: are they too large or too small, do neighbors
# deviate together, does one point stand out? Their answers for a correct model are
# simulated: new data from the fitted curve, minus what a refit would absorb.

const ALARM = 0.02              # each check raises a false alarm in 2 % of correct fits
const SIMULATIONS = 999

"""
    Diagnosis

Result of [`diagnose`](@ref). `problems` is a vector of `code => explanation`, empty if
nothing is wrong. `pvalues` holds the probabilities of the three checks `size`, `order`
and `outlier`, `NaN` for a check that is not possible.
"""
struct Diagnosis
    problems::Vector{Pair{Symbol, String}}
    pvalues::@NamedTuple{size::Float64, order::Float64, outlier::Float64}
end

"""
    diagnose(result) -> Diagnosis

Check whether the model describes the data.

  - `:not_converged`: there is no valid fit; nothing else is checked.
  - `:at_bound`: a parameter rests on a bound.
  - `:residuals_large`, `:residuals_small`: `chi2` is unlikely for the stated uncertainties.
  - `:residuals_ordered`: neighboring points deviate in the same direction, as they do
    if the model has the wrong shape.
  - `:outlier`: one point, or one prior, lies further from the fit than the scatter of all
    others allows. For correlated data its expected value given the other points is used.

Each check of the residuals raises a false alarm in about 2 % of correct fits. Fits to
single events and custom costs have no residuals.
"""
function diagnose(result::FitResult)
    problems = Pair{Symbol, String}[]
    none = (size=NaN, order=NaN, outlier=NaN)
    if !SciMLBase.successful_retcode(result)
        push!(problems, :not_converged => result.message)
        return Diagnosis(problems, none)
    end
    parameters, active = result.problem.parameters, result.minimum.active
    for name in parameters.names[parameters.free[active]]
        push!(problems, :at_bound =>
            "$name rests on its bound; it has no standard error, and the errors of the others hold only for this value")
    end
    size = result.pvalue
    size < ALARM / 2 && push!(problems, :residuals_large =>
        "chi2/ndf = $(_round(result.chi2 / result.ndf)) is too large (p $(_probability(size))): the model is wrong or the uncertainties are too small")
    size > 1 - ALARM / 2 && push!(problems, :residuals_small =>
        "chi2/ndf = $(_round(result.chi2 / result.ndf)) is too small (p $(_probability(size))): the uncertainties are too large")
    order, outlier, where_ = _residual_checks(result)
    order < ALARM && push!(problems, :residuals_ordered =>
        "neighboring points deviate in the same direction (p $(_probability(order))): the model may have the wrong shape")
    outlier < ALARM && push!(problems, :outlier =>
        "$where_ lies too far from the fit compared with the others (p $(_probability(outlier)))")
    return Diagnosis(problems, (; size, order, outlier))
end


"""
Baarda's test quantity for every point: the shift of one point that the fit suggests, over its
error. `rows` are the points of one term, `order` sorts them by `x`.
"""
struct ResidualMap
    terms::Vector{Term}
    rows::Vector{UnitRange{Int}}
    orders::Vector{Vector{Int}}
    basis::Matrix{Float64}        # orthonormal; the part of the residuals that a refit absorbs
    back::Vector{Any}             # transposed whitening matrix, or `I` for independent points
    error::Vector{Float64}
end

function ResidualMap(result::FitResult)
    problem, minimum = result.problem, result.minimum
    terms = [term for term in problem.terms if term isa Union{ResidualTerm, RelativeNoiseTerm}]
    isempty(terms) && return nothing
    ends = cumsum(_nobs.(terms))
    rows = [(stop - _nobs(term) + 1):stop for (term, stop) in zip(terms, ends)]
    steps = _steps(problem, minimum.q, minimum.unit)
    J = reduce(vcat, [_design(term, problem, minimum.q, steps) for term in terms])
    F = findall(!, minimum.active)
    basis = isempty(F) ? zeros(size(J, 1), 0) : Matrix(qr(J[:, F] .* minimum.unit[F]').Q)
    back = [_unwhitening(term, result.values) for term in terms]
    error = zeros(last(ends))
    for (B, r) in zip(back, rows)
        total = B === I ? ones(length(r)) : vec(sum(abs2, B; dims=2))
        rest = total .- vec(sum(abs2, B * basis[r, :]; dims=2))
        # A point that alone determines a parameter has no residual.
        error[r] = [v > 1e-8t ? sqrt(v) : Inf for (v, t) in zip(rest, total)]
    end
    return ResidualMap(terms, rows, _order.(terms), basis, back, error)
end

function (checks::ResidualMap)(r::Vector{Float64})
    rest = r .- checks.basis * (checks.basis' * r)
    scale = norm(rest) / sqrt(max(length(r) - size(checks.basis, 2), 1))
    w = similar(r)
    for (B, rows) in zip(checks.back, checks.rows)
        w[rows] = B * rest[rows]
    end
    return w ./ checks.error ./ scale
end

# Derivative of the weighted residuals, with the expected instead of the observed counts.
_design(term::ResidualTerm, problem, q, steps) =
    (mean = z -> _mean(term, _expand(problem.parameters, z));
     _residual_jacobian(term, mean(q), _jacobian(problem.autodiff, mean, q, steps)))
function _design(term::PoissonTerm, problem, q, steps)
    mean = z -> _mean(term, _expand(problem.parameters, z))
    return -_jacobian(problem.autodiff, mean, q, steps) ./ sqrt.(max.(mean(q), 1e-10))
end
function _design(term::RelativeNoiseTerm, problem, q, steps)
    _, _, v = _values_and_variances(term, _expand(problem.parameters, q))
    return -_jacobian(problem.autodiff, z -> term.model(_expand(problem.parameters, z), term.x), q, steps) ./ sqrt.(v)
end

_unwhitening(term::Term, p) = I
_unwhitening(term::GaussianTerm, p) = _unwhitening(term.noise, length(term.y))
_unwhitening(term::PriorTerm, p) = _unwhitening(term.prior.below, length(term.indices))
_unwhitening(noise::Noise, n::Int) = noise.whitener isa Vector ? I : Matrix(_whiten(noise, Matrix(1.0I, n, n))')
_unwhitening(term::ErrorsInXTerm{Vector{Float64}}, p) = I
_unwhitening(term::ErrorsInXTerm{Matrix{Float64}}, p) =
    Matrix(inv(_factor(term, last(_split(term, _mean(term, p)))))')

# Points sorted by x; empty if they have no order.
_order(term::Term) = _order(term.x)
_order(term::PoissonTerm) = term.mean isa IntegralMean ? collect(eachindex(term.counts)) : _order(term.mean.x)
_order(term::PriorTerm) = Int[]
_order(x::Vector) = x isa Vector{Float64} ? sortperm(x) : Int[]

"""
Sum over pairs of points, weighted by `exp(-distance / reach)`, over its standard deviation
for independent points. Large if neighbors deviate alike.
"""
function _neighbor_sum(checks::ResidualMap, w, reach)
    total = variance = 0.0
    for (rows, order) in zip(checks.rows, checks.orders)
        decay = exp(-1 / reach(length(order)))
        memory = spread = 0.0
        for i in rows[order]
            total += memory * w[i]
            variance += spread
            memory, spread = decay * (memory + w[i]), decay^2 * (spread + 1)
        end
    end
    return total / sqrt(max(variance, 1.0))
end

# A long reach finds a wrong shape, a short one waves, which cancel over longer distances.
_order_statistic(checks::ResidualMap, w) = max(_neighbor_sum(checks, w, n -> max(1, n / 10)), _neighbor_sum(checks, w, n -> 2))

"""Probabilities of the order of the residuals and of the largest one, and which that is."""
function _residual_checks(result::FitResult)
    checks = ResidualMap(result)
    (checks === nothing || result.ndf < 2) && return NaN, NaN, ""
    w = checks(reduce(vcat, [_pull(term, result.values) for term in checks.terms]))
    order, (outlier, worst) = _order_statistic(checks, w), findmax(abs, w)
    # A fixed seed gives the same answer for the same fit.
    rng = Xoshiro(0)
    simulate = [_simulator(term, result.values, result.scale) for term in checks.terms]
    above = [0, 0]
    for _ in 1:SIMULATIONS
        z = checks(reduce(vcat, [_pull(draw(rng), result.values) for draw in simulate]))
        above .+= (_order_statistic(checks, z) >= order, maximum(abs, z) >= outlier)
    end
    p = (above .+ 1) ./ (SIMULATIONS + 1)
    sorted = any(!isempty, checks.orders)
    return sorted ? p[1] : NaN, p[2], _describe(checks, worst)
end

function _describe(checks::ResidualMap, i)
    t = findfirst(rows -> i in rows, checks.rows)
    term, k = checks.terms[t], i - first(checks.rows[t]) + 1
    term isa PriorTerm && return "the prior of $(join(term.prior.keys, ", "))"
    data = count(term -> !(term isa PriorTerm), checks.terms)
    return (term isa PoissonTerm && term.mean isa IntegralMean ? "bin $k" : "point $k") * (data > 1 ? " of data set $t" : "")
end
