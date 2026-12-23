using ADTypes, Distributions, ForwardDiff, LinearAlgebra, Random, ScientificFitting, SciMLBase, SparseArrays,
    Statistics, Test

converged(result) = SciMLBase.successful_retcode(result)
const MODES = (AutoForwardDiff(), AutoFiniteDiff())

# Every reference value in these files is a closed form, a certified external result, or
# an independent implementation.
@testset "ScientificFitting" begin
    include("interface.jl")
    include("least_squares.jl")
    include("errors_in_x.jl")
    include("likelihood.jl")
    include("numerics.jl")
    include("inference.jl")
    include("report.jl")
    include("curvefit.jl")
    include("plots.jl")
end
