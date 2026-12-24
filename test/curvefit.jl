# The same model and data give the same answer in CurveFit.jl.
using CurveFit: CurveFit, NonlinearCurveFitProblem

@testset "agreement with CurveFit.jl" begin
    x = collect(range(0, 5; length=40))
    decay(p, x) = @. p[1] * exp(-p[2] * x) + p[3]
    y = decay([3.0, 1.2, 0.4], x) .+ 0.05 .* randn(Xoshiro(1), 40)
    sigma = @. 0.03 + 0.01x
    for sigma_y in (nothing, sigma)
        theirs = CurveFit.solve(NonlinearCurveFitProblem(decay, [2.0, 1.0, 0.0], x, y, sigma_y))
        ours = fit(decay, [2.0, 1.0, 0.0], XYData(x, y; sigma_y, absolute_sigma=false))
        @test coef(ours) ≈ coef(theirs) rtol = 1e-6
        @test stderror(ours) ≈ stderror(theirs) rtol = 1e-5
    end
end
