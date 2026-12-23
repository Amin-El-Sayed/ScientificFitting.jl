line(p, x) = @. p.m * x + p.b
const X = [1.0, 2.0, 3.0, 4.0]
const Y = [2.9, 5.1, 7.0, 9.1]

@testset "interface" begin
    data = XYData(X, Y; sigma_y=0.1)
    exact = [X ones(4)] \ Y

    @testset "parameters follow the form of p0" begin
        named = fit(line, (m=1.0, b=0.0), data)
        indexed = fit((p, x) -> p[1] .* x .+ p[2], [1.0, 0.0], data)
        @test collect(named.params) ≈ exact
        @test named.params isa NamedTuple{(:m, :b)}
        @test indexed.params ≈ exact
        @test named[:m] == named.params.m == named[1]
        @test named(2.5) ≈ exact[1] * 2.5 + exact[2]
        @test named([0.0, 1.0]) ≈ [exact[2], sum(exact)]
        @test coef(solve(FitProblem(line, (m=1.0, b=0.0), data))) == coef(named)
    end

    @testset "held parameters and bounds" begin
        held = fit(line, (m=1.0, b=0.5), data; fixed=:b)
        @test held[:b] == 0.5
        @test held[:m] ≈ dot(X, Y .- 0.5) / dot(X, X)
        @test stderror(held)[1] ≈ 0.1 / norm(X)
        @test isnan(stderror(held)[2])
        @test dof_residual(held) == 3
        limited = fit(line, (m=1.0, b=2.0), data; bounds=(b=(1.5, Inf),))
        @test limited[:b] == 1.5
        @test limited[:m] ≈ dot(X, Y .- 1.5) / dot(X, X)
        @test isnan(stderror(limited)[2])
        # A start on a bound does not trap the parameter there.
        @test collect(fit(line, (m=1.0, b=0.0), data; bounds=(b=(0, Inf),)).params) ≈ exact
        @test coef(fit((p, x) -> p[1] .* x .+ p[2], [1.0, 2.0], data; bounds=[2 => (1.5, Inf)])) ≈ coef(limited)
    end

    @testset "errors" begin
        p0 = (m=1.0, b=0.0)
        @test_throws DimensionMismatch XYData(X, Y[1:3])
        @test_throws DimensionMismatch XYData(X, Y; sigma_y=[0.1, 0.1])
        @test_throws DomainError XYData(X, Y; sigma_y=0.0)
        @test_throws DomainError XYData(X, [1.0, NaN, 2.0, 3.0])
        @test_throws ArgumentError XYData(X, Y; cov_y=-1.0 * I(4))
        @test_throws DomainError CountData(X, [1, -1, 2, 3])
        @test_throws DimensionMismatch HistogramData(0:3, [1, 2])
        @test_throws ArgumentError EventData([1.0]; extended=true)
        @test_throws ArgumentError fit(line, p0, data; bounds=(q=(0, 1),))
        @test_throws DomainError fit(line, p0, data; bounds=(b=(1, 2),))
        @test_throws ArgumentError fit(line, p0, data; fixed=(:m, :b))
        @test_throws ArgumentError fit(line, p0, XYData(X, Y); priors=Prior(:m, 2, 0.1))
        @test_throws ArgumentError fit((x, p) -> p.m .* x .+ p.b, p0, data)     # arguments swapped
        @test_throws ArgumentError fit((p, x) -> p.m, p0, data)                 # scalar result
        @test_throws DomainError fit((p, x) -> p.m .* x .+ log(p.b), p0, data)  # -Inf at the start
    end
end
