"""
    ScientificFitting

Fit models to measured data and report how well the parameters are known.

[`fit`](@ref) takes a model `f(p, x)`, starting values, and the data as
[`XYData`](@ref), [`CountData`](@ref), [`HistogramData`](@ref),
[`EventData`](@ref), or [`CustomCost`](@ref). Least-squares problems are solved
by CurveFit.jl.
"""
module ScientificFitting

using ADTypes: AbstractADType, AutoFiniteDiff, AutoForwardDiff
import CommonSolve: solve
using CurveFit: NonlinearCurveFitProblem
using Distributions: Chisq, FDist, Poisson, ccdf
using ForwardDiff: ForwardDiff
using LinearAlgebra
using LogExpFunctions: log1pmx, xlogy
using NonlinearSolveBase: AbsNormSafeBestTerminationMode
using NonlinearSolveFirstOrder: LevenbergMarquardt, TrustRegion
using Printf: Printf
using PrecompileTools: @compile_workload, @setup_workload
using QuadGK: gauss
using Random: AbstractRNG, Xoshiro, default_rng
using SciMLBase: SciMLBase, NonlinearFunction, ReturnCode
using SparseArrays
using SpecialFunctions: loggamma
using Statistics: quantile
import StatsAPI: aicc, bic, coef, confint, dof, dof_residual, fit, fitted, loglikelihood, nobs,
    predict, residuals, vcov
using StatsAPI: StatisticalModel, aic, stderror

include("noise.jl")
include("parameters.jl")
include("data.jl")
include("derivatives.jl")
include("terms.jl")
include("problem.jl")
include("solve.jl")
include("result.jl")
include("profile.jl")
include("intervals.jl")
include("bootstrap.jl")
include("diagnose.jl")
include("show.jl")
include("plots.jl")
include("precompile.jl")

__init__() = Base.Experimental.register_error_hint(_explain_call, MethodError)

export AutoFiniteDiff, AutoForwardDiff, OKABE_ITO, ReturnCode
export CountData, CustomCost, EventData, FitProblem, FitResult, HistogramData, Prior,
    WhiteningOperator, XYData
export aic, aicc, bic, coef, confint, diagnose, dof, dof_residual, exponential_whitening, fit, fit_report, fitted,
    loglikelihood, nobs, objective, parametric_bootstrap, plot_fit, plot_fit!,
    plot_profile, plot_theme, predict, profile, residuals, solve, stderror, vcov

end
