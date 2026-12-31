# About

## What this package does not do

| Task | Use |
|:--|:--|
| Posterior distributions | [Turing.jl](https://turinglang.org) |
| Parameters of differential equations | [SciML](https://docs.sciml.ai) |
| Global minimization | [Optimization.jl](https://docs.sciml.ai/Optimization/stable/), then `solve(problem; start)` to finish |
| Fits without questions about uncertainties | [CurveFit.jl](https://docs.sciml.ai/CurveFit/stable/) |

## Working with other packages

- Results are a `StatisticalModel` of StatsAPI.jl: `coef`, `vcov`, `stderror`, `confint`, `aic` and others work as in GLM.jl.
- `solve`, `ReturnCode` and the types for derivatives are those of the SciML packages.
- `objective(problem)` is the function ``Q(\theta)``. Any minimizer or sampler can use it:

```julia
problem = FitProblem(model, p0, data)
Q = objective(problem)                       # Q(p) = -2 log L up to a constant
result = solve(problem; start=p_found)       # statistics for a minimum found elsewhere
```

## Origin

The treatment of uncertainties and the reports were inspired by
[kafe2](https://arxiv.org/abs/2210.12768). The least-squares problems are solved by CurveFit.jl.

## Use of AI

Large parts of the code, the tests and this documentation were written with AI coding agents, OpenAI Codex for the early
versions and Claude Code since then, under the direction of the author, who approves every release. The tests compare with certified references, closed solutions and
other programs, as described under [Validation](validation.md).

## Citation and license

If the package contributes to a publication, cite the version used; `CITATION.cff` in the repository has the
details. The license is [MIT](https://opensource.org/license/mit).
