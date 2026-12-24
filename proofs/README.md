# Proofs

Some formulas of the package, proved in Lean 4 with Mathlib. The proofs concern real numbers, not
the floating-point code; the tests connect the two.

| Statement | Theorem |
|:--|:--|
| Every factor of the covariance matrix gives the same chi-square | `chi2_any_factor` |
| Generalized least squares: the cost is a parabola with the curvature that gives the covariance matrix | `gls_decomposition`, `gls_covariance` |
| Shift of the other parameters along a profile, and its curvature | `refit_schur`, `refit_unique_min` |
| `exponential_whitening` whitens its covariance exactly | `whiten_identity` |
| Unknown errors: the likelihood with fitted sigma, and its independence of units | `gauss_at_mle`, `profiled_lt`, `profiled_units` |
| The Poisson deviance is zero for equality and positive otherwise | `devTerm_pos`, `devTerm_eq_zero_iff` |
| Fitting the true x gives the effective variance without a determinant | `latent_profile` |
| Readings of x: without the determinant the true slope is the minimum, with it the slope is biased | `classical_quadratic_consistent`, `classical_logdet_inconsistent` |
| Set values of x: with the determinant the true slope is the minimum | `berkson_logdet_consistent` |

To check them, install [elan](https://github.com/leanprover/elan) and run `lake exe cache get` and
`lake build` in this folder. Mathlib needs about 3 GB.
