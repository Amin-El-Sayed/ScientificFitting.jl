import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.Tactic

open Real

namespace SF

/-! ## 1. Profiling out sigma (src/result.jl, `_minus2loglikelihood`) -/

/-- `-2 log L` of `n` Gaussian residuals with variance `v`. -/
noncomputable def gauss (n rss v : ℝ) : ℝ := n * log (2 * π) + n * log v + rss / v

/-- The value coded in `_minus2loglikelihood`. -/
noncomputable def profiled (n rss : ℝ) : ℝ := n * (log (2 * π) + log (rss / n) + 1)

theorem gauss_at_mle {n rss : ℝ} (hn : 0 < n) (hr : 0 < rss) :
    gauss n rss (rss / n) = profiled n rss := by
  unfold gauss profiled; field_simp

theorem profiled_lt {n rss v : ℝ} (hn : 0 < n) (hr : 0 < rss) (hv : 0 < v)
    (hne : v ≠ rss / n) : profiled n rss < gauss n rss v := by
  have hm : 0 < rss / n := div_pos hr hn
  have h1 : rss / n / v ≠ 1 := fun h => hne ((div_eq_one_iff_eq hv.ne').1 h).symm
  have h := log_lt_sub_one_of_pos (div_pos hm hv) h1
  rw [log_div hm.ne' hv.ne'] at h
  have h2 : n * (log (rss / n) - log v) < n * (rss / n / v - 1) := mul_lt_mul_of_pos_left h hn
  have h3 : n * (rss / n / v) = rss / v := by field_simp
  unfold gauss profiled
  nlinarith

/-- Unit change `y -> a y`: every model's value moves by the same constant, so AIC/BIC
differences between models on the same data are unit invariant. -/
theorem profiled_units {n rss a : ℝ} (hn : 0 < n) (hr : 0 < rss) (ha : a ≠ 0) :
    profiled n (a ^ 2 * rss) = profiled n rss + n * log (a ^ 2) := by
  have ha2 : (a ^ 2) ≠ 0 := pow_ne_zero 2 ha
  have : a ^ 2 * rss / n = a ^ 2 * (rss / n) := by ring
  unfold profiled
  rw [this, log_mul ha2 (div_pos hr hn).ne']; ring

/-! ## 2. Poisson deviance (src/terms.jl, `_deviance`) -/

noncomputable def devTerm (n mu : ℝ) : ℝ := 2 * (mu - n + n * (log n - log mu))

theorem devTerm_pos {n mu : ℝ} (hn : 0 < n) (hm : 0 < mu) (hne : mu ≠ n) :
    0 < devTerm n mu := by
  have h1 : mu / n ≠ 1 := fun h => hne ((div_eq_one_iff_eq hn.ne').1 h)
  have h := log_lt_sub_one_of_pos (div_pos hm hn) h1
  rw [log_div hm.ne' hn.ne'] at h
  have h2 := mul_lt_mul_of_pos_left h hn
  have h3 : n * (mu / n - 1) = mu - n := by field_simp
  unfold devTerm
  nlinarith

theorem devTerm_eq_zero_iff {n mu : ℝ} (hn : 0 < n) (hm : 0 < mu) :
    devTerm n mu = 0 ↔ mu = n := by
  constructor
  · intro h; by_contra hne; exact (devTerm_pos hn hm hne).ne' h
  · rintro rfl; simp [devTerm]

/-! ## 3. Straight line with x errors (src/terms.jl, `ErrorsInXTerm`)

Population second moments of a line with true slope `b0`, spread `V` of the true x,
error variances `sx2`, `sy2`. The mean squared residual at trial slope `b` (intercept
profiled out) is `Syy - 2 b Sxy + b^2 Sxx`. -/

def msr (Sxx Sxy Syy b : ℝ) : ℝ := Syy - 2 * b * Sxy + b ^ 2 * Sxx
def effVar (sx2 sy2 b : ℝ) : ℝ := sy2 + b ^ 2 * sx2

/-- x is a noisy READING of the true value. -/
def msrClassical (V sx2 sy2 b0 b : ℝ) : ℝ := msr (V + sx2) (b0 * V) (b0 ^ 2 * V + sy2) b
/-- x is a SET POINT around which the true value scatters (Berkson). -/
def msrBerkson (V sx2 sy2 b0 b : ℝ) : ℝ := msr V (b0 * V) (b0 ^ 2 * V + sy2 + b0 ^ 2 * sx2) b

theorem effVar_pos {sx2 sy2 b : ℝ} (hx : 0 ≤ sx2) (hy : 0 < sy2) : 0 < effVar sx2 sy2 b := by
  unfold effVar; positivity

/-- Profiling the latent x out of the exact two-term chi-square gives the effective
variance form WITHOUT any slope-dependent normalisation. -/
theorem latent_profile {sx2 sy2 b r d : ℝ} (hx : 0 < sx2) (hy : 0 < sy2) :
    r ^ 2 / effVar sx2 sy2 b ≤ d ^ 2 / sx2 + (r - b * d) ^ 2 / sy2 := by
  have hs := effVar_pos (b := b) hx.le hy
  have key : d ^ 2 / sx2 + (r - b * d) ^ 2 / sy2 - r ^ 2 / effVar sx2 sy2 b
      = (effVar sx2 sy2 b * d - b * sx2 * r) ^ 2 / (sx2 * sy2 * effVar sx2 sy2 b) := by
    unfold effVar at *; field_simp; ring
  have : 0 ≤ (effVar sx2 sy2 b * d - b * sx2 * r) ^ 2 / (sx2 * sy2 * effVar sx2 sy2 b) := by
    positivity
  linarith

/-- Reading errors: the quadratic form alone is minimised exactly at the true slope. -/
theorem classical_quadratic_consistent {V sx2 sy2 b0 b : ℝ} (hV : 0 < V) (hx : 0 ≤ sx2)
    (hy : 0 < sy2) (hb : b ≠ b0) :
    msrClassical V sx2 sy2 b0 b0 / effVar sx2 sy2 b0
      < msrClassical V sx2 sy2 b0 b / effVar sx2 sy2 b := by
  have h0 := effVar_pos (b := b0) hx hy
  have h1 := effVar_pos (b := b) hx hy
  have e0 : msrClassical V sx2 sy2 b0 b0 = effVar sx2 sy2 b0 := by
    unfold msrClassical msr effVar; ring
  have e1 : msrClassical V sx2 sy2 b0 b = (b - b0) ^ 2 * V + effVar sx2 sy2 b := by
    unfold msrClassical msr effVar; ring
  rw [e0, e1, div_self h0.ne', add_div, div_self h1.ne']
  have : 0 < (b - b0) ^ 2 * V / effVar sx2 sy2 b := by
    have := sub_ne_zero.2 hb; positivity
  linarith

/-- Reading errors: the population objective WITH the log determinant
has derivative `2 b0 sx2 / effVar` at the true slope, so the truth is not a minimiser. -/
theorem classical_logdet_deriv {V sx2 sy2 b0 : ℝ} (hx : 0 ≤ sx2) (hy : 0 < sy2) :
    HasDerivAt (fun b => msrClassical V sx2 sy2 b0 b / effVar sx2 sy2 b + log (effVar sx2 sy2 b))
      (2 * b0 * sx2 / effVar sx2 sy2 b0) b0 := by
  have h0 := effVar_pos (b := b0) hx hy
  have hv : HasDerivAt (fun b => effVar sx2 sy2 b) (2 * b0 * sx2) b0 := by
    unfold effVar
    have := ((hasDerivAt_pow 2 b0).mul_const sx2).const_add sy2
    simpa using this
  have hm : HasDerivAt (fun b => msrClassical V sx2 sy2 b0 b) (2 * b0 * sx2) b0 := by
    have hfun : (fun b => msrClassical V sx2 sy2 b0 b)
        = fun b => (b - b0) ^ 2 * V + effVar sx2 sy2 b := by
      funext b; unfold msrClassical msr effVar; ring
    rw [hfun]
    have h2 := ((((hasDerivAt_id b0).sub_const b0).pow 2).mul_const V).add hv
    exact h2.congr_deriv (by simp)
  have e0 : msrClassical V sx2 sy2 b0 b0 = effVar sx2 sy2 b0 := by
    unfold msrClassical msr effVar; ring
  have h := (hm.div hv h0.ne').add (hv.log h0.ne')
  convert h using 1
  rw [e0]; field_simp; ring

theorem classical_logdet_inconsistent {V sx2 sy2 b0 : ℝ} (hx : 0 < sx2) (hy : 0 < sy2)
    (hb : b0 ≠ 0) :
    ¬ IsLocalMin (fun b => msrClassical V sx2 sy2 b0 b / effVar sx2 sy2 b
        + log (effVar sx2 sy2 b)) b0 := by
  intro h
  have h0 := effVar_pos (b := b0) hx.le hy
  have := h.hasDerivAt_eq_zero (classical_logdet_deriv (V := V) hx.le hy)
  have hne : 2 * b0 * sx2 / effVar sx2 sy2 b0 ≠ 0 := by positivity
  exact hne this

/-- Set-point errors: WITH the log determinant the true slope is the strict minimiser. -/
theorem berkson_logdet_consistent {V sx2 sy2 b0 b : ℝ} (hV : 0 < V) (hx : 0 ≤ sx2)
    (hy : 0 < sy2) (hb : b ≠ b0) :
    msrBerkson V sx2 sy2 b0 b0 / effVar sx2 sy2 b0 + log (effVar sx2 sy2 b0)
      < msrBerkson V sx2 sy2 b0 b / effVar sx2 sy2 b + log (effVar sx2 sy2 b) := by
  have h0 := effVar_pos (b := b0) hx hy
  have h1 := effVar_pos (b := b) hx hy
  have e0 : msrBerkson V sx2 sy2 b0 b0 = effVar sx2 sy2 b0 := by
    unfold msrBerkson msr effVar; ring
  have e1 : msrBerkson V sx2 sy2 b0 b = (b - b0) ^ 2 * V + effVar sx2 sy2 b0 := by
    unfold msrBerkson msr effVar; ring
  rw [e0, e1, div_self h0.ne', add_div]
  have hq : 0 < (b - b0) ^ 2 * V / effVar sx2 sy2 b := by
    have := sub_ne_zero.2 hb; positivity
  have hl := log_le_sub_one_of_pos (div_pos h0 h1)
  rw [log_div h0.ne' h1.ne'] at hl
  linarith

end SF

#print axioms SF.profiled_lt
#print axioms SF.gauss_at_mle
#print axioms SF.profiled_units
#print axioms SF.devTerm_eq_zero_iff
#print axioms SF.latent_profile
#print axioms SF.classical_quadratic_consistent
#print axioms SF.classical_logdet_inconsistent
#print axioms SF.berkson_logdet_consistent
