import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.SchurComplement
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

open Matrix

namespace SF

variable {m k f : Type*} [Fintype m] [Fintype k] [Fintype f]
  [DecidableEq m] [DecidableEq k] [DecidableEq f]

/-! ## 4. Whitening (src/noise.jl, `_whiten`) -/

/-- Any invertible `L` with `L Lᵀ = C` gives the same chi-square `rᵀ C⁻¹ r`.
Covers the dense Cholesky factor and CHOLMOD's `PtL`. -/
theorem chi2_any_factor (C L : Matrix m m ℝ) (r : m → ℝ) (_hL : IsUnit L.det)
    (h : L * Lᵀ = C) :
    (L⁻¹ *ᵥ r) ⬝ᵥ (L⁻¹ *ᵥ r) = r ⬝ᵥ (C⁻¹ *ᵥ r) := by
  subst h
  rw [Matrix.mul_inv_rev, ← Matrix.mulVec_mulVec, ← Matrix.transpose_nonsing_inv,
    Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, dotProduct_comm]

/-! ## 5. Generalised least squares (src/terms.jl, `_curvature`; src/result.jl, `_covariance`)
`X` is the whitened Jacobian, `y` the whitened data. -/

def rss (X : Matrix m k ℝ) (y : m → ℝ) (b : k → ℝ) : ℝ :=
  (y - X *ᵥ b) ⬝ᵥ (y - X *ᵥ b)

omit [DecidableEq m] [DecidableEq k] in
/-- Exact decomposition at any solution of the normal equations: the cost rises by
`dᵀ (XᵀX) d`, i.e. Hessian `H = 2 XᵀX` and `2 H⁻¹ = (XᵀX)⁻¹`. -/
theorem gls_decomposition (X : Matrix m k ℝ) (y : m → ℝ) (bh d : k → ℝ)
    (hn : Xᵀ *ᵥ (y - X *ᵥ bh) = 0) :
    rss X y (bh + d) = rss X y bh + d ⬝ᵥ ((Xᵀ * X) *ᵥ d) := by
  have hc : (y - X *ᵥ bh) ⬝ᵥ (X *ᵥ d) = 0 := by
    rw [Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, hn, zero_dotProduct]
  have hs : y - X *ᵥ (bh + d) = (y - X *ᵥ bh) - X *ᵥ d := by
    rw [Matrix.mulVec_add]; abel
  have hq : (X *ᵥ d) ⬝ᵥ (X *ᵥ d) = d ⬝ᵥ ((Xᵀ * X) *ᵥ d) := by
    rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec d, Matrix.vecMul_transpose]
  unfold rss
  rw [hs]
  generalize y - X *ᵥ bh = e at hc
  rw [sub_dotProduct, dotProduct_sub, dotProduct_sub, hc, dotProduct_comm (X *ᵥ d), hc, hq]
  ring

/-- Propagating `Cov(y) = C` through the GLS estimator `(XᵀC⁻¹X)⁻¹XᵀC⁻¹ y`
returns `(XᵀC⁻¹X)⁻¹`. -/
theorem gls_covariance (X : Matrix m k ℝ) (C : Matrix m m ℝ) (hC : IsUnit C.det)
    (hs : Cᵀ = C) (hA : IsUnit (Xᵀ * C⁻¹ * X).det) :
    ((Xᵀ * C⁻¹ * X)⁻¹ * (Xᵀ * C⁻¹)) * C * ((Xᵀ * C⁻¹ * X)⁻¹ * (Xᵀ * C⁻¹))ᵀ
      = (Xᵀ * C⁻¹ * X)⁻¹ := by
  have hCi : (C⁻¹)ᵀ = C⁻¹ := by rw [Matrix.transpose_nonsing_inv, hs]
  have hAt : (Xᵀ * C⁻¹ * X)ᵀ = Xᵀ * C⁻¹ * X := by
    simp [Matrix.transpose_mul, hCi, Matrix.mul_assoc]
  have hT : ((Xᵀ * C⁻¹ * X)⁻¹ * (Xᵀ * C⁻¹))ᵀ = C⁻¹ * X * (Xᵀ * C⁻¹ * X)⁻¹ := by
    rw [Matrix.transpose_mul, Matrix.transpose_nonsing_inv, hAt, Matrix.transpose_mul, hCi,
      Matrix.transpose_transpose]
  rw [hT]
  calc _ = (Xᵀ * C⁻¹ * X)⁻¹ * (Xᵀ * (C⁻¹ * C) * C⁻¹ * X) * (Xᵀ * C⁻¹ * X)⁻¹ := by
        simp only [Matrix.mul_assoc]
    _ = _ := by
        rw [Matrix.nonsing_inv_mul C hC, Matrix.mul_one, Matrix.nonsing_inv_mul _ hA,
          Matrix.one_mul]

/-! ## 6. Refit sensitivity and profile curvature
(src/profile.jl, `Line` and `_refit`) -/

/-- Quadratic cost in fixed `b` and free `u`, blocks `Hbb`, `Hfb`, `Hff`. -/
def quad (Hbb : Matrix k k ℝ) (Hfb : Matrix f k ℝ) (Hff : Matrix f f ℝ)
    (b : k → ℝ) (u : f → ℝ) : ℝ :=
  b ⬝ᵥ (Hbb *ᵥ b) + 2 * (u ⬝ᵥ (Hfb *ᵥ b)) + u ⬝ᵥ (Hff *ᵥ u)

/-- Shift of the refitted parameters, `S = -Hff⁻¹ Hfb`. -/
noncomputable def sens (Hfb : Matrix f k ℝ) (Hff : Matrix f f ℝ) : Matrix f k ℝ :=
  -(Hff⁻¹ * Hfb)

omit [DecidableEq k] in
/-- Completing the square: refitting moves `u` to `S b`, and what remains in `b` is the
Schur complement. Hence profile curvature = Schur complement. -/
theorem refit_schur (Hbb : Matrix k k ℝ) (Hfb : Matrix f k ℝ) (Hff : Matrix f f ℝ)
    (hs : Hffᵀ = Hff) (hu : IsUnit Hff.det) (b : k → ℝ) (u : f → ℝ) :
    quad Hbb Hfb Hff b u =
      b ⬝ᵥ ((Hbb - Hfbᵀ * Hff⁻¹ * Hfb) *ᵥ b)
        + (u - sens Hfb Hff *ᵥ b) ⬝ᵥ (Hff *ᵥ (u - sens Hfb Hff *ᵥ b)) := by
  set w := sens Hfb Hff *ᵥ b with hw
  have h1 : Hff *ᵥ w = -(Hfb *ᵥ b) := by
    rw [hw, sens, Matrix.mulVec_mulVec, Matrix.mul_neg, ← Matrix.mul_assoc,
      Matrix.mul_nonsing_inv _ hu, Matrix.one_mul, Matrix.neg_mulVec]
  have h2 : w ⬝ᵥ (Hff *ᵥ u) = -(u ⬝ᵥ (Hfb *ᵥ b)) := by
    rw [Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, hs, h1, neg_dotProduct,
      dotProduct_comm]
  have h3 : b ⬝ᵥ ((Hfbᵀ * Hff⁻¹ * Hfb) *ᵥ b) = -(w ⬝ᵥ (Hfb *ᵥ b)) := by
    have hw' : w = -(Hff⁻¹ *ᵥ (Hfb *ᵥ b)) := by
      rw [hw, sens, Matrix.neg_mulVec, Matrix.mulVec_mulVec]
    rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
      Matrix.dotProduct_mulVec b, Matrix.vecMul_transpose, hw', neg_dotProduct, neg_neg,
      dotProduct_comm]
  unfold quad
  rw [Matrix.sub_mulVec, dotProduct_sub, h3, Matrix.mulVec_sub, sub_dotProduct,
    dotProduct_sub, dotProduct_sub, h2, h1, dotProduct_neg, dotProduct_neg]
  ring

omit [DecidableEq k] in
/-- With `Hff` positive definite, `S b` is the unique refitted optimum. -/
theorem refit_unique_min (Hbb : Matrix k k ℝ) (Hfb : Matrix f k ℝ) (Hff : Matrix f f ℝ)
    (hp : Hff.PosDef) (b : k → ℝ) (u : f → ℝ) (hne : u ≠ sens Hfb Hff *ᵥ b) :
    quad Hbb Hfb Hff b (sens Hfb Hff *ᵥ b) < quad Hbb Hfb Hff b u := by
  have hs : Hffᵀ = Hff := by simpa using hp.isHermitian.eq
  have hu : IsUnit Hff.det := hp.det_pos.ne'.isUnit
  rw [refit_schur Hbb Hfb Hff hs hu b u, refit_schur Hbb Hfb Hff hs hu b]
  have hd := hp.dotProduct_mulVec_pos (sub_ne_zero.2 hne)
  simp only [star_trivial] at hd
  simpa using hd

/-! ## 7. Exponential kernel (src/noise.jl, `exponential_whitening`)
`t` are the coordinates divided by the correlation length, `sigma = 1` w.l.o.g. -/

noncomputable def expC {n : ℕ} (t : Fin (n + 1) → ℝ) : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ :=
  fun i j => Real.exp (-|t i - t j|)

/-- lag-one correlation `rho[i-1]` in the code -/
noncomputable def rho {n : ℕ} (t : Fin (n + 1) → ℝ) (i : Fin n) : ℝ :=
  Real.exp (-(t i.succ - t i.castSucc))

/-- The recursion as a linear map on the rows of `M`:
row 0 unchanged, row i+1 = (row (i+1) - rho_i row i) / sqrt(1 - rho_i^2). -/
noncomputable def whiten {n : ℕ} (t : Fin (n + 1) → ℝ) (r : Fin (n + 1) → ℝ) :
    Fin (n + 1) → ℝ :=
  Fin.cons (r 0) (fun i => (r i.succ - rho t i * r i.castSucc) / Real.sqrt (1 - rho t i ^ 2))

theorem rho_sq_lt {n : ℕ} {t : Fin (n + 1) → ℝ} (ht : StrictMono t) (i : Fin n) :
    0 < 1 - rho t i ^ 2 := by
  have hlt : rho t i < 1 := by
    unfold rho
    rw [Real.exp_lt_one_iff]
    have := ht (Fin.castSucc_lt_succ (i := i)); linarith
  have hpos : 0 < rho t i := Real.exp_pos _
  nlinarith

/-- Markov property: for `j ≤ i`, `C(i+1, j) = rho_i C(i, j)`. -/
theorem expC_markov {n : ℕ} {t : Fin (n + 1) → ℝ} (ht : StrictMono t) (i : Fin n)
    {j : Fin (n + 1)} (hj : j ≤ i.castSucc) :
    expC t i.succ j = rho t i * expC t i.castSucc j := by
  have h1 := ht.monotone hj
  have h2 := ht (Fin.castSucc_lt_succ (i := i))
  unfold expC rho
  rw [← Real.exp_add, abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]
  congr 1; ring

theorem expC_symm {n : ℕ} (t : Fin (n + 1) → ℝ) (i j) : expC t i j = expC t j i := by
  unfold expC; rw [abs_sub_comm]

theorem expC_diag {n : ℕ} (t : Fin (n + 1) → ℝ) (i) : expC t i i = 1 := by
  unfold expC; simp

/-- Whitening the columns, then the rows, of `C` with the coded recursion gives the
identity: `W C Wᵀ = 1`. -/
theorem whiten_identity {n : ℕ} {t : Fin (n + 1) → ℝ} (ht : StrictMono t)
    (a b : Fin (n + 1)) :
    whiten t (fun i => whiten t (fun j => expC t i j) b) a = if a = b then 1 else 0 := by
  have offdiag : ∀ (i : Fin n) (j : Fin (n + 1)), j ≤ i.castSucc →
      whiten t (fun l => expC t j l) i.succ = 0 := by
    intro i j hj
    simp only [whiten, Fin.cons_succ]
    rw [expC_symm t j, expC_symm t j, expC_markov ht i hj]; simp
  refine Fin.cases ?_ (fun i => ?_) a
  · refine Fin.cases ?_ (fun j => ?_) b
    · simp [whiten, expC_diag]
    · have := offdiag j 0 (Fin.zero_le _)
      have hne : (0 : Fin (n + 1)) ≠ j.succ := (Fin.succ_ne_zero j).symm
      rw [ite_eq_right hne]
      show whiten t (fun i => whiten t (fun l => expC t i l) j.succ) 0 = 0
      simpa [whiten] using this
  · rcases lt_trichotomy i.succ b with h | h | h
    · -- both rows used lie strictly before b
      obtain ⟨j, rfl⟩ := Fin.exists_succ_eq.2 (Fin.ne_zero_of_lt h)
      have h1 := offdiag j i.succ (Fin.le_castSucc_iff.2 h)
      have h2 := offdiag j i.castSucc
        (Fin.le_castSucc_iff.2 (lt_trans (Fin.castSucc_lt_succ (i := i)) h))
      rw [ite_eq_right h.ne]
      show (whiten t (fun l => expC t i.succ l) j.succ
        - rho t i * whiten t (fun l => expC t i.castSucc l) j.succ) / _ = 0
      rw [h1, h2]; simp
    · subst h
      rw [ite_eq_left rfl]
      have hp := rho_sq_lt ht i
      have h2 := offdiag i i.castSucc le_rfl
      show (whiten t (fun l => expC t i.succ l) i.succ
        - rho t i * whiten t (fun l => expC t i.castSucc l) i.succ) / _ = 1
      rw [h2]
      simp only [whiten, Fin.cons_succ]
      rw [expC_diag, expC_markov ht i le_rfl, expC_diag, mul_zero, sub_zero, div_div,
        Real.mul_self_sqrt hp.le]
      rw [div_eq_one_iff_eq hp.ne']; ring
    · -- b ≤ i: the row recursion annihilates every column up to i
      have hb : b ≤ i.castSucc := Fin.le_castSucc_iff.2 h
      rw [ite_eq_right h.ne']
      have hrow : ∀ j ≤ i.castSucc, expC t i.succ j = rho t i * expC t i.castSucc j :=
        fun j hj => expC_markov ht i hj
      have hw : whiten t (fun l => expC t i.succ l) b
          = rho t i * whiten t (fun l => expC t i.castSucc l) b := by
        revert hb
        refine Fin.cases ?_ (fun j => ?_) b
        · intro hb; simpa [whiten] using hrow 0 hb
        · intro hb
          simp only [whiten, Fin.cons_succ]
          rw [hrow _ hb, hrow _ (le_trans (Fin.castSucc_lt_succ (i := j)).le hb)]; ring
      show (whiten t (fun l => expC t i.succ l) b
        - rho t i * whiten t (fun l => expC t i.castSucc l) b) / _ = 0
      rw [hw]; simp

end SF

#print axioms SF.chi2_any_factor
#print axioms SF.gls_decomposition
#print axioms SF.gls_covariance
#print axioms SF.refit_schur
#print axioms SF.refit_unique_min
#print axioms SF.whiten_identity
