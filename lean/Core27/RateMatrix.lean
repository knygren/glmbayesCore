import Mathlib

/-!
# Core 27, Layer 2: the rate matrix (spectrum of A, Remark 8)

Plan items 2.2 and 2.3.

Core 27 defines `A = P₁₁^{-1/2} P₁₂ P₂₂⁻¹ P₂₁ P₁₁^{-1/2}`. To avoid matrix
square roots, the results here hold for **any whitening** `R` of `P₁₁`, that
is, any invertible `R` with `Rᴴ P₁₁ R = I`. `P₁₁^{-1/2}` is one such `R`.
With `M = P₁₂ P₂₂⁻¹ P₁₂ᴴ` (so `P₂₁ = P₁₂ᴴ`), the rate matrix is
`A_R = Rᴴ M R`. Over `ℝ`, `ᴴ` is the transpose.

Results:

* `inv_eq_of_whitening`: `P₁₁⁻¹ = R Rᴴ`;
* `rate_posSemidef`: `A_R ⪰ 0` (needs only `P₂₂ ≻ 0`);
* `one_sub_rate_posDef`: `I - A_R ≻ 0`, from `P₁₁ - M ≻ 0`, the Schur
  complement, which is `Σ₁₁⁻¹` by Remark 12;
* `rate_eigen_mem`: every eigenvalue of `A_R` lies in `[0, 1)` (**T-SP**);
* `rate_similar_T`: `R⁻¹ T R = A_R` with `T = P₁₁⁻¹ M` (**Remark 8**: `A`
  and `T` have the same eigenvalues). This is the identity
  `two_block_rate()` relies on.

* `schur_posDef`: if `P = [P₁₁ P₁₂; P₁₂ᴴ P₂₂] ≻ 0`, then `P₂₂ ≻ 0` and
  `P₁₁ - P₁₂ P₂₂⁻¹ P₁₂ᴴ ≻ 0` (Mathlib has the semidefinite version; this
  adds invertibility through `det P = det P₂₂ · det(Schur)`);
* `rate_eigen_mem_of_posDef`: the spectrum result with `P ≻ 0` as its only
  matrix hypothesis.
-/

open Matrix

namespace Core27

variable {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]

/-- If `Rᴴ P₁₁ R = I` and `R` is invertible, then `P₁₁⁻¹ = R Rᴴ`. -/
theorem inv_eq_of_whitening {P11 R : Matrix m m ℝ} (hR : Rᴴ * P11 * R = 1)
    (hRu : IsUnit R.det) : P11⁻¹ = R * Rᴴ := by
  apply Matrix.inv_eq_left_inv
  have h1 : R * Rᴴ * P11 * R = R := by
    rw [Matrix.mul_assoc R, Matrix.mul_assoc R, hR, Matrix.mul_one]
  have h2 := congrArg (fun X => X * R⁻¹) h1
  simpa [Matrix.mul_assoc, Matrix.mul_nonsing_inv _ hRu] using h2

omit [DecidableEq m] in
/-- The rate matrix `A_R = Rᴴ (P₁₂ P₂₂⁻¹ P₁₂ᴴ) R` is positive semidefinite. -/
theorem rate_posSemidef {P12 : Matrix m n ℝ} {P22 : Matrix n n ℝ} (hP22 : P22.PosDef)
    (R : Matrix m m ℝ) : (Rᴴ * (P12 * P22⁻¹ * P12ᴴ) * R).PosSemidef := by
  have h := hP22.inv.posSemidef.conjTranspose_mul_mul_same (P12ᴴ * R)
  have e : (P12ᴴ * R)ᴴ * P22⁻¹ * (P12ᴴ * R) = Rᴴ * (P12 * P22⁻¹ * P12ᴴ) * R := by
    simp only [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
  rwa [e] at h

/-- `I - A_R` is positive definite when the Schur complement `P₁₁ - M` is. -/
theorem one_sub_rate_posDef {P11 : Matrix m m ℝ} {P12 : Matrix m n ℝ} {P22 : Matrix n n ℝ}
    (hS : (P11 - P12 * P22⁻¹ * P12ᴴ).PosDef) {R : Matrix m m ℝ}
    (hR : Rᴴ * P11 * R = 1) (hRinj : Function.Injective R.mulVec) :
    (1 - Rᴴ * (P12 * P22⁻¹ * P12ᴴ) * R).PosDef := by
  have h := hS.conjTranspose_mul_mul_same hRinj
  have e : Rᴴ * (P11 - P12 * P22⁻¹ * P12ᴴ) * R = 1 - Rᴴ * (P12 * P22⁻¹ * P12ᴴ) * R := by
    rw [Matrix.mul_sub, Matrix.sub_mul, hR]
  rwa [e] at h

/-- **Spectrum of A (T-SP)**: every eigenvalue `μ` of `A_R` satisfies
`0 ≤ μ < 1`. -/
theorem rate_eigen_mem {P11 : Matrix m m ℝ} {P12 : Matrix m n ℝ} {P22 : Matrix n n ℝ}
    (hP22 : P22.PosDef) (hS : (P11 - P12 * P22⁻¹ * P12ᴴ).PosDef) {R : Matrix m m ℝ}
    (hR : Rᴴ * P11 * R = 1) (hRinj : Function.Injective R.mulVec)
    {μ : ℝ} {v : m → ℝ} (hv : v ≠ 0)
    (hev : (Rᴴ * (P12 * P22⁻¹ * P12ᴴ) * R) *ᵥ v = μ • v) :
    0 ≤ μ ∧ μ < 1 := by
  have hq : 0 < v ⬝ᵥ v := by
    have := (Matrix.PosDef.one (n := m) (R := ℝ)).dotProduct_mulVec_pos hv
    simpa using this
  have h1 := (rate_posSemidef (P12 := P12) hP22 R).dotProduct_mulVec_nonneg v
  have h2 := (one_sub_rate_posDef hS hR hRinj).dotProduct_mulVec_pos hv
  rw [hev] at h1
  rw [Matrix.sub_mulVec, Matrix.one_mulVec, hev] at h2
  simp only [star_trivial, dotProduct_smul, dotProduct_sub, smul_eq_mul] at h1 h2
  constructor <;> nlinarith

/-- **Remark 8**: `R⁻¹ T R = A_R` with `T = P₁₁⁻¹ P₁₂ P₂₂⁻¹ P₁₂ᴴ`, so `T`
and `A_R` have the same eigenvalues. `T` uses only the blocks of `P`. -/
theorem rate_similar_T {P11 : Matrix m m ℝ} {P12 : Matrix m n ℝ} {P22 : Matrix n n ℝ}
    {R : Matrix m m ℝ} (hR : Rᴴ * P11 * R = 1) (hRu : IsUnit R.det) :
    R⁻¹ * (P11⁻¹ * (P12 * P22⁻¹ * P12ᴴ)) * R = Rᴴ * (P12 * P22⁻¹ * P12ᴴ) * R := by
  rw [inv_eq_of_whitening hR hRu]
  rw [show R⁻¹ * (R * Rᴴ * (P12 * P22⁻¹ * P12ᴴ)) * R
      = (R⁻¹ * R) * (Rᴴ * (P12 * P22⁻¹ * P12ᴴ) * R) by simp only [Matrix.mul_assoc]]
  rw [Matrix.nonsing_inv_mul _ hRu, Matrix.one_mul]

/-- **Schur complement of a positive-definite block matrix**: if
`P = [P₁₁ P₁₂; P₁₂ᴴ P₂₂] ≻ 0`, then `P₂₂ ≻ 0` and
`P₁₁ - P₁₂ P₂₂⁻¹ P₁₂ᴴ ≻ 0`. -/
theorem schur_posDef {P11 : Matrix m m ℝ} {P12 : Matrix m n ℝ} {P22 : Matrix n n ℝ}
    (hP : (fromBlocks P11 P12 P12ᴴ P22).PosDef) :
    P22.PosDef ∧ (P11 - P12 * P22⁻¹ * P12ᴴ).PosDef := by
  have hP22 : P22.PosDef := by
    have h := hP.submatrix (e := (Sum.inr : n → m ⊕ n)) Sum.inr_injective
    have e : (fromBlocks P11 P12 P12ᴴ P22).submatrix (Sum.inr : n → m ⊕ n) Sum.inr = P22 := by
      ext i j
      simp
    rwa [e] at h
  refine ⟨hP22, ?_⟩
  let _ := hP22.isUnit.invertible
  have hpsd : (P11 - P12 * P22⁻¹ * P12ᴴ).PosSemidef :=
    (PosDef.fromBlocks₂₂ P11 P12 hP22).mp hP.posSemidef
  rw [hpsd.posDef_iff_det_ne_zero]
  have hdet := det_fromBlocks₂₂ P11 P12 P12ᴴ P22
  rw [Matrix.invOf_eq_nonsing_inv] at hdet
  have hne : (fromBlocks P11 P12 P12ᴴ P22).det ≠ 0 := hP.det_pos.ne'
  rw [hdet] at hne
  exact right_ne_zero_of_mul hne

/-- **Spectrum of A (T-SP)**, with `P ≻ 0` as the only matrix hypothesis:
every eigenvalue of `A_R` lies in `[0, 1)`. -/
theorem rate_eigen_mem_of_posDef {P11 : Matrix m m ℝ} {P12 : Matrix m n ℝ}
    {P22 : Matrix n n ℝ} (hP : (fromBlocks P11 P12 P12ᴴ P22).PosDef) {R : Matrix m m ℝ}
    (hR : Rᴴ * P11 * R = 1) (hRinj : Function.Injective R.mulVec)
    {μ : ℝ} {v : m → ℝ} (hv : v ≠ 0)
    (hev : (Rᴴ * (P12 * P22⁻¹ * P12ᴴ) * R) *ᵥ v = μ • v) :
    0 ≤ μ ∧ μ < 1 :=
  rate_eigen_mem (schur_posDef hP).1 (schur_posDef hP).2 hR hRinj hv hev

end Core27
