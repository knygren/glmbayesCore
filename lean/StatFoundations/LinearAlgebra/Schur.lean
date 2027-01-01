module

public import Mathlib

/-!
# Block matrices: block inverse and Schur complements

Moved from `Core27/BlockInverse.lean` and `Core27/RateMatrix.lean`
(31 Dec 2026).

* `blockInv_schur`, `blockInv_offdiag`: the blocks of `Σ = P⁻¹` read off
  `P Σ = I` (Core 27's Remark 12);
* `inv_eq_of_whitening`: if `Rᴴ P R = I` with `R` invertible, `P⁻¹ = R Rᴴ`;
* `schur_posDef`: the Schur complement of a positive-definite block matrix
  is positive definite.
-/

@[expose] public section

open Matrix

namespace StatFoundations

variable {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]

/-- **Block inverse, first column** (Core 27's Remark 12): from `P Σ = I` with `P₂₂` invertible,
`Σ₂₁ = -P₂₂⁻¹ P₂₁ Σ₁₁` and `(P₁₁ - P₁₂ P₂₂⁻¹ P₂₁) Σ₁₁ = I`. -/
theorem blockInv_schur {P11 : Matrix m m ℝ} {P12 : Matrix m n ℝ} {P21 : Matrix n m ℝ}
    {P22 : Matrix n n ℝ} {S11 : Matrix m m ℝ} {S12 : Matrix m n ℝ} {S21 : Matrix n m ℝ}
    {S22 : Matrix n n ℝ}
    (h : fromBlocks P11 P12 P21 P22 * fromBlocks S11 S12 S21 S22 = 1)
    (h22 : IsUnit P22.det) :
    S21 = -(P22⁻¹ * P21 * S11) ∧ (P11 - P12 * P22⁻¹ * P21) * S11 = 1 := by
  rw [fromBlocks_multiply, ← fromBlocks_one, fromBlocks_inj] at h
  obtain ⟨h1, -, h3, -⟩ := h
  have hS21 : S21 = -(P22⁻¹ * P21 * S11) := by
    have e : P22 * S21 = -(P21 * S11) := by
      rw [eq_neg_iff_add_eq_zero, add_comm]
      exact h3
    calc S21 = P22⁻¹ * (P22 * S21) := by
          rw [← Matrix.mul_assoc, Matrix.nonsing_inv_mul _ h22, Matrix.one_mul]
      _ = -(P22⁻¹ * P21 * S11) := by
          rw [e, Matrix.mul_neg, Matrix.mul_assoc]
  refine ⟨hS21, ?_⟩
  rw [hS21] at h1
  rw [← h1]
  simp only [sub_eq_add_neg, Matrix.add_mul, Matrix.neg_mul, Matrix.mul_neg, Matrix.mul_assoc]

/-- **Block inverse, off-diagonal** (Core 27's Remark 12): from `P Σ = I` with `P₁₁` invertible,
`Σ₁₂ = -P₁₁⁻¹ P₁₂ Σ₂₂`. -/
theorem blockInv_offdiag {P11 : Matrix m m ℝ} {P12 : Matrix m n ℝ} {P21 : Matrix n m ℝ}
    {P22 : Matrix n n ℝ} {S11 : Matrix m m ℝ} {S12 : Matrix m n ℝ} {S21 : Matrix n m ℝ}
    {S22 : Matrix n n ℝ}
    (h : fromBlocks P11 P12 P21 P22 * fromBlocks S11 S12 S21 S22 = 1)
    (h11 : IsUnit P11.det) :
    S12 = -(P11⁻¹ * P12 * S22) := by
  rw [fromBlocks_multiply, ← fromBlocks_one, fromBlocks_inj] at h
  obtain ⟨-, h2, -, -⟩ := h
  have e : P11 * S12 = -(P12 * S22) := by
    rw [eq_neg_iff_add_eq_zero]
    exact h2
  calc S12 = P11⁻¹ * (P11 * S12) := by
        rw [← Matrix.mul_assoc, Matrix.nonsing_inv_mul _ h11, Matrix.one_mul]
    _ = -(P11⁻¹ * P12 * S22) := by
        rw [e, Matrix.mul_neg, Matrix.mul_assoc]

/-- If `Rᴴ P₁₁ R = I` and `R` is invertible, then `P₁₁⁻¹ = R Rᴴ`. -/
theorem inv_eq_of_whitening {P11 R : Matrix m m ℝ} (hR : Rᴴ * P11 * R = 1)
    (hRu : IsUnit R.det) : P11⁻¹ = R * Rᴴ := by
  apply Matrix.inv_eq_left_inv
  have h1 : R * Rᴴ * P11 * R = R := by
    rw [Matrix.mul_assoc R, Matrix.mul_assoc R, hR, Matrix.mul_one]
  have h2 := congrArg (fun X => X * R⁻¹) h1
  simpa [Matrix.mul_assoc, Matrix.mul_nonsing_inv _ hRu] using h2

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

end StatFoundations
