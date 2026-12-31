import Mathlib

/-!
# Core 27, Layer 2: block-inverse identities (Remark 12)

Plan item 2.1. Let `P = [P₁₁ P₁₂; P₂₁ P₂₂]` be the joint precision and
`Σ = [Σ₁₁ Σ₁₂; Σ₂₁ Σ₂₂]` its inverse, so that `P Σ = I`. Remark 12 is read
off the four block equations of `P Σ = I`:

* `Σ₂₁ = -P₂₂⁻¹ P₂₁ Σ₁₁` and `(P₁₁ - P₁₂ P₂₂⁻¹ P₂₁) Σ₁₁ = I`, which gives
  `Σ₁₁⁻¹ = P₁₁ - P₁₂ P₂₂⁻¹ P₂₁`;
* `Σ₁₂ = -P₁₁⁻¹ P₁₂ Σ₂₂`;
* hence `Σ₁₂ Σ₂₂⁻¹ = -P₁₁⁻¹ P₁₂` and `Σ₂₁ Σ₁₁⁻¹ = -P₂₂⁻¹ P₂₁`, and
  `T = Σ₁₂ Σ₂₂⁻¹ Σ₂₁ Σ₁₁⁻¹ = P₁₁⁻¹ P₁₂ P₂₂⁻¹ P₂₁`. These are the two forms of
  the mean-recursion matrix in Claim 2.

Pure linear algebra; no assumptions are used.
-/

open Matrix

namespace Core27

variable {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]

/-- **Remark 12** (first part): from `P Σ = I` with `P₂₂` invertible,
`Σ₂₁ = -P₂₂⁻¹ P₂₁ Σ₁₁` and `(P₁₁ - P₁₂ P₂₂⁻¹ P₂₁) Σ₁₁ = I`. -/
theorem remark12_schur {P11 : Matrix m m ℝ} {P12 : Matrix m n ℝ} {P21 : Matrix n m ℝ}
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

/-- **Remark 12** (second part): from `P Σ = I` with `P₁₁` invertible,
`Σ₁₂ = -P₁₁⁻¹ P₁₂ Σ₂₂`. -/
theorem remark12_offdiag {P11 : Matrix m m ℝ} {P12 : Matrix m n ℝ} {P21 : Matrix n m ℝ}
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

/-- **Claim 2 / Remark 8, the two forms of `T`**: with `P Σ = I` and the
blocks `P₁₁`, `P₂₂`, `Σ₁₁`, `Σ₂₂` invertible,
`Σ₁₂ Σ₂₂⁻¹ Σ₂₁ Σ₁₁⁻¹ = P₁₁⁻¹ P₁₂ P₂₂⁻¹ P₂₁`. -/
theorem T_two_forms {P11 : Matrix m m ℝ} {P12 : Matrix m n ℝ} {P21 : Matrix n m ℝ}
    {P22 : Matrix n n ℝ} {S11 : Matrix m m ℝ} {S12 : Matrix m n ℝ} {S21 : Matrix n m ℝ}
    {S22 : Matrix n n ℝ}
    (h : fromBlocks P11 P12 P21 P22 * fromBlocks S11 S12 S21 S22 = 1)
    (h11 : IsUnit P11.det) (h22 : IsUnit P22.det)
    (hS11 : IsUnit S11.det) (hS22 : IsUnit S22.det) :
    S12 * S22⁻¹ * S21 * S11⁻¹ = P11⁻¹ * P12 * P22⁻¹ * P21 := by
  have h12 := remark12_offdiag h h11
  have h21 := (remark12_schur h h22).1
  have a : S12 * S22⁻¹ = -(P11⁻¹ * P12) := by
    rw [h12, Matrix.neg_mul, Matrix.mul_assoc, Matrix.mul_nonsing_inv _ hS22, Matrix.mul_one]
  have b : S21 * S11⁻¹ = -(P22⁻¹ * P21) := by
    rw [h21, Matrix.neg_mul, Matrix.mul_assoc, Matrix.mul_nonsing_inv _ hS11, Matrix.mul_one]
  calc S12 * S22⁻¹ * S21 * S11⁻¹ = (S12 * S22⁻¹) * (S21 * S11⁻¹) := by
        simp only [Matrix.mul_assoc]
    _ = P11⁻¹ * P12 * P22⁻¹ * P21 := by
        rw [a, b, Matrix.neg_mul, Matrix.mul_neg, neg_neg]
        simp only [Matrix.mul_assoc]

end Core27
