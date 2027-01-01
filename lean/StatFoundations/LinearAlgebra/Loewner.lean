module

public import StatFoundations.LinearAlgebra.SimultaneousDiag

/-!
# Loewner-order facts for positive (semi)definite matrices

General lemmas for Core 29's rate quantities, proved through the
simultaneous diagonalization of `SimultaneousDiag.lean`:

* `exists_pos_smul_le`: for `A ≻ 0` and `B ⪰ 0` there is `ε > 0` with
  `A ⪰ εB`;
* `sub_inv_add_inv_posSemidef`: for `Ψ ≻ 0` and `C ⪰ κΨ⁻¹` with `κ ≥ 0`,
  `Ψ - (C + Ψ⁻¹)⁻¹ ⪰ κ/(1 + κ) · Ψ`. With `κ = 0`: `(C + Ψ⁻¹)⁻¹ ⪯ Ψ`.
  (`C ⪰ κΨ⁻¹` is `λ_min(Ψ^{1/2} C Ψ^{1/2}) ≥ κ`, without square roots.)
* `inv_sub_inv_posSemidef`: for `B ≻ 0` and `A ⪰ B`, `B⁻¹ ⪰ A⁻¹` (the
  inverse is antitone in the Loewner order);
* `quad_rect`: `(Av)ᵀG(Av) = vᵀ(AᵀGA)v` for rectangular `A`.

Nothing is assumed.
-/

@[expose] public section

open Matrix

namespace StatFoundations

/-- `(Av)ᵀG(Av) = vᵀ(AᵀGA)v`. -/
lemma quad_rect {m n : Type*} [Fintype m] [Fintype n] (A : Matrix m n ℝ) (G : Matrix m m ℝ)
    (v : n → ℝ) : (A *ᵥ v) ⬝ᵥ (G *ᵥ (A *ᵥ v)) = v ⬝ᵥ ((Aᵀ * G * A) *ᵥ v) := by
  rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec v Aᵀ,
    Matrix.vecMul_transpose]

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- For `A ≻ 0` and `B ⪰ 0` there is `ε > 0` with `A - εB ⪰ 0`. -/
theorem exists_pos_smul_le {A B : Matrix ι ι ℝ} (hA : A.PosDef) (hB : B.PosSemidef) :
    ∃ ε : ℝ, 0 < ε ∧ (A - ε • B).PosSemidef := by
  obtain ⟨W, V, d, hVW, hW2, hW1⟩ := exists_simultaneous_diag hB hA
  have hd : ∀ j, 0 ≤ d j := by
    have h := hB.mul_mul_conjTranspose_same W
    rw [hW1] at h
    exact posSemidef_diagonal_iff.1 h
  have hs : 0 ≤ ∑ j, d j := Finset.sum_nonneg fun j _ => hd j
  refine ⟨1 / (1 + ∑ j, d j), div_pos one_pos (by linarith), ?_⟩
  have e : A - (1 / (1 + ∑ j, d j)) • B
      = V * diagonal (fun j => 1 - 1 / (1 + ∑ k, d k) * d j) * Vᴴ := by
    rw [show diagonal (fun j => 1 - 1 / (1 + ∑ k, d k) * d j)
        = 1 - (1 / (1 + ∑ k, d k)) • diagonal d by
      ext i k
      by_cases h : i = k <;> simp [h]]
    rw [simul_S2 hVW hW2, simul_S1 hVW hW1]
    simp only [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one, Matrix.mul_smul, Matrix.smul_mul]
  rw [e]
  refine (posSemidef_diagonal_iff.2 fun j => ?_).mul_mul_conjTranspose_same V
  have hj : d j ≤ ∑ k, d k := Finset.single_le_sum (fun k _ => hd k) (Finset.mem_univ j)
  have hle : 1 / (1 + ∑ k, d k) * d j ≤ 1 := by
    rw [div_mul_eq_mul_div, one_mul, div_le_one (by linarith)]
    linarith
  linarith

/-- **`Ψ - (C + Ψ⁻¹)⁻¹ ⪰ κ/(1 + κ) · Ψ`** for `Ψ ≻ 0`, `C ⪰ 0` and `C ⪰ κΨ⁻¹`,
`κ ≥ 0`. -/
theorem sub_inv_add_inv_posSemidef {Psi C : Matrix ι ι ℝ} (hPsi : Psi.PosDef) (hC : C.PosSemidef)
    {κ : ℝ} (hκ : 0 ≤ κ) (hCκ : (C - κ • Psi⁻¹).PosSemidef) :
    (Psi - (C + Psi⁻¹)⁻¹ - (κ / (1 + κ)) • Psi).PosSemidef := by
  obtain ⟨W, V, d, hVW, hW2, hW1⟩ := exists_simultaneous_diag hC hPsi.inv
  have hd : ∀ j, κ ≤ d j := by
    intro j
    have h := hCκ.mul_mul_conjTranspose_same W
    rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_smul, Matrix.smul_mul, hW1, hW2] at h
    have h' := h.diag_nonneg (i := j)
    simp at h'
    linarith
  have hdet : IsUnit Psi.det := isUnit_iff_ne_zero.2 hPsi.det_pos.ne'
  have hPsi_eq : Psi = Wᴴ * W := by
    rw [← simul_S2inv hVW hW2, Matrix.nonsing_inv_nonsing_inv _ hdet]
  have hW1' : W * (C + Psi⁻¹) * Wᴴ = diagonal (fun j => d j + 1) := by
    rw [Matrix.mul_add, Matrix.add_mul, hW1, hW2, ← diagonal_one, diagonal_add]
  have hinv : (C + Psi⁻¹)⁻¹ = Wᴴ * diagonal (fun j => (d j + 1)⁻¹) * W :=
    simul_S1inv hVW hW1' fun j => (by linarith [hd j] : (0 : ℝ) < d j + 1).ne'
  rw [hinv, hPsi_eq]
  have e : Wᴴ * W - Wᴴ * diagonal (fun j => (d j + 1)⁻¹) * W - (κ / (1 + κ)) • (Wᴴ * W)
      = Wᴴ * diagonal (fun j => 1 - (d j + 1)⁻¹ - κ / (1 + κ)) * W := by
    rw [show diagonal (fun j => 1 - (d j + 1)⁻¹ - κ / (1 + κ))
        = 1 - diagonal (fun j => (d j + 1)⁻¹) - (κ / (1 + κ)) • 1 by
      ext i k
      by_cases h : i = k <;> simp [h]]
    simp only [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one, Matrix.mul_smul, Matrix.smul_mul]
  rw [e]
  refine (posSemidef_diagonal_iff.2 fun j => ?_).conjTranspose_mul_mul_same W
  have h1 : 0 < d j + 1 := by linarith [hd j]
  have h2 : 0 < 1 + κ := by linarith
  have key : (d j + 1)⁻¹ + κ / (1 + κ) ≤ 1 := by
    rw [inv_eq_one_div, div_add_div _ _ h1.ne' h2.ne', div_le_one (mul_pos h1 h2)]
    nlinarith [hd j]
  linarith

/-- **The inverse is antitone:** for `B ≻ 0` and `A - B ⪰ 0`, `B⁻¹ - A⁻¹ ⪰ 0`. -/
theorem inv_sub_inv_posSemidef {A B : Matrix ι ι ℝ} (hB : B.PosDef) (hAB : (A - B).PosSemidef) :
    (B⁻¹ - A⁻¹).PosSemidef := by
  obtain ⟨W, V, d, hVW, hW2, hW1⟩ := exists_simultaneous_diag hAB hB
  have hd : ∀ j, 0 ≤ d j := by
    have h := hAB.mul_mul_conjTranspose_same W
    rw [hW1] at h
    exact posSemidef_diagonal_iff.1 h
  have hA : W * A * Wᴴ = diagonal (fun j => d j + 1) := by
    rw [show A = (A - B) + B from (sub_add_cancel A B).symm, Matrix.mul_add, Matrix.add_mul,
      hW1, hW2, ← diagonal_one, diagonal_add]
  have hBinv : B⁻¹ = Wᴴ * W := simul_S2inv hVW hW2
  have hAinv : A⁻¹ = Wᴴ * diagonal (fun j => (d j + 1)⁻¹) * W :=
    simul_S1inv hVW hA fun j => (by linarith [hd j] : (0 : ℝ) < d j + 1).ne'
  rw [hAinv, hBinv]
  have e : Wᴴ * W - Wᴴ * diagonal (fun j => (d j + 1)⁻¹) * W
      = Wᴴ * diagonal (fun j => 1 - (d j + 1)⁻¹) * W := by
    rw [show diagonal (fun j => 1 - (d j + 1)⁻¹) = 1 - diagonal (fun j => (d j + 1)⁻¹) by
      ext i k
      by_cases h : i = k <;> simp [h]]
    simp only [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one]
  rw [e]
  refine (posSemidef_diagonal_iff.2 fun j => ?_).conjTranspose_mul_mul_same W
  have h1 : 0 < d j + 1 := by linarith [hd j]
  have key : (d j + 1)⁻¹ ≤ 1 := by
    rw [inv_eq_one_div, div_le_one h1]
    linarith [hd j]
  linarith

end StatFoundations
