module

public import TwoBlockGibbs.LogConcaveGroups.Defs
public import StatFoundations.LinearAlgebra.Loewner

/-!
# Core 29: the Gaussian rate ρ^G (Lemma 2.11, Corollaries 4.2–4.4)

Round 2. Linear algebra on `M(C) = Σᵢ Aᵢᵀ(Cᵢ + Ψᵢ⁻¹)⁻¹Aᵢ` (`Model.Mmat`) and
`ρ^G(C) = inf{ρ ≥ 0 : M(C) ⪯ ρP₀}` (`Model.rhoG`).

* `Mmat_zero`: `M(0) = P₀ - Λ`, since `AᵢᵀΨᵢAᵢ = HᵢᵀΨᵢ⁻¹Hᵢ`.
* `P0_sub_Mmat`: `P₀ - M(C) = Λ + Σᵢ Aᵢᵀ[Ψᵢ - (Cᵢ + Ψᵢ⁻¹)⁻¹]Aᵢ` (the identity
  in the proof of Lemma 2.11), and each bracket is `⪰ 0` (`gapMat_posSemidef`).
* `rhoG_le_one`: `ρ^G(C) ≤ 1` for `C ⪰ 0` (Lemma 2.11: `ρ_hi ≤ 1` always).
* **Corollary 4.2** (`corollary4_2`, `rhoG_zero_lt_one`): `ρ^G(C) ≤ ρ^G(0)`,
  and `ρ^G(0) < 1` under Assumption PP.
* **Corollary 4.4** (`corollary4_4`, `corollary4_4_lt_one`): if
  `Cᵢ ⪰ κΨᵢ⁻¹` for every `i` (`κ ≤ λ_min(Ψᵢ^{1/2}Cᵢ Ψᵢ^{1/2})`), then
  `ρ^G(C) ≤ ρ^G(0)/(1 + κ) ≤ 1/(1 + κ)`. No condition on `Λ` or `P₀` is needed.
* **Lemma 2.11** (`lemma2_11`): for `P₀ ≻ 0` and `C ⪰ 0`, `ρ^G(C) < 1` iff
  no `v ≠ 0` has `Λv = 0` and `CᵢHᵢv = 0` for every `i`.

Corollary 4.3 is Corollary 4.2 with every floor `0`: `ρ_hi = ρ^G(0)`, which
is the definition. Its scalar criterion (`inf(-ℓ'') = 0`) is about the
families and is left to Appendix E. Nothing is assumed.
-/

@[expose] public section

open Matrix

namespace TwoBlockGibbs.LogConcaveGroups

namespace Model

variable {J p q : ℕ} (M : Model J p q)

/-! ### Preliminaries -/

lemma Psi_isUnit_det (i : Fin J) : IsUnit (M.Psi i).det :=
  isUnit_iff_ne_zero.2 (M.Psi_posDef i).det_pos.ne'

lemma Psi_transpose (i : Fin J) : (M.Psi i)ᵀ = M.Psi i := by
  have h := (M.Psi_posDef i).isHermitian.eq
  rwa [conjTranspose_eq_transpose_of_trivial] at h

lemma Psi_inv_transpose (i : Fin J) : ((M.Psi i)⁻¹)ᵀ = (M.Psi i)⁻¹ := by
  rw [Matrix.transpose_nonsing_inv, M.Psi_transpose i]

/-- `AᵀGA ⪰ 0` for `G ⪰ 0`. -/
lemma conj_posSemidef {G : Matrix (Fin q) (Fin q) ℝ} (hG : G.PosSemidef)
    (A : Matrix (Fin q) (Fin p) ℝ) : (Aᵀ * G * A).PosSemidef := by
  have h := hG.conjTranspose_mul_mul_same A
  rwa [conjTranspose_eq_transpose_of_trivial] at h

/-- `AᵢᵀΨᵢAᵢ = HᵢᵀΨᵢ⁻¹Hᵢ`. -/
lemma A_Psi_A (i : Fin J) : (M.A i)ᵀ * M.Psi i * M.A i = (M.H i)ᵀ * (M.Psi i)⁻¹ * M.H i := by
  unfold A
  rw [transpose_mul, M.Psi_inv_transpose i]
  simp only [Matrix.mul_assoc, Matrix.mul_nonsing_inv_cancel_left _ _ (M.Psi_isUnit_det i)]

theorem P0_posSemidef : M.P0.PosSemidef :=
  M.Lam_posSemidef.add (posSemidef_sum _ fun i _ =>
    conj_posSemidef (M.Psi_posDef i).inv.posSemidef (M.H i))

/-- The bracket `Ψᵢ - (Cᵢ + Ψᵢ⁻¹)⁻¹` of the proof of Lemma 2.11. -/
noncomputable def gapMat (C : Fin J → Matrix (Fin q) (Fin q) ℝ) (i : Fin J) :
    Matrix (Fin q) (Fin q) ℝ :=
  M.Psi i - (C i + (M.Psi i)⁻¹)⁻¹

theorem gapMat_sub_posSemidef {C : Fin J → Matrix (Fin q) (Fin q) ℝ} {i : Fin J}
    (hC : (C i).PosSemidef) {κ : ℝ} (hκ : 0 ≤ κ) (hCκ : (C i - κ • (M.Psi i)⁻¹).PosSemidef) :
    (M.gapMat C i - (κ / (1 + κ)) • M.Psi i).PosSemidef :=
  StatFoundations.sub_inv_add_inv_posSemidef (M.Psi_posDef i) hC hκ hCκ

theorem gapMat_posSemidef {C : Fin J → Matrix (Fin q) (Fin q) ℝ} {i : Fin J}
    (hC : (C i).PosSemidef) : (M.gapMat C i).PosSemidef := by
  simpa using M.gapMat_sub_posSemidef hC le_rfl (by simpa using hC)

/-! ### The identities -/

lemma Mmat_zero_eq : M.Mmat 0 = ∑ i, (M.A i)ᵀ * M.Psi i * M.A i := by
  unfold Mmat
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Pi.zero_apply, zero_add, Matrix.nonsing_inv_nonsing_inv _ (M.Psi_isUnit_det i)]

/-- `M(0) = P₀ - Λ`. -/
theorem Mmat_zero : M.Mmat 0 = M.P0 - M.Lam := by
  rw [M.Mmat_zero_eq, P0, add_sub_cancel_left]
  exact Finset.sum_congr rfl fun i _ => M.A_Psi_A i

theorem Mmat_zero_sub (C : Fin J → Matrix (Fin q) (Fin q) ℝ) :
    M.Mmat 0 - M.Mmat C = ∑ i, (M.A i)ᵀ * M.gapMat C i * M.A i := by
  rw [M.Mmat_zero_eq, Mmat, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [gapMat, Matrix.mul_sub, Matrix.sub_mul]

/-- `P₀ - M(C) = Λ + Σᵢ Aᵢᵀ[Ψᵢ - (Cᵢ + Ψᵢ⁻¹)⁻¹]Aᵢ`. -/
theorem P0_sub_Mmat (C : Fin J → Matrix (Fin q) (Fin q) ℝ) :
    M.P0 - M.Mmat C = M.Lam + ∑ i, (M.A i)ᵀ * M.gapMat C i * M.A i := by
  rw [← M.Mmat_zero_sub C, M.Mmat_zero]
  abel

theorem sum_gap_posSemidef {C : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hC : ∀ i, (C i).PosSemidef) : (∑ i, (M.A i)ᵀ * M.gapMat C i * M.A i).PosSemidef :=
  posSemidef_sum _ fun i _ => conj_posSemidef (M.gapMat_posSemidef (hC i)) _

/-- `M(C) ⪯ M(0)` for `C ⪰ 0`. -/
theorem Mmat_zero_sub_posSemidef {C : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hC : ∀ i, (C i).PosSemidef) : (M.Mmat 0 - M.Mmat C).PosSemidef := by
  rw [M.Mmat_zero_sub C]
  exact M.sum_gap_posSemidef hC

/-- `M(C) ⪯ (1 + κ)⁻¹ M(0)` when every `Cᵢ ⪰ κΨᵢ⁻¹`. -/
theorem Mmat_strong {C : Fin J → Matrix (Fin q) (Fin q) ℝ} (hC : ∀ i, (C i).PosSemidef)
    {κ : ℝ} (hκ : 0 ≤ κ) (hCκ : ∀ i, (C i - κ • (M.Psi i)⁻¹).PosSemidef) :
    ((1 + κ)⁻¹ • M.Mmat 0 - M.Mmat C).PosSemidef := by
  have hk : (1 + κ)⁻¹ = 1 - κ / (1 + κ) := by
    have h2 : (1 + κ) ≠ 0 := by linarith
    rw [eq_sub_iff_add_eq, inv_eq_one_div, ← add_div, div_self h2]
  have e : (1 + κ)⁻¹ • M.Mmat 0 - M.Mmat C
      = ∑ i, (M.A i)ᵀ * (M.gapMat C i - (κ / (1 + κ)) • M.Psi i) * M.A i := by
    calc (1 + κ)⁻¹ • M.Mmat 0 - M.Mmat C
        = (M.Mmat 0 - M.Mmat C) - (κ / (1 + κ)) • M.Mmat 0 := by
          rw [hk, sub_smul, one_smul]
          abel
      _ = ∑ i, ((M.A i)ᵀ * M.gapMat C i * M.A i
            - (κ / (1 + κ)) • ((M.A i)ᵀ * M.Psi i * M.A i)) := by
          rw [M.Mmat_zero_sub C, M.Mmat_zero_eq, Finset.smul_sum, ← Finset.sum_sub_distrib]
      _ = ∑ i, (M.A i)ᵀ * (M.gapMat C i - (κ / (1 + κ)) • M.Psi i) * M.A i :=
          Finset.sum_congr rfl fun i _ => by
            rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_smul, Matrix.smul_mul]
  rw [e]
  exact posSemidef_sum _ fun i _ =>
    conj_posSemidef (M.gapMat_sub_posSemidef (hC i) hκ (hCκ i)) _

/-! ### The rate -/

theorem rhoG_nonneg (C : Fin J → Matrix (Fin q) (Fin q) ℝ) : 0 ≤ M.rhoG C :=
  Real.sInf_nonneg fun _ h => h.1

theorem rhoG_le {C : Fin J → Matrix (Fin q) (Fin q) ℝ} {ρ : ℝ} (hρ : 0 ≤ ρ)
    (h : (ρ • M.P0 - M.Mmat C).PosSemidef) : M.rhoG C ≤ ρ :=
  csInf_le ⟨0, fun _ h => h.1⟩ ⟨hρ, h⟩

theorem one_mem {C : Fin J → Matrix (Fin q) (Fin q) ℝ} (hC : ∀ i, (C i).PosSemidef) :
    ((1 : ℝ) • M.P0 - M.Mmat C).PosSemidef := by
  rw [one_smul, M.P0_sub_Mmat C]
  exact M.Lam_posSemidef.add (M.sum_gap_posSemidef hC)

/-- **`ρ^G(C) ≤ 1`** for `C ⪰ 0` (Lemma 2.11: under LC and LB, `ρ_hi ≤ 1`). -/
theorem rhoG_le_one {C : Fin J → Matrix (Fin q) (Fin q) ℝ} (hC : ∀ i, (C i).PosSemidef) :
    M.rhoG C ≤ 1 :=
  M.rhoG_le zero_le_one (M.one_mem hC)

lemma zero_posSemidef : ∀ i, ((0 : Fin J → Matrix (Fin q) (Fin q) ℝ) i).PosSemidef :=
  fun _ => PosSemidef.zero

/-- **Corollary 4.2.** `ρ^G(C) ≤ ρ^G(0)` for `C ⪰ 0`: the floors only lower
the rate. -/
theorem corollary4_2 {C : Fin J → Matrix (Fin q) (Fin q) ℝ} (hC : ∀ i, (C i).PosSemidef) :
    M.rhoG C ≤ M.rhoG 0 := by
  refine le_csInf ?_ ?_
  · exact ⟨1, zero_le_one, M.one_mem zero_posSemidef⟩
  rintro ρ ⟨hρ, h⟩
  apply M.rhoG_le hρ
  have h' := h.add (M.Mmat_zero_sub_posSemidef hC)
  rwa [sub_add_sub_cancel] at h'

/-- **Corollary 4.2.** Under Assumption PP, `ρ^G(0) < 1`. -/
theorem rhoG_zero_lt_one (hPP : M.PP) : M.rhoG 0 < 1 := by
  obtain ⟨ε, hε, h⟩ := StatFoundations.exists_pos_smul_le hPP M.P0_posSemidef
  have hmem : ((1 - min ε 1) • M.P0 - M.Mmat 0).PosSemidef := by
    have e : (1 - min ε 1) • M.P0 - M.Mmat 0
        = (M.Lam - ε • M.P0) + (ε - min ε 1) • M.P0 := by
      rw [M.Mmat_zero, sub_smul, sub_smul, one_smul]
      abel
    rw [e]
    exact h.add (M.P0_posSemidef.smul (sub_nonneg.2 (min_le_left _ _)))
  have hpos : 0 < min ε 1 := lt_min hε one_pos
  calc M.rhoG 0 ≤ 1 - min ε 1 := M.rhoG_le (sub_nonneg.2 (min_le_right _ _)) hmem
    _ < 1 := by linarith

/-- **Corollary 4.4.** If `Cᵢ ⪰ κΨᵢ⁻¹` for every `i`, with `κ ≥ 0`, then
`ρ^G(C) ≤ ρ^G(0)/(1 + κ)`. -/
theorem corollary4_4 {C : Fin J → Matrix (Fin q) (Fin q) ℝ} (hC : ∀ i, (C i).PosSemidef)
    {κ : ℝ} (hκ : 0 ≤ κ) (hCκ : ∀ i, (C i - κ • (M.Psi i)⁻¹).PosSemidef) :
    M.rhoG C ≤ M.rhoG 0 / (1 + κ) := by
  have h1 : 0 < 1 + κ := by linarith
  rw [le_div_iff₀ h1]
  refine le_csInf ?_ ?_
  · exact ⟨1, zero_le_one, M.one_mem zero_posSemidef⟩
  rintro ρ ⟨hρ, h⟩
  rw [← le_div_iff₀ h1]
  apply M.rhoG_le (div_nonneg hρ h1.le)
  have h' := (h.smul (inv_nonneg.2 h1.le)).add (M.Mmat_strong hC hκ hCκ)
  convert h' using 1
  rw [smul_sub, smul_smul, div_eq_inv_mul]
  abel

/-- **Corollary 4.4.** With `κ > 0`, `ρ^G(C) ≤ 1/(1 + κ) < 1`: Condition R
holds for every prior. -/
theorem corollary4_4_lt_one {C : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hC : ∀ i, (C i).PosSemidef) {κ : ℝ} (hκ : 0 < κ)
    (hCκ : ∀ i, (C i - κ • (M.Psi i)⁻¹).PosSemidef) :
    M.rhoG C ≤ 1 / (1 + κ) ∧ 1 / (1 + κ) < 1 := by
  have h1 : 0 < 1 + κ := by linarith
  refine ⟨(M.corollary4_4 hC hκ.le hCκ).trans ?_, (div_lt_one h1).2 (by linarith)⟩
  exact div_le_div_of_nonneg_right (M.rhoG_le_one zero_posSemidef) h1.le

/-! ### Lemma 2.11 -/

lemma gapMat_mul_A {C : Fin J → Matrix (Fin q) (Fin q) ℝ} {i : Fin J}
    (hC : (C i).PosSemidef) :
    M.gapMat C i * M.A i = (C i + (M.Psi i)⁻¹)⁻¹ * C i * M.H i := by
  have hX : IsUnit (C i + (M.Psi i)⁻¹).det :=
    isUnit_iff_ne_zero.2 (Matrix.PosDef.posSemidef_add hC (M.Psi_posDef i).inv).det_pos.ne'
  have e : (C i + (M.Psi i)⁻¹)⁻¹ * C i = 1 - (C i + (M.Psi i)⁻¹)⁻¹ * (M.Psi i)⁻¹ := by
    rw [eq_sub_iff_add_eq, ← Matrix.mul_add, Matrix.nonsing_inv_mul _ hX]
  unfold gapMat A
  rw [e, Matrix.sub_mul, Matrix.sub_mul, Matrix.one_mul,
    Matrix.mul_nonsing_inv_cancel_left _ _ (M.Psi_isUnit_det i), Matrix.mul_assoc]

lemma gapMat_mulVec {C : Fin J → Matrix (Fin q) (Fin q) ℝ} {i : Fin J}
    (hC : (C i).PosSemidef) (v : Fin p → ℝ) :
    M.gapMat C i *ᵥ (M.A i *ᵥ v) = (C i + (M.Psi i)⁻¹)⁻¹ *ᵥ (C i *ᵥ (M.H i *ᵥ v)) := by
  rw [Matrix.mulVec_mulVec, M.gapMat_mul_A hC, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec]

/-- The quadratic form of `P₀ - M(C)`. -/
lemma quad_P0_sub_Mmat (C : Fin J → Matrix (Fin q) (Fin q) ℝ) (v : Fin p → ℝ) :
    v ⬝ᵥ ((M.P0 - M.Mmat C) *ᵥ v)
      = v ⬝ᵥ (M.Lam *ᵥ v) + ∑ i, (M.A i *ᵥ v) ⬝ᵥ (M.gapMat C i *ᵥ (M.A i *ᵥ v)) := by
  rw [M.P0_sub_Mmat C, add_mulVec, dotProduct_add, sum_mulVec, dotProduct_sum]
  congr 1
  exact Finset.sum_congr rfl fun i _ => (StatFoundations.quad_rect _ _ _).symm

/-- **Lemma 2.11.** For `P₀ ≻ 0` and floors `C ⪰ 0`, Condition R holds iff no
`v ≠ 0` has `Λv = 0` and `CᵢHᵢv = 0` for every `i`. -/
theorem lemma2_11 (hP0 : M.P0.PosDef) {C : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hC : ∀ i, (C i).PosSemidef) :
    M.rhoG C < 1 ↔
      ∀ v : Fin p → ℝ, M.Lam *ᵥ v = 0 → (∀ i, C i *ᵥ (M.H i *ᵥ v) = 0) → v = 0 := by
  have hterm : ∀ v i, 0 ≤ (M.A i *ᵥ v) ⬝ᵥ (M.gapMat C i *ᵥ (M.A i *ᵥ v)) := fun v i => by
    simpa using (M.gapMat_posSemidef (hC i)).dotProduct_mulVec_nonneg (M.A i *ᵥ v)
  have hLam : ∀ v, 0 ≤ v ⬝ᵥ (M.Lam *ᵥ v) := fun v => by
    simpa using M.Lam_posSemidef.dotProduct_mulVec_nonneg v
  constructor
  · intro hR v hΛ hCH
    obtain ⟨ρ, ⟨hρ0, hρ⟩, hρ1⟩ :=
      exists_lt_of_csInf_lt (s := {ρ : ℝ | 0 ≤ ρ ∧ (ρ • M.P0 - M.Mmat C).PosSemidef})
        ⟨1, zero_le_one, M.one_mem hC⟩ hR
    have hPD : (M.P0 - M.Mmat C).PosDef := by
      have e : M.P0 - M.Mmat C = (1 - ρ) • M.P0 + (ρ • M.P0 - M.Mmat C) := by
        rw [sub_smul, one_smul]
        abel
      rw [e]
      exact (hP0.smul (sub_pos.2 hρ1)).add_posSemidef hρ
    have hq : v ⬝ᵥ ((M.P0 - M.Mmat C) *ᵥ v) = 0 := by
      rw [M.quad_P0_sub_Mmat, hΛ, dotProduct_zero, zero_add]
      refine Finset.sum_eq_zero fun i _ => ?_
      rw [M.gapMat_mulVec (hC i), hCH i, mulVec_zero, dotProduct_zero]
    by_contra hv
    have := hPD.dotProduct_mulVec_pos hv
    simp only [star_trivial] at this
    linarith
  · intro hker
    have hpsd : (M.P0 - M.Mmat C).PosSemidef := by simpa using M.one_mem hC
    have hPD : (M.P0 - M.Mmat C).PosDef := by
      rw [hpsd.posDef_iff_mulVec_injective]
      intro x y hxy
      have h0 : (M.P0 - M.Mmat C) *ᵥ (x - y) = 0 := by rw [mulVec_sub, hxy, sub_self]
      have hq : (x - y) ⬝ᵥ ((M.P0 - M.Mmat C) *ᵥ (x - y)) = 0 := by rw [h0, dotProduct_zero]
      rw [M.quad_P0_sub_Mmat] at hq
      have hsum := Finset.sum_nonneg fun i (_ : i ∈ Finset.univ) => hterm (x - y) i
      have hΛq : (x - y) ⬝ᵥ (M.Lam *ᵥ (x - y)) = 0 := by linarith [hLam (x - y)]
      have hsq : ∑ i, (M.A i *ᵥ (x - y)) ⬝ᵥ (M.gapMat C i *ᵥ (M.A i *ᵥ (x - y))) = 0 := by
        linarith [hLam (x - y)]
      have hΛ : M.Lam *ᵥ (x - y) = 0 := by
        rw [← M.Lam_posSemidef.dotProduct_mulVec_zero_iff]
        simpa using hΛq
      have hCH : ∀ i, C i *ᵥ (M.H i *ᵥ (x - y)) = 0 := by
        intro i
        have hi := (Finset.sum_eq_zero_iff_of_nonneg fun j _ => hterm (x - y) j).1 hsq i
          (Finset.mem_univ i)
        have hg : M.gapMat C i *ᵥ (M.A i *ᵥ (x - y)) = 0 := by
          rw [← (M.gapMat_posSemidef (hC i)).dotProduct_mulVec_zero_iff]
          simpa using hi
        rw [M.gapMat_mulVec (hC i)] at hg
        have hX : IsUnit (C i + (M.Psi i)⁻¹).det :=
          isUnit_iff_ne_zero.2
            (Matrix.PosDef.posSemidef_add (hC i) (M.Psi_posDef i).inv).det_pos.ne'
        have := congrArg (fun w => (C i + (M.Psi i)⁻¹) *ᵥ w) hg
        simpa [Matrix.mulVec_mulVec, Matrix.mul_nonsing_inv _ hX,
          Matrix.mul_nonsing_inv_cancel_left _ _ hX] using this
      exact sub_eq_zero.1 (hker _ hΛ hCH)
    obtain ⟨ε, hε, h⟩ := StatFoundations.exists_pos_smul_le hPD M.P0_posSemidef
    have hmem : ((1 - min ε 1) • M.P0 - M.Mmat C).PosSemidef := by
      have e : (1 - min ε 1) • M.P0 - M.Mmat C
          = (M.P0 - M.Mmat C - ε • M.P0) + (ε - min ε 1) • M.P0 := by
        rw [sub_smul, sub_smul, one_smul]
        abel
      rw [e]
      exact h.add (M.P0_posSemidef.smul (sub_nonneg.2 (min_le_left _ _)))
    have hpos : 0 < min ε 1 := lt_min hε one_pos
    calc M.rhoG C ≤ 1 - min ε 1 := M.rhoG_le (sub_nonneg.2 (min_le_right _ _)) hmem
      _ < 1 := by linarith

end Model

end TwoBlockGibbs.LogConcaveGroups
