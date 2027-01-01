module

public import TwoBlockGibbs.LogConcaveGroups.TotalVariationBound
public import StatFoundations.LinearAlgebra.Schur

/-!
# The joint posterior is strongly log-concave

On the joint coordinates `z = (γ, β)`, indexed by `Fin p ⊕ (Fin J × Fin q)`,
the negative log posterior `U = -jointExp` is `Q`-strongly convex for the
joint precision

`Q = [[P₀, -Aᵀ], [-A, diag(K_i^lo)]]`

(`jointPrec`): `U - ½zᵀQz` is an affine function of `γ` plus
`Σᵢ -(ℓᵢ(βᵢ) + ½βᵢᵀC_{i,min}βᵢ)`, convex by LB (`strongConvexWith_jointPot`).
Under Condition R, `Q ≻ 0` (`jointPrec_posDef`): by Cauchy–Schwarz in each
`K_i^lo`, `zᵀQz ≥ (1 - ρ_hi/t)‖γ‖²_{P₀} + (1 - t)Σᵢ‖βᵢ‖²_{K_i^lo}` for
`t = (1 + ρ_hi)/2`.

Nothing is assumed.
-/

@[expose] public section

open Real Matrix MeasureTheory ProbabilityTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

/-- The index of the joint coordinates `(γ, β)`. -/
abbrev JIdx (J p q : ℕ) := Fin p ⊕ (Fin J × Fin q)

variable {J p q : ℕ}

/-- The `γ`-part of a joint vector. -/
def gam (z : JIdx J p q → ℝ) : Fin p → ℝ := fun k => z (Sum.inl k)

/-- The `β`-part of a joint vector. -/
def bet (z : JIdx J p q → ℝ) : Fin J → Fin q → ℝ := fun i j => z (Sum.inr (i, j))

/-- `gam` as a linear map. -/
def gamL : (JIdx J p q → ℝ) →ₗ[ℝ] (Fin p → ℝ) where
  toFun := gam
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

/-- `β ↦ βᵢ` as a linear map. -/
def betL (i : Fin J) : (JIdx J p q → ℝ) →ₗ[ℝ] (Fin q → ℝ) where
  toFun z := bet z i
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

theorem convexOn_finset_sum {E : Type*} [AddCommGroup E] [Module ℝ E] {ι : Type*}
    (s : Finset ι) {f : ι → E → ℝ} (h : ∀ i ∈ s, ConvexOn ℝ univ (f i)) :
    ConvexOn ℝ univ fun x => ∑ i ∈ s, f i x := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using convexOn_const (0 : ℝ) convex_univ
  | insert a s ha ih =>
    simp only [Finset.sum_insert ha]
    exact (h a (Finset.mem_insert_self a s)).add
      (ih fun i hi => h i (Finset.mem_insert_of_mem hi))

lemma dotProduct_sum_type (u v : JIdx J p q → ℝ) :
    u ⬝ᵥ v = (u ∘ Sum.inl) ⬝ᵥ (v ∘ Sum.inl) + (u ∘ Sum.inr) ⬝ᵥ (v ∘ Sum.inr) := by
  simp only [dotProduct, Fintype.sum_sum_type, Function.comp]

lemma dotProduct_prod_type (u v : Fin J × Fin q → ℝ) :
    u ⬝ᵥ v = ∑ i, (fun j => u (i, j)) ⬝ᵥ (fun j => v (i, j)) := by
  simp only [dotProduct, Fintype.sum_prod_type]

namespace Model

variable (M : Model J p q)

/-- The off-diagonal block `-Aᵀ` of the joint precision. -/
noncomputable def Q12 : Matrix (Fin p) (Fin J × Fin q) ℝ := fun k ij => -(M.A ij.1 ij.2 k)

/-- The block-diagonal `diag(K_i^lo)` of the joint precision. -/
noncomputable def Q22 (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) :
    Matrix (Fin J × Fin q) (Fin J × Fin q) ℝ :=
  fun ij ij' => if ij.1 = ij'.1 then M.Klo Cmin ij.1 ij.2 ij'.2 else 0

/-- **The joint precision** `Q = [[P₀, -Aᵀ], [-A, diag(K_i^lo)]]`. -/
noncomputable def jointPrec (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) :
    Matrix (JIdx J p q) (JIdx J p q) ℝ :=
  fromBlocks M.P0 M.Q12 M.Q12ᴴ (M.Q22 Cmin)

lemma Q12H_mulVec (x : Fin p → ℝ) (i : Fin J) (j : Fin q) :
    (M.Q12ᴴ *ᵥ x) (i, j) = -(M.A i *ᵥ x) j := by
  simp [mulVec, dotProduct, Q12, conjTranspose_apply, Finset.sum_neg_distrib]

lemma Q22_mulVec (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) (y : Fin J × Fin q → ℝ)
    (i : Fin J) (j : Fin q) :
    (M.Q22 Cmin *ᵥ y) (i, j) = (M.Klo Cmin i *ᵥ fun j' => y (i, j')) j := by
  simp only [mulVec, dotProduct, Fintype.sum_prod_type, Q22]
  rw [Finset.sum_eq_single i (fun i' _ hi' => by simp [Ne.symm hi']) (by simp)]
  simp

lemma dot_Q12H (x : Fin p → ℝ) (y : Fin J × Fin q → ℝ) :
    y ⬝ᵥ (M.Q12ᴴ *ᵥ x) = -∑ i, (M.A i *ᵥ x) ⬝ᵥ fun j => y (i, j) := by
  rw [dotProduct_prod_type, ← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  have e : (fun j => (M.Q12ᴴ *ᵥ x) (i, j)) = -(M.A i *ᵥ x) := by
    funext j
    rw [M.Q12H_mulVec]
    rfl
  rw [e, dotProduct_neg, dotProduct_comm]

lemma dot_Q12 (x : Fin p → ℝ) (y : Fin J × Fin q → ℝ) :
    x ⬝ᵥ (M.Q12 *ᵥ y) = -∑ i, (M.A i *ᵥ x) ⬝ᵥ fun j => y (i, j) := by
  rw [dotProduct_mulVec, ← mulVec_transpose, ← conjTranspose_eq_transpose_of_trivial,
    dotProduct_comm, M.dot_Q12H]

lemma dot_Q22 (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) (y : Fin J × Fin q → ℝ) :
    y ⬝ᵥ (M.Q22 Cmin *ᵥ y)
      = ∑ i, (fun j => y (i, j)) ⬝ᵥ (M.Klo Cmin i *ᵥ fun j => y (i, j)) := by
  rw [dotProduct_prod_type]
  refine Finset.sum_congr rfl fun i _ => ?_
  congr 1
  funext j
  exact M.Q22_mulVec Cmin y i j

/-- **The quadratic form of the joint precision**:
`zᵀQz = ‖γ‖²_{P₀} - 2Σᵢ(Aᵢγ)ᵀβᵢ + Σᵢ‖βᵢ‖²_{K_i^lo}`. -/
theorem quad_jointPrec (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) (z : JIdx J p q → ℝ) :
    z ⬝ᵥ (M.jointPrec Cmin *ᵥ z)
      = gam z ⬝ᵥ (M.P0 *ᵥ gam z) - 2 * ∑ i, (M.A i *ᵥ gam z) ⬝ᵥ bet z i
        + ∑ i, bet z i ⬝ᵥ (M.Klo Cmin i *ᵥ bet z i) := by
  rw [jointPrec, fromBlocks_mulVec, dotProduct_sum_type]
  simp only [Sum.elim_comp_inl, Sum.elim_comp_inr, dotProduct_add]
  have h1 := M.dot_Q12 (z ∘ Sum.inl) (z ∘ Sum.inr)
  have h2 := M.dot_Q12H (z ∘ Sum.inl) (z ∘ Sum.inr)
  have h3 := M.dot_Q22 Cmin (z ∘ Sum.inr)
  rw [h1, h2, h3]
  have hg : z ∘ Sum.inl = gam z := rfl
  have hb : ∀ i, (fun j => (z ∘ Sum.inr) (i, j)) = bet z i := fun _ => rfl
  simp only [hg, hb]
  ring

theorem Q22_conjTranspose {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin) :
    (M.Q22 Cmin)ᴴ = M.Q22 Cmin := by
  ext ⟨i, j⟩ ⟨i', j'⟩
  simp only [conjTranspose_apply, star_trivial, Q22]
  by_cases h : i = i'
  · subst h
    have hs : (M.Klo Cmin i)ᵀ = M.Klo Cmin i := by
      simpa [conjTranspose_eq_transpose_of_trivial] using (M.Klo_posDef hLB i).isHermitian.eq
    simp only [if_true]
    exact congrFun (congrFun hs j) j'
  · simp [h, Ne.symm h]

theorem jointPrec_isHermitian {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin) :
    (M.jointPrec Cmin).IsHermitian := by
  unfold IsHermitian jointPrec
  rw [fromBlocks_conjTranspose, conjTranspose_conjTranspose, M.Q22_conjTranspose hLB,
    M.P0_posSemidef.isHermitian.eq]

/-- `2Σᵢ(Aᵢγ)ᵀβᵢ ≤ t⁻¹ρ_hi‖γ‖²_{P₀} + tΣᵢ‖βᵢ‖²_{K_i^lo}` for `t > 0`. -/
theorem cross_le {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin) {t : ℝ}
    (ht : 0 < t) (x : Fin p → ℝ) (β : Fin J → Fin q → ℝ) :
    2 * ∑ i, (M.A i *ᵥ x) ⬝ᵥ β i
      ≤ t⁻¹ * (M.rhoHi Cmin * (x ⬝ᵥ (M.P0 *ᵥ x))) + t * ∑ i, β i ⬝ᵥ (M.Klo Cmin i *ᵥ β i) := by
  have hm : x ⬝ᵥ (M.Mmat Cmin *ᵥ x)
      = ∑ i, (M.A i *ᵥ x) ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ (M.A i *ᵥ x)) := M.quad_Mmat Cmin x
  have hMle := M.quad_Mmat_le (fun i => (hLB i).1) x
  have h2 : 2 * ∑ i, (M.A i *ᵥ x) ⬝ᵥ β i
      ≤ t⁻¹ * (x ⬝ᵥ (M.Mmat Cmin *ᵥ x)) + t * ∑ i, β i ⬝ᵥ (M.Klo Cmin i *ᵥ β i) := by
    rw [hm, Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_le_sum fun i _ => two_dot_le (M.Klo_posDef hLB i) ht _ _
  have h3 : t⁻¹ * (x ⬝ᵥ (M.Mmat Cmin *ᵥ x)) ≤ t⁻¹ * (M.rhoHi Cmin * (x ⬝ᵥ (M.P0 *ᵥ x))) :=
    mul_le_mul_of_nonneg_left hMle (inv_nonneg.2 ht.le)
  linarith

/-- **Under Condition R the joint precision is positive definite.** -/
theorem jointPrec_posDef (hP0 : M.P0.PosDef) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) (hR : M.ConditionR Cmin) : (M.jointPrec Cmin).PosDef := by
  refine PosDef.of_dotProduct_mulVec_pos (M.jointPrec_isHermitian hLB) fun z hz => ?_
  rw [star_trivial, M.quad_jointPrec]
  have hρ0 : 0 ≤ M.rhoHi Cmin := M.rhoG_nonneg Cmin
  have hR' : M.rhoHi Cmin < 1 := hR
  set t := (1 + M.rhoHi Cmin) / 2 with ht
  have ht0 : 0 < t := by rw [ht]; linarith
  have hc := M.cross_le hLB ht0 (gam z) (bet z)
  have hX0 : 0 ≤ gam z ⬝ᵥ (M.P0 *ᵥ gam z) := by
    simpa using M.P0_posSemidef.dotProduct_mulVec_nonneg (gam z)
  have hY : ∀ i, 0 ≤ bet z i ⬝ᵥ (M.Klo Cmin i *ᵥ bet z i) := fun i => by
    simpa using (M.Klo_posDef hLB i).posSemidef.dotProduct_mulVec_nonneg (bet z i)
  have hY0 := Finset.sum_nonneg fun i (_ : i ∈ Finset.univ) => hY i
  -- `t⁻¹ρ < 1` and `t < 1`
  have hk1 : t⁻¹ * M.rhoHi Cmin < 1 := by
    rw [inv_mul_lt_iff₀ ht0]
    linarith
  have hk2 : t < 1 := by rw [ht]; linarith
  have hlow : (1 - t⁻¹ * M.rhoHi Cmin) * (gam z ⬝ᵥ (M.P0 *ᵥ gam z))
      + (1 - t) * ∑ i, bet z i ⬝ᵥ (M.Klo Cmin i *ᵥ bet z i)
      ≤ gam z ⬝ᵥ (M.P0 *ᵥ gam z) - 2 * ∑ i, (M.A i *ᵥ gam z) ⬝ᵥ bet z i
        + ∑ i, bet z i ⬝ᵥ (M.Klo Cmin i *ᵥ bet z i) := by
    nlinarith [hc]
  refine lt_of_lt_of_le ?_ hlow
  by_cases hg : gam z = 0
  · -- then some `βᵢ ≠ 0`
    have hb : ∃ i, bet z i ≠ 0 := by
      by_contra hcon
      push_neg at hcon
      apply hz
      funext k
      cases k with
      | inl k => exact congrFun hg k
      | inr ij => exact congrFun (hcon ij.1) ij.2
    obtain ⟨i, hi⟩ := hb
    have hpos : 0 < bet z i ⬝ᵥ (M.Klo Cmin i *ᵥ bet z i) := by
      simpa using (M.Klo_posDef hLB i).dotProduct_mulVec_pos hi
    have hsum : bet z i ⬝ᵥ (M.Klo Cmin i *ᵥ bet z i) ≤ ∑ i, bet z i ⬝ᵥ (M.Klo Cmin i *ᵥ bet z i) :=
      Finset.single_le_sum (fun i _ => hY i) (Finset.mem_univ i)
    have : 0 < (1 - t) * ∑ i, bet z i ⬝ᵥ (M.Klo Cmin i *ᵥ bet z i) :=
      mul_pos (by linarith) (lt_of_lt_of_le hpos hsum)
    nlinarith
  · have hpos : 0 < gam z ⬝ᵥ (M.P0 *ᵥ gam z) := by
      simpa using hP0.dotProduct_mulVec_pos hg
    have : 0 < (1 - t⁻¹ * M.rhoHi Cmin) * (gam z ⬝ᵥ (M.P0 *ᵥ gam z)) :=
      mul_pos (by linarith) hpos
    nlinarith

/-- The negative log joint posterior `U(z) = -jointExp(γ, β)`. -/
noncomputable def jointPot (z : JIdx J p q → ℝ) : ℝ := -M.jointExp (gam z) (bet z)

/-- **The joint posterior is `Q`-strongly log-concave** (under LC and LB). -/
theorem strongConvexWith_jointPot (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) (hQ : (M.jointPrec Cmin).PosSemidef) :
    StrongConvexWith (M.jointPrec Cmin) M.jointPot := by
  -- `U - ½zᵀQz` is affine in `γ` plus a sum of convex functions of the `βᵢ`
  have e : ∀ z, M.jointPot z - 1 / 2 * (z ⬝ᵥ (M.jointPrec Cmin *ᵥ z))
      = (1 / 2 * (M.muGamma ⬝ᵥ (M.Lam *ᵥ M.muGamma)) - (M.Lam *ᵥ M.muGamma) ⬝ᵥ gam z)
        + ∑ i, -(M.ell i (bet z i) + 1 / 2 * (bet z i ⬝ᵥ (Cmin i *ᵥ bet z i))) := by
    intro z
    rw [jointPot, M.jointExp_quad, M.quad_jointPrec]
    simp only [dotProduct_add, dotProduct_sum, M.dot_A, Vpot, Klo, add_mulVec, dotProduct_add]
    rw [dotProduct_comm (gam z) (M.Lam *ᵥ M.muGamma)]
    simp only [Finset.sum_neg_distrib, Finset.sum_add_distrib, Finset.sum_sub_distrib,
      ← Finset.mul_sum, ← Finset.sum_mul]
    ring
  have hconv : ConvexOn ℝ univ fun z => M.jointPot z - 1 / 2 * (z ⬝ᵥ (M.jointPrec Cmin *ᵥ z)) := by
    refine (ConvexOn.add ?_ ?_).congr fun z _ => (e z).symm
    · have h := (concaveOn_dotProduct (M.Lam *ᵥ M.muGamma)).comp_linearMap
        (gamL (J := J) (q := q))
      rw [preimage_univ] at h
      replace h := h.neg
      refine (h.add (convexOn_const (1 / 2 * (M.muGamma ⬝ᵥ (M.Lam *ᵥ M.muGamma))) convex_univ)).congr
        fun z _ => ?_
      show -((M.Lam *ᵥ M.muGamma) ⬝ᵥ gam z) + 1 / 2 * (M.muGamma ⬝ᵥ (M.Lam *ᵥ M.muGamma)) = _
      ring
    · refine convexOn_finset_sum Finset.univ fun i _ => ?_
      have h := (hLB i).2.neg.comp_linearMap (betL (p := p) (q := q) i)
      rw [preimage_univ] at h
      exact h.congr fun z _ => rfl
  refine ⟨?_, hconv⟩
  refine (hconv.add ((convexOn_quadForm hQ).smul (by norm_num : (0 : ℝ) ≤ 1 / 2))).congr
    fun z _ => ?_
  simp only [Pi.add_apply, smul_eq_mul]
  ring

end Model

end TwoBlockGibbs.LogConcaveGroups
