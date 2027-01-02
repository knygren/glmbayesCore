module

public import TwoBlockGibbs.LogConcaveGroups.Corollary48
public import TwoBlockGibbs.LogConcaveGroups.PropositionF3b

/-!
# Core 29, Corollaries 4.7 and 4.8 with the third-derivative offsets

**Assumption TD, as used here.** For group `i`, `ℓᵢ` is twice differentiable
with gradient `gᵢ` and symmetric, continuous Hessian `Hᵢ`, and, with
`Aᵢ = -Hᵢ(β̂ᵢ) + Ψᵢ⁻¹` (the Hessian of the conditional potential at its mode),

* `|hᵀ(Hᵢ(y + h) - Hᵢ(y))v| ≤ Lᵢ ‖h‖²_{K_i^lo} ‖v‖_{Aᵢ}` (the constant `Lᵢ` of
  "Use at the ICM point", Appendix F.3), and
* `|uᵀ(Hᵢ(y) - Hᵢ(y'))v| ≤ L_{H,i} ‖y - y'‖ ‖u‖ ‖v‖` in the `K_i^lo`-norm, for
  some `L_{H,i}` (regularity only; it does not enter the bounds).

Both follow from the paper's TD (`ℓᵢ ∈ C³` with a bounded third derivative);
see `propositionF3b`.

* `offset_F3b`: `‖δᵢ‖_{K_i^lo} ≤ Lᵢq/2` (Proposition F.3(b) and `K_i^lo ⪯ Aᵢ`).
* `corollary4_7_TD`: Corollary 4.7 with `bᵢ = min(√q, Lᵢq/2)`; no UB.
* `corollary4_8_full`: Corollary 4.8 with
  `bᵢ = min(√q, ϑᵢ√(cᵢq/c̲ᵢ), Lᵢq/2)`, the offsets computed by the GLMM
  sampler (`.rGLMM_icm_offsets`), with both branches of `ḡ`.
-/

@[expose] public section

open Matrix MeasureTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

namespace Model

variable {J p q : ℕ} (M : Model J p q) {Cmin Cmax : Fin J → Matrix (Fin q) (Fin q) ℝ}

/-- The derivatives of the conditional potential `Uᵢ(b) = -ℓᵢ(b) + ½bᵀΨᵢ⁻¹b - θᵀb`. -/
theorem tilt_derivs (i : Fin J) (θ : Fin q → ℝ) {gℓ : (Fin q → ℝ) → Fin q → ℝ}
    {Hℓ : (Fin q → ℝ) → Matrix (Fin q) (Fin q) ℝ}
    (hgℓ : ∀ b, HasFDerivAt (M.ell i) (dotL (gℓ b)) b)
    (hHℓ : ∀ b, HasFDerivAt gℓ (mulVecL (Hℓ b)) b) :
    (∀ b, HasFDerivAt (tiltPot (M.Vpot i) θ) (dotL (-gℓ b + (M.Psi i)⁻¹ *ᵥ b - θ)) b) ∧
    (∀ b, HasFDerivAt (fun b => -gℓ b + (M.Psi i)⁻¹ *ᵥ b - θ)
      (mulVecL (-Hℓ b + (M.Psi i)⁻¹)) b) := by
  have hPs := M.Psi_inv_transpose i
  constructor
  · intro b
    have e : tiltPot (M.Vpot i) θ
        = fun x => -M.ell i x + 1 / 2 * (x ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ x)) - dotL θ x :=
      funext fun x => by simp only [tiltPot, Vpot, dotL_apply]
    rw [e]
    refine (((hgℓ b).neg.add ((hasFDerivAt_quad (M.Psi i)⁻¹ b).const_mul (1 / 2 : ℝ))).sub
      (dotL θ).hasFDerivAt).congr_fderiv (ContinuousLinearMap.ext fun w => ?_)
    simp only [FunLike.coe_sub, FunLike.coe_add, FunLike.coe_neg, FunLike.coe_smul, Pi.sub_apply,
      Pi.add_apply, Pi.neg_apply, Pi.smul_apply, dotL_apply, smul_eq_mul, add_dotProduct,
      sub_dotProduct, neg_dotProduct, hPs]
    ring
  · intro b
    have e : (fun b => -gℓ b + (M.Psi i)⁻¹ *ᵥ b - θ)
        = fun b => -gℓ b + mulVecL (M.Psi i)⁻¹ b - θ :=
      funext fun x => by rw [mulVecL_apply]
    rw [e]
    refine (((hHℓ b).neg.add (mulVecL (M.Psi i)⁻¹).hasFDerivAt).sub_const θ).congr_fderiv
      (ContinuousLinearMap.ext fun w => ?_)
    simp only [FunLike.coe_add, FunLike.coe_neg, Pi.add_apply, Pi.neg_apply, mulVecL_apply,
      add_mulVec, neg_mulVec]

/-- **Proposition F.3(b) for group `i`**, in the `K_i^lo`-norm. -/
theorem offset_F3b (hLC : M.LC) (hLB : M.LB Cmin) (i : Fin J) (γ : Fin p → ℝ)
    {bh : Fin q → ℝ}
    (hmode : ∀ b, tiltPot (M.Vpot i) (M.A i *ᵥ γ) bh ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γ) b)
    {gℓ : (Fin q → ℝ) → Fin q → ℝ} {Hℓ : (Fin q → ℝ) → Matrix (Fin q) (Fin q) ℝ}
    (hgℓ : ∀ b, HasFDerivAt (M.ell i) (dotL (gℓ b)) b)
    (hHℓ : ∀ b, HasFDerivAt gℓ (mulVecL (Hℓ b)) b) (hHℓs : ∀ b, (Hℓ b)ᵀ = Hℓ b)
    (hHℓc : Continuous Hℓ) {L LH : ℝ} (hL0 : 0 ≤ L) (hLH0 : 0 ≤ LH)
    (hTD : ∀ y h v, |h ⬝ᵥ ((Hℓ (y + h) - Hℓ y) *ᵥ v)|
      ≤ L * (h ⬝ᵥ (M.Klo Cmin i *ᵥ h)) * √(v ⬝ᵥ ((-Hℓ bh + (M.Psi i)⁻¹) *ᵥ v)))
    (hLH : ∀ y y' u v, |u ⬝ᵥ ((Hℓ y - Hℓ y') *ᵥ v)|
      ≤ LH * √((y - y') ⬝ᵥ (M.Klo Cmin i *ᵥ (y - y'))) * √(u ⬝ᵥ (M.Klo Cmin i *ᵥ u))
        * √(v ⬝ᵥ (M.Klo Cmin i *ᵥ v))) :
    (M.condMean i γ - bh) ⬝ᵥ (M.Klo Cmin i *ᵥ (M.condMean i γ - bh)) ≤ (L * q / 2) ^ 2 := by
  obtain ⟨hG, hH⟩ := M.tilt_derivs i (M.A i *ᵥ γ) hgℓ hHℓ
  have hPs := M.Psi_inv_transpose i
  have hd : ∀ y y', (-Hℓ y + (M.Psi i)⁻¹) - (-Hℓ y' + (M.Psi i)⁻¹) = -(Hℓ y - Hℓ y') :=
    fun y y' => by abel
  have h := propositionF3b (M.Klo_posDef hLB i) (M.Vpot_strongConvex hLC hLB i) (M.A i *ᵥ γ)
    hG hH (fun y => by rw [transpose_add, transpose_neg, hHℓs, hPs])
    (hHℓc.neg.add continuous_const) hmode hL0 hLH0
    (fun y h v => by rw [hd, neg_mulVec, dotProduct_neg, abs_neg]; exact hTD y h v)
    (fun y y' u v => by rw [hd, neg_mulVec, dotProduct_neg, abs_neg]; exact hLH y y' u v)
  rw [← M.condMean_eq_integral hLC i γ, Fintype.card_fin] at h
  exact (quad_le_hess (M.Klo_posDef hLB i)
    (strongConvexWith_tiltPot (M.Vpot_strongConvex hLC hLB i) (M.A i *ᵥ γ)) hG hH bh _).trans h

/-- **Core 29, Corollary 4.7, with the third-derivative offsets** (no UB):
`bᵢ = min(√q, Lᵢq/2)` and both branches of `ḡ`. -/
theorem corollary4_7_TD (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) {γh : Fin p → ℝ} {βh : Fin J → Fin q → ℝ}
    (hmode : ∀ i b, tiltPot (M.Vpot i) (M.A i *ᵥ γh) (βh i) ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γh) b)
    {gℓ : Fin J → (Fin q → ℝ) → Fin q → ℝ} {Hℓ : Fin J → (Fin q → ℝ) → Matrix (Fin q) (Fin q) ℝ}
    (hgℓ : ∀ i b, HasFDerivAt (M.ell i) (dotL (gℓ i b)) b)
    (hHℓ : ∀ i b, HasFDerivAt (gℓ i) (mulVecL (Hℓ i b)) b)
    (hHℓs : ∀ i b, (Hℓ i b)ᵀ = Hℓ i b) (hHℓc : ∀ i, Continuous (Hℓ i))
    {L LH n : Fin J → ℝ} (hL0 : ∀ i, 0 ≤ L i) (hLH0 : ∀ i, 0 ≤ LH i)
    (hTD : ∀ i y h v, |h ⬝ᵥ ((Hℓ i (y + h) - Hℓ i y) *ᵥ v)|
      ≤ L i * (h ⬝ᵥ (M.Klo Cmin i *ᵥ h)) * √(v ⬝ᵥ ((-Hℓ i (βh i) + (M.Psi i)⁻¹) *ᵥ v)))
    (hLH : ∀ i y y' u v, |u ⬝ᵥ ((Hℓ i y - Hℓ i y') *ᵥ v)|
      ≤ LH i * √((y - y') ⬝ᵥ (M.Klo Cmin i *ᵥ (y - y'))) * √(u ⬝ᵥ (M.Klo Cmin i *ᵥ u))
        * √(v ⬝ᵥ (M.Klo Cmin i *ᵥ v)))
    (hn0 : ∀ i, 0 ≤ n i)
    (hn : ∀ i (v : Fin q → ℝ), ((M.A i)ᵀ *ᵥ v) ⬝ᵥ (M.P0⁻¹ *ᵥ ((M.A i)ᵀ *ᵥ v))
      ≤ n i ^ 2 * (v ⬝ᵥ (M.Klo Cmin i *ᵥ v)))
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γh) k) M.piGamma
      ≤ tvShape (M.rhoHi Cmin ^ k * (tfun p (M.GbarMin Cmin γh βh
          (fun i => min (√(q : ℝ)) (L i * q / 2)) n) / √(1 - M.rhoHi Cmin))) := by
  refine M.corollary4_7_min hE1 hE2 hE3 hE4 hLC hLB hP0 hR
    (fun i => le_min (Real.sqrt_nonneg _)
      (div_nonneg (mul_nonneg (hL0 i) (Nat.cast_nonneg q)) (by norm_num)))
    (fun i => ?_) hn0 hn hk
  refine offset_min ?_ (M.offset_F3b hLC hLB i γh (hmode i) (hgℓ i) (hHℓ i) (hHℓs i) (hHℓc i)
    (hL0 i) (hLH0 i) (hTD i) (hLH i))
  rw [Real.sq_sqrt (Nat.cast_nonneg q)]
  exact M.offset_le hLC hLB i γh (hmode i)

/-- **Core 29, Corollary 4.8, as computed by the GLMM sampler**:
`bᵢ = min(√q, ϑᵢ√(cᵢq/c̲ᵢ), Lᵢq/2)` and `ḡ = min((ρ_hi Σᵢ bᵢ²)^{1/2}, Σᵢ nᵢbᵢ)`. -/
theorem corollary4_8_full (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) {γh : Fin p → ℝ} {βh : Fin J → Fin q → ℝ}
    (hmode : ∀ i b, tiltPot (M.Vpot i) (M.A i *ᵥ γh) (βh i) ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γh) b)
    (hUB : M.UB Cmin Cmax) {ϑ c cmin : Fin J → ℝ} (hϑ0 : ∀ i, 0 ≤ ϑ i) (hc0 : ∀ i, 0 ≤ c i)
    (hcmin0 : ∀ i, 0 < cmin i)
    (hϑ : ∀ i d, d ⬝ᵥ ((M.Khi Cmax i - M.Klo Cmin i) *ᵥ d)
      ≤ ϑ i * (d ⬝ᵥ ((M.Klo Cmin i + M.Khi Cmax i) *ᵥ d)))
    (hc : ∀ i d, d ⬝ᵥ ((M.Klo Cmin i + M.Khi Cmax i) *ᵥ d)
      ≤ 2 * c i * (d ⬝ᵥ (M.Klo Cmin i *ᵥ d)))
    (hcmin : ∀ i d, 2 * cmin i * (d ⬝ᵥ (M.Klo Cmin i *ᵥ d))
      ≤ d ⬝ᵥ ((M.Klo Cmin i + M.Khi Cmax i) *ᵥ d))
    {gℓ : Fin J → (Fin q → ℝ) → Fin q → ℝ} {Hℓ : Fin J → (Fin q → ℝ) → Matrix (Fin q) (Fin q) ℝ}
    (hgℓ : ∀ i b, HasFDerivAt (M.ell i) (dotL (gℓ i b)) b)
    (hHℓ : ∀ i b, HasFDerivAt (gℓ i) (mulVecL (Hℓ i b)) b)
    (hHℓs : ∀ i b, (Hℓ i b)ᵀ = Hℓ i b) (hHℓc : ∀ i, Continuous (Hℓ i))
    {L LH n : Fin J → ℝ} (hL0 : ∀ i, 0 ≤ L i) (hLH0 : ∀ i, 0 ≤ LH i)
    (hTD : ∀ i y h v, |h ⬝ᵥ ((Hℓ i (y + h) - Hℓ i y) *ᵥ v)|
      ≤ L i * (h ⬝ᵥ (M.Klo Cmin i *ᵥ h)) * √(v ⬝ᵥ ((-Hℓ i (βh i) + (M.Psi i)⁻¹) *ᵥ v)))
    (hLH : ∀ i y y' u v, |u ⬝ᵥ ((Hℓ i y - Hℓ i y') *ᵥ v)|
      ≤ LH i * √((y - y') ⬝ᵥ (M.Klo Cmin i *ᵥ (y - y'))) * √(u ⬝ᵥ (M.Klo Cmin i *ᵥ u))
        * √(v ⬝ᵥ (M.Klo Cmin i *ᵥ v)))
    (hn0 : ∀ i, 0 ≤ n i)
    (hn : ∀ i (v : Fin q → ℝ), ((M.A i)ᵀ *ᵥ v) ⬝ᵥ (M.P0⁻¹ *ᵥ ((M.A i)ᵀ *ᵥ v))
      ≤ n i ^ 2 * (v ⬝ᵥ (M.Klo Cmin i *ᵥ v)))
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γh) k) M.piGamma
      ≤ tvShape (M.rhoHi Cmin ^ k * (tfun p (M.GbarMin Cmin γh βh
          (fun i => min (√(q : ℝ)) (min (ϑ i * √(c i * q / cmin i)) (L i * q / 2))) n)
          / √(1 - M.rhoHi Cmin))) := by
  refine M.corollary4_7_min hE1 hE2 hE3 hE4 hLC hLB hP0 hR
    (fun i => le_min (Real.sqrt_nonneg _) (le_min (mul_nonneg (hϑ0 i) (Real.sqrt_nonneg _))
      (div_nonneg (mul_nonneg (hL0 i) (Nat.cast_nonneg q)) (by norm_num))))
    (fun i => ?_) hn0 hn hk
  refine offset_min ?_ (offset_min
    (M.offset_F3a_sharp hLC hLB hUB i γh (hmode i) (hϑ0 i) (hc0 i) (hcmin0 i) (hϑ i) (hc i)
      (hcmin i))
    (M.offset_F3b hLC hLB i γh (hmode i) (hgℓ i) (hHℓ i) (hHℓs i) (hHℓc i) (hL0 i) (hLH0 i)
      (hTD i) (hLH i)))
  rw [Real.sq_sqrt (Nat.cast_nonneg q)]
  exact M.offset_le hLC hLB i γh (hmode i)

end Model

end TwoBlockGibbs.LogConcaveGroups
