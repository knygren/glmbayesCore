module

public import TwoBlockGibbs.LogConcaveGroups.JointSLC

/-!
# Lemma A.7(2): the marginal posterior of `γ` is strongly log-concave

* **Normalizability** (`piGammaU_ne_zero`, `piGammaU_ne_top`): under LC, LB,
  `P₀ ≻ 0` and Condition R, `0 < ∫ margDens < ∞`, since
  `∫ margDens = ∫ e^{-U}` over the joint coordinates and `U` is `Q`-strongly
  convex with `Q ≻ 0`.
* **Lemma A.7(2)** (`lemma_A7_2`): the density of `π_γ` is `e^{-W}` with `W`
  `(P₀ - R_hi)`-strongly convex, `R_hi = M(C_min) = Σᵢ Aᵢᵀ(K_i^lo)⁻¹Aᵢ`, hence
  `(1 - ρ_hi)P₀`-strongly convex. By E1 the marginal of the joint density is
  strongly log-concave with precision `((Q⁻¹)₁₁)⁻¹`, the Schur complement
  `P₀ - Q₁₂Q₂₂⁻¹Q₂₁`; its quadratic form is `zᵀQz` at the minimizing `β`, which
  Cauchy–Schwarz bounds below by `γᵀ(P₀ - R_hi)γ`.

Core 29 proves Lemma A.7 by differentiating under the integral (Tweedie);
here it comes from E1 directly, without derivatives.

Uses E1 (Saumard and Wellner 2014, Theorem 3.8), which is proved
(`Literature.SaumardWellner2014.theorem38`).
-/

@[expose] public section

open Real Matrix MeasureTheory ProbabilityTheory Set StatFoundations
open scoped ENNReal

namespace StatFoundations

variable {ι : Type*} [Fintype ι]

/-- A quadratic form that is nonnegative everywhere is convex (no symmetry is needed). -/
theorem convexOn_quad_of_nonneg {B : Matrix ι ι ℝ} (h : ∀ x, 0 ≤ x ⬝ᵥ (B *ᵥ x)) :
    ConvexOn ℝ univ fun x : ι → ℝ => x ⬝ᵥ (B *ᵥ x) := by
  refine ⟨convex_univ, fun x _ y _ a b ha hb hab => ?_⟩
  have hxy := h (x - y)
  simp only [smul_eq_mul, mulVec_add, mulVec_smul, dotProduct_add, add_dotProduct,
    dotProduct_smul, smul_dotProduct, mulVec_sub, dotProduct_sub, sub_dotProduct] at hxy ⊢
  have hb' : b = 1 - a := by linarith
  subst hb'
  nlinarith [mul_nonneg (mul_nonneg ha hb) hxy]

/-- Strong convexity passes to a smaller quadratic form. -/
theorem StrongConvexWith.mono {K K' : Matrix ι ι ℝ} {U : (ι → ℝ) → ℝ}
    (hU : StrongConvexWith K U) (h : ∀ x, x ⬝ᵥ (K' *ᵥ x) ≤ x ⬝ᵥ (K *ᵥ x)) :
    StrongConvexWith K' U := by
  refine ⟨hU.1, ?_⟩
  have hq := convexOn_quad_of_nonneg (B := K - K') fun x => by
    rw [sub_mulVec, dotProduct_sub]
    linarith [h x]
  refine (hU.2.add (hq.smul (by norm_num : (0 : ℝ) ≤ 1 / 2))).congr fun x _ => ?_
  simp only [Pi.add_apply, smul_eq_mul, sub_mulVec, dotProduct_sub]
  ring

/-- **A positive `SLC K` density is `e^{-W}`** with `W` `K`-strongly convex (`K ⪰ 0`). -/
theorem SLC.exists_potential {K : Matrix ι ι ℝ} (hK : K.PosSemidef) {f : (ι → ℝ) → ℝ≥0∞}
    (h : SLC K f) (h0 : ∀ x, f x ≠ 0) :
    ∃ W : (ι → ℝ) → ℝ, StrongConvexWith K W ∧ ∀ x, f x = ENNReal.ofReal (Real.exp (-W x)) := by
  obtain ⟨g, hg, htop, hf⟩ := h
  have hg0 : ∀ x, g x ≠ 0 := fun x hx => h0 x (by rw [hf x, hx, zero_mul])
  have hpos : ∀ z, 0 < (g z).toReal := fun z => ENNReal.toReal_pos (hg0 z) (htop z)
  have hφ := hg.convexOn_neg_log hg0 htop
  refine ⟨fun x => -Real.log (g x).toReal + 1 / 2 * (x ⬝ᵥ (K *ᵥ x)), ⟨?_, ?_⟩, fun x => ?_⟩
  · refine (hφ.add ((convexOn_quadForm hK).smul (by norm_num : (0 : ℝ) ≤ 1 / 2))).congr
      fun x _ => ?_
    simp only [Pi.add_apply, smul_eq_mul]
  · refine hφ.congr fun x _ => ?_
    simp only
    ring
  · show f x = ENNReal.ofReal (Real.exp (-(-Real.log (g x).toReal + 1 / 2 * (x ⬝ᵥ (K *ᵥ x)))))
    rw [hf x, gaussKer, show -(-Real.log (g x).toReal + 1 / 2 * (x ⬝ᵥ (K *ᵥ x)))
        = Real.log (g x).toReal + -(1 / 2) * (x ⬝ᵥ (K *ᵥ x)) by ring,
      Real.exp_add, Real.exp_log (hpos x), ENNReal.ofReal_mul (hpos x).le,
      ENNReal.ofReal_toReal (htop x)]

end StatFoundations

namespace TwoBlockGibbs.LogConcaveGroups

variable {J p q : ℕ}

/-- Flatten `β` to a function on `Fin J × Fin q`. -/
def flat (β : Fin J → Fin q → ℝ) : Fin J × Fin q → ℝ := fun ij => β ij.1 ij.2

theorem measurable_flat : Measurable (flat (J := J) (q := q)) :=
  measurable_pi_iff.2 fun ij => (measurable_pi_apply ij.2).comp (measurable_pi_apply ij.1)

/-- Flattening preserves Lebesgue measure. -/
theorem map_flat_volume : (volume : Measure (Fin J → Fin q → ℝ)).map flat = volume := by
  symm
  show Measure.pi (fun _ : Fin J × Fin q => (volume : Measure ℝ)) = _
  refine Measure.pi_eq fun s hs => ?_
  rw [Measure.map_apply measurable_flat (MeasurableSet.univ_pi hs)]
  have e : flat ⁻¹' univ.pi s = univ.pi fun i => univ.pi fun j => s (i, j) := by
    ext β
    simp [flat, Set.mem_pi, Prod.forall]
  rw [e, volume_pi, Measure.pi_pi]
  simp_rw [volume_pi, Measure.pi_pi]
  rw [Fintype.prod_prod_type]

theorem lintegral_flat {F : (Fin J × Fin q → ℝ) → ℝ≥0∞} (hF : Measurable F) :
    ∫⁻ y, F y = ∫⁻ β, F (flat β) := by
  rw [← map_flat_volume, lintegral_map hF measurable_flat]

/-- Integrating over the joint coordinates: `∫ F(z) dz = ∫∫ F(γ, β) dβ dγ`. -/
theorem lintegral_joint {F : (JIdx J p q → ℝ) → ℝ≥0∞} (hF : Measurable F) :
    ∫⁻ z, F z = ∫⁻ γ, ∫⁻ β, F (Sum.elim γ (flat β)) := by
  have hmp := volume_measurePreserving_sumPiEquivProdPi_symm (fun _ : JIdx J p q => ℝ)
  have he : ∀ w : (Fin p → ℝ) × (Fin J × Fin q → ℝ),
      (MeasurableEquiv.sumPiEquivProdPi fun _ : JIdx J p q => ℝ).symm w = Sum.elim w.1 w.2 := by
    intro w
    funext k
    cases k <;> rfl
  have hFe : Measurable fun w : (Fin p → ℝ) × (Fin J × Fin q → ℝ) => F (Sum.elim w.1 w.2) := by
    have h := hF.comp (MeasurableEquiv.sumPiEquivProdPi fun _ : JIdx J p q => ℝ).symm.measurable
    simpa only [Function.comp_def, he] using h
  rw [← hmp.lintegral_comp hF]
  simp only [he]
  rw [Measure.volume_eq_prod, lintegral_prod _ hFe.aemeasurable]
  refine lintegral_congr fun γ => ?_
  exact lintegral_flat (hFe.comp (measurable_const.prodMk measurable_id))

namespace Model

variable (M : Model J p q) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}

theorem measurable_gam_bet :
    Measurable fun z : JIdx J p q → ℝ => (gam z, bet z) :=
  (measurable_pi_iff.2 fun _ => measurable_pi_apply _).prodMk
    (measurable_pi_iff.2 fun _ => measurable_pi_iff.2 fun _ => measurable_pi_apply _)

theorem jointDens_gam_bet (z : JIdx J p q → ℝ) :
    M.jointDens (gam z) (bet z) = ENNReal.ofReal (Real.exp (-M.jointPot z)) := by
  rw [M.jointDens_eq_exp, jointPot, neg_neg]

theorem lintegral_jointDens (hLC : M.LC) (hLB : M.LB Cmin) :
    ∫⁻ z, M.jointDens (gam z) (bet z) = M.piGammaU univ := by
  have hm : Measurable fun z : JIdx J p q → ℝ => M.jointDens (gam z) (bet z) := by
    have h := (M.measurable_jointDens hLC).comp measurable_gam_bet
    exact h
  rw [lintegral_joint hm, piGammaU, withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]
  exact lintegral_congr fun γ => M.lintegral_jointDens_beta hLC hLB γ

theorem piGammaU_ne_zero (hLC : M.LC) : M.piGammaU univ ≠ 0 := by
  rw [piGammaU, withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]
  refine (lintegral_pos_of_ne_zero (M.measurable_margDens hLC) fun γ => ?_).ne'
  exact mul_ne_zero (ENNReal.ofReal_pos.2 (Real.exp_pos _)).ne'
    (Finset.prod_ne_zero_iff.2 fun i _ => M.condNorm_ne_zero hLC i γ)

/-- **`π_γ` is normalizable** under LC, LB, `P₀ ≻ 0` and Condition R. -/
theorem piGammaU_ne_top (hLC : M.LC) (hLB : M.LB Cmin) (hP0 : M.P0.PosDef)
    (hR : M.ConditionR Cmin) : M.piGammaU univ ≠ ⊤ := by
  have hQ := M.jointPrec_posDef hP0 hLB hR
  have hU := M.strongConvexWith_jointPot hLC hLB hQ.posSemidef
  rw [← M.lintegral_jointDens hLC hLB]
  simp_rw [M.jointDens_gam_bet]
  exact (hU.lintegral_exp_neg_lt_top hQ).ne

/-- The Schur complement `P₀ - Q₁₂Q₂₂⁻¹Q₂₁` of the joint precision. -/
noncomputable def schurQ (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) : Matrix (Fin p) (Fin p) ℝ :=
  M.P0 - M.Q12 * (M.Q22 Cmin)⁻¹ * M.Q12ᴴ

/-- `γᵀ(P₀ - Q₁₂Q₂₂⁻¹Q₂₁)γ = zᵀQz` at `β = -Q₂₂⁻¹Q₂₁γ`, hence `≥ γᵀ(P₀ - R_hi)γ`. -/
theorem quad_schurQ_ge (hLB : M.LB Cmin) (hdet : IsUnit (M.Q22 Cmin).det) (x : Fin p → ℝ) :
    x ⬝ᵥ ((M.P0 - M.Mmat Cmin) *ᵥ x) ≤ x ⬝ᵥ (M.schurQ Cmin *ᵥ x) := by
  set y : Fin J × Fin q → ℝ := -((M.Q22 Cmin)⁻¹ *ᵥ (M.Q12ᴴ *ᵥ x)) with hy
  set z : JIdx J p q → ℝ := Sum.elim x y with hz
  have hQ22y : M.Q22 Cmin *ᵥ y = -(M.Q12ᴴ *ᵥ x) := by
    rw [hy, mulVec_neg, mulVec_mulVec, mul_nonsing_inv _ hdet, one_mulVec]
  have hzQ : z ⬝ᵥ (M.jointPrec Cmin *ᵥ z) = x ⬝ᵥ (M.schurQ Cmin *ᵥ x) := by
    rw [jointPrec, fromBlocks_mulVec, dotProduct_sum_type]
    simp only [hz, Sum.elim_comp_inl, Sum.elim_comp_inr]
    rw [hQ22y, add_neg_cancel, dotProduct_zero, add_zero, schurQ, sub_mulVec, dotProduct_add,
      dotProduct_sub, hy, mulVec_neg, dotProduct_neg, ← mulVec_mulVec, ← mulVec_mulVec]
    ring
  rw [← hzQ, M.quad_jointPrec]
  have hg : gam z = x := rfl
  rw [hg]
  have hm : x ⬝ᵥ (M.Mmat Cmin *ᵥ x)
      = ∑ i, (M.A i *ᵥ x) ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ (M.A i *ᵥ x)) := M.quad_Mmat Cmin x
  have h2 : 2 * ∑ i, (M.A i *ᵥ x) ⬝ᵥ bet z i
      ≤ x ⬝ᵥ (M.Mmat Cmin *ᵥ x) + ∑ i, bet z i ⬝ᵥ (M.Klo Cmin i *ᵥ bet z i) := by
    have h := fun i => two_dot_le (M.Klo_posDef hLB i) one_pos (M.A i *ᵥ x) (bet z i)
    simp only [inv_one, one_mul] at h
    rw [hm, Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_le_sum fun i _ => h i
  rw [sub_mulVec, dotProduct_sub]
  linarith

/-- **Core 29, Lemma A.7(2).** Under LC, LB, `P₀ ≻ 0` and Condition R,
the density of `π_γ` is `e^{-W}` with `W` `(P₀ - R_hi)`-strongly convex,
`R_hi = M(C_min)`, and also `(1 - ρ_hi)P₀`-strongly convex. -/
theorem lemma_A7_2 (hLC : M.LC)
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) :
    ∃ W : (Fin p → ℝ) → ℝ, StrongConvexWith (M.P0 - M.Mmat Cmin) W ∧
      StrongConvexWith ((1 - M.rhoHi Cmin) • M.P0) W ∧
      ∀ γ, M.margDens γ * (M.piGammaU univ)⁻¹ = ENNReal.ofReal (Real.exp (-W γ)) := by
  have hQ := M.jointPrec_posDef hP0 hLB hR
  have hU := M.strongConvexWith_jointPot hLC hLB hQ.posSemidef
  have hZ : gibbsNorm M.jointPot = M.piGammaU univ := by
    rw [← M.lintegral_jointDens hLC hLB, gibbsNorm]
    simp_rw [M.jointDens_gam_bet]
  have h38 := Literature.SaumardWellner2014.theorem38 (Fin p) (Fin J × Fin q) (M.jointPrec Cmin) (gibbsDens M.jointPot) hQ
    (measurable_gibbsDens hU.continuous.measurable) (lintegral_gibbsDens hQ hU) (slc_gibbsDens hU)
  -- the marginal of the joint density is `margDens / Z`
  have hmarg : (fun x : Fin p → ℝ => ∫⁻ y : Fin J × Fin q → ℝ, gibbsDens M.jointPot (Sum.elim x y))
      = fun x => M.margDens x * (M.piGammaU univ)⁻¹ := by
    funext x
    have hEm : Measurable fun y : Fin J × Fin q → ℝ =>
        ENNReal.ofReal (Real.exp (-M.jointPot (Sum.elim x y))) :=
      (measurable_exp_neg hU.continuous.measurable).comp
        (measurable_pi_iff.2 fun k => by
          cases k with
          | inl k => exact measurable_const
          | inr k => exact measurable_pi_apply k)
    simp only [gibbsDens_eq]
    rw [lintegral_mul_const _ hEm, hZ]
    congr 1
    rw [lintegral_flat hEm]
    refine (lintegral_congr fun β => ?_).trans (M.lintegral_jointDens_beta hLC hLB x)
    rw [← M.jointDens_gam_bet]
    rfl
  rw [hmarg] at h38
  -- the precision of the marginal is the Schur complement
  obtain ⟨hQ22, hSchur⟩ := schur_posDef (show (fromBlocks M.P0 M.Q12 M.Q12ᴴ (M.Q22 Cmin)).PosDef
    from hQ)
  have hdet22 : IsUnit (M.Q22 Cmin).det := (Matrix.isUnit_iff_isUnit_det _).1 hQ22.isUnit
  have hQdet : IsUnit (M.jointPrec Cmin).det := (Matrix.isUnit_iff_isUnit_det _).1 hQ.isUnit
  set S := (M.jointPrec Cmin)⁻¹ with hSdef
  have hmul : fromBlocks M.P0 M.Q12 M.Q12ᴴ (M.Q22 Cmin)
      * fromBlocks S.toBlocks₁₁ S.toBlocks₁₂ S.toBlocks₂₁ S.toBlocks₂₂ = 1 := by
    rw [fromBlocks_toBlocks]
    exact mul_nonsing_inv (M.jointPrec Cmin) hQdet
  obtain ⟨-, hS⟩ := blockInv_schur hmul hdet22
  have hK : S.toBlocks₁₁⁻¹ = M.schurQ Cmin := Matrix.inv_eq_left_inv hS
  rw [hK] at h38
  have hpos : ∀ x, M.margDens x * (M.piGammaU univ)⁻¹ ≠ 0 := fun x =>
    mul_ne_zero (mul_ne_zero (ENNReal.ofReal_pos.2 (Real.exp_pos _)).ne'
      (Finset.prod_ne_zero_iff.2 fun i _ => M.condNorm_ne_zero hLC i x))
      (ENNReal.inv_ne_zero.2 (M.piGammaU_ne_top hLC hLB hP0 hR))
  obtain ⟨W, hW, hWf⟩ := h38.exists_potential hSchur.posSemidef hpos
  have h1 := hW.mono (M.quad_schurQ_ge hLB hdet22)
  refine ⟨W, h1, h1.mono fun x => ?_, fun γ => hWf γ⟩
  have hMle := M.quad_Mmat_le (fun i => (hLB i).1) x
  rw [smul_mulVec, dotProduct_smul, smul_eq_mul, sub_mulVec, dotProduct_sub]
  have : M.rhoHi Cmin = M.rhoG Cmin := rfl
  rw [this]
  linarith

end Model

end TwoBlockGibbs.LogConcaveGroups
