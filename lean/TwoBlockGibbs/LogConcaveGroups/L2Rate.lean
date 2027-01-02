module

public import TwoBlockGibbs.LogConcaveGroups.Corollary41
public import Literature.Ollivier2009

/-!
# Theorem 3.1(3): the `L²` rate (Core 29, Lemma A.10)

* `gammaKernel_reversible`: the γ-chain is reversible with respect to `π_γ`,
  `(π_γ ⊗ K) ∘ swap = π_γ ⊗ K`. On rectangles,
  `(π_γ ⊗ K)(A × B) ∝ ∫ c(β) K₂(β)(A) K₂(β)(B) dβ` with `K₂ = block2`
  (`compProd_rect`), which is symmetric in `A` and `B`; this is `K = TT*`.
* `W1_contraction`: `W_{1,P₀}(K(x), K(y)) ≤ ρ_hi ‖x - y‖_{P₀}`, from the
  mean-square coupling of Theorem 3.1(1) and Jensen.
* `lintegral_dist_lt_top` (finite first moments) and `spread_lt_top` (finite
  average spread), from invariance and the second moments of `π_γ`.
* **Theorem 3.1(3)** (`theorem3_1_3`, `theorem3_1_3_rate`): for mean-zero
  `f ∈ L²(π_γ)`, `‖Kf‖ ≤ ρ_hi ‖f‖`, so `ρ⋆ ≤ ρ_hi` (Definition 2.5). By
  Ollivier's Proposition 29 (E5) with `d = ‖·‖_{P₀}` and `κ = 1 - ρ_hi`.

Uses E1–E5 as hypotheses.
-/

@[expose] public section

open Real Matrix MeasureTheory ProbabilityTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

namespace Model

variable {J p q : ℕ} (M : Model J p q) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}

instance sFinite_piGammaU : SFinite M.piGammaU := by
  unfold piGammaU
  infer_instance

theorem isMarkovKernel_gammaKernel (hLC : M.LC) (hLB : M.LB Cmin) :
    IsMarkovKernel M.gammaKernel := by
  unfold gammaKernel
  have := M.isMarkovKernel_block2
  have := M.isMarkovKernel_block1 hLC hLB
  infer_instance

/-! ### Reversibility -/

theorem gammaKernel_apply_set (hLC : M.LC) (γ : Fin p → ℝ) {T : Set (Fin p → ℝ)}
    (hT : MeasurableSet T) :
    M.gammaKernel γ T = ∫⁻ β, M.block1Dens γ β * M.block2 β T := by
  have hb : Measurable fun β => M.block1Dens γ β :=
    (M.measurable_block1Dens hLC).comp (measurable_const.prodMk measurable_id)
  have hbT : Measurable fun β => M.block2 β T := M.block2.measurable_coe hT
  have h1 : M.block1 γ = volume.withDensity fun β => M.block1Dens γ β := by
    rw [block1, Kernel.withDensity_apply _ (M.measurable_block1Dens hLC), Kernel.const_apply]
  rw [gammaKernel, Kernel.comp_apply' _ _ _ hT, h1, lintegral_withDensity_eq_lintegral_mul _ hb hbT]
  rfl

theorem margDens_mul_gammaKernel (hLC : M.LC) (hLB : M.LB Cmin) (γ : Fin p → ℝ)
    {T : Set (Fin p → ℝ)} (hT : MeasurableSet T) :
    M.margDens γ * M.gammaKernel γ T = ∫⁻ β, M.jointDens γ β * M.block2 β T := by
  have hb : Measurable fun β => M.block1Dens γ β :=
    (M.measurable_block1Dens hLC).comp (measurable_const.prodMk measurable_id)
  have hbT : Measurable fun β => M.block2 β T := M.block2.measurable_coe hT
  rw [M.gammaKernel_apply_set hLC γ hT, ← lintegral_const_mul _
    (show Measurable fun β => M.block1Dens γ β * M.block2 β T from hb.mul hbT)]
  refine lintegral_congr fun β => ?_
  rw [← mul_assoc, ← M.jointDens_eq_block1 hLC hLB]

theorem compProd_apply_rect₁ (hLC : M.LC) (hLB : M.LB Cmin) {S T : Set (Fin p → ℝ)}
    (hS : MeasurableSet S) (hT : MeasurableSet T) :
    (M.piGammaU ⊗ₘ M.gammaKernel) (S ×ˢ T) = ∫⁻ a in S, M.gammaKernel a T ∂M.piGammaU := by
  have hK := M.isMarkovKernel_gammaKernel hLC hLB
  exact Measure.compProd_apply_prod hS hT

theorem setLIntegral_piGammaU (hLC : M.LC) {S : Set (Fin p → ℝ)} (hS : MeasurableSet S)
    {g : (Fin p → ℝ) → ℝ≥0∞} (hg : Measurable g) :
    ∫⁻ a in S, g a ∂M.piGammaU = ∫⁻ a in S, M.margDens a * g a := by
  show ∫⁻ a in S, g a ∂(volume.withDensity M.margDens) = _
  rw [restrict_withDensity hS, lintegral_withDensity_eq_lintegral_mul _ (M.measurable_margDens hLC) hg]
  rfl

theorem compProd_apply_rect (hLC : M.LC) (hLB : M.LB Cmin) {S T : Set (Fin p → ℝ)}
    (hS : MeasurableSet S) (hT : MeasurableSet T) :
    (M.piGammaU ⊗ₘ M.gammaKernel) (S ×ˢ T)
      = ∫⁻ γ in S, ∫⁻ β, M.jointDens γ β * M.block2 β T := by
  rw [M.compProd_apply_rect₁ hLC hLB hS hT,
    M.setLIntegral_piGammaU hLC hS (M.gammaKernel.measurable_coe hT)]
  exact lintegral_congr fun γ => M.margDens_mul_gammaKernel hLC hLB γ hT

theorem setLIntegral_jointDens (hP0 : M.P0.PosDef) :
    ∃ c : ℝ≥0∞, ∀ (β : Fin J → Fin q → ℝ) {S : Set (Fin p → ℝ)}, MeasurableSet S →
      ∫⁻ γ in S, M.jointDens γ β = M.jointDens (M.mean2 β) β * c * M.block2 β S := by
  obtain ⟨c, -, hc⟩ := M.withDensity_jointDens hP0
  refine ⟨c, fun β S hS => ?_⟩
  have h := congrArg (fun m : Measure (Fin p → ℝ) => m S) (hc β)
  rw [withDensity_apply _ hS, smul_apply, smul_eq_mul] at h
  exact h

theorem lintegral_swap_rect (hLC : M.LC) {S T : Set (Fin p → ℝ)} (hT : MeasurableSet T) :
    ∫⁻ γ in S, ∫⁻ β, M.jointDens γ β * M.block2 β T
      = ∫⁻ β, (∫⁻ γ in S, M.jointDens γ β) * M.block2 β T := by
  have hJ := M.measurable_jointDens hLC
  have hbT : Measurable fun β => M.block2 β T := M.block2.measurable_coe hT
  have hin : ∀ γ, ∫⁻ β, M.jointDens γ β * M.block2 β T
      = ∫⁻ β, M.jointDens γ β ∂(volume.withDensity fun β => M.block2 β T) := fun γ => by
    rw [lintegral_withDensity_eq_lintegral_mul _ hbT (hJ.of_uncurry_left (x := γ))]
    exact lintegral_congr fun β => mul_comm _ _
  have hout : Measurable fun β => ∫⁻ γ in S, M.jointDens γ β := hJ.lintegral_prod_left'
  rw [lintegral_congr hin, lintegral_lintegral_swap (f := fun γ β => M.jointDens γ β)
    hJ.aemeasurable, lintegral_withDensity_eq_lintegral_mul _ hbT hout]
  exact lintegral_congr fun β => mul_comm _ _

theorem compProd_rect (hLC : M.LC) (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) :
    ∃ c : ℝ≥0∞, ∀ {S T : Set (Fin p → ℝ)}, MeasurableSet S → MeasurableSet T →
      (M.piGammaU ⊗ₘ M.gammaKernel) (S ×ˢ T)
        = ∫⁻ β, M.jointDens (M.mean2 β) β * c * (M.block2 β S * M.block2 β T) := by
  obtain ⟨c, hc⟩ := M.setLIntegral_jointDens hP0
  refine ⟨c, fun {S T} hS hT => ?_⟩
  rw [M.compProd_apply_rect hLC hLB hS hT, M.lintegral_swap_rect hLC hT]
  refine lintegral_congr fun β => ?_
  rw [hc β hS, mul_assoc]

/-- **The γ-chain is reversible**: `(π_γ ⊗ K) ∘ swap = π_γ ⊗ K`. -/
theorem gammaKernel_reversible (hLC : M.LC) (hLB : M.LB Cmin) (hP0 : M.P0.PosDef)
    (hZt : M.piGammaU univ ≠ ⊤) :
    (M.piGamma ⊗ₘ M.gammaKernel).map Prod.swap = M.piGamma ⊗ₘ M.gammaKernel := by
  have hK := M.isMarkovKernel_gammaKernel hLC hLB
  obtain ⟨c, hc⟩ := M.compProd_rect hLC hLB hP0
  have hfin : IsFiniteMeasure (M.piGammaU ⊗ₘ M.gammaKernel) :=
    ⟨by rw [Measure.compProd_apply_univ]; exact hZt.lt_top⟩
  have hU : (M.piGammaU ⊗ₘ M.gammaKernel).map Prod.swap = M.piGammaU ⊗ₘ M.gammaKernel := by
    refine ext_of_generate_finite _ generateFrom_prod.symm isPiSystem_prod ?_ ?_
    · rintro _ ⟨A, hA, B, hB, rfl⟩
      rw [Measure.map_apply measurable_swap (hA.prod hB), Set.preimage_swap_prod, hc hB hA, hc hA hB]
      exact lintegral_congr fun β => by rw [mul_comm (M.block2 β B)]
    · rw [Measure.map_apply measurable_swap MeasurableSet.univ, Set.preimage_univ]
  rw [piGamma, Measure.compProd_smul_left, Measure.map_smul, hU]
  exact measurable_swap.aemeasurable

/-! ### The hypotheses of Proposition 29 -/

lemma distK_sq {ι : Type*} [Fintype ι] {K : Matrix ι ι ℝ} (hK : K.PosSemidef) (x y : ι → ℝ) :
    distK K x y ^ 2 = ENNReal.ofReal ((x - y) ⬝ᵥ (K *ᵥ (x - y))) := by
  have h0 : 0 ≤ (x - y) ⬝ᵥ (K *ᵥ (x - y)) := by simpa using hK.dotProduct_mulVec_nonneg (x - y)
  rw [distK, ← ENNReal.ofReal_pow (Real.sqrt_nonneg _), Real.sq_sqrt h0]

/-- `q(u + v) ≤ 2q(u) + 2q(v)` in `ℝ≥0∞`. -/
lemma ofReal_quad_add_le {ι : Type*} [Fintype ι] {K : Matrix ι ι ℝ} (hK : K.PosSemidef)
    (u v : ι → ℝ) :
    ENNReal.ofReal ((u + v) ⬝ᵥ (K *ᵥ (u + v)))
      ≤ 2 * ENNReal.ofReal (u ⬝ᵥ (K *ᵥ u)) + 2 * ENNReal.ofReal (v ⬝ᵥ (K *ᵥ v)) := by
  have hu : 0 ≤ u ⬝ᵥ (K *ᵥ u) := by simpa using hK.dotProduct_mulVec_nonneg u
  have hv : 0 ≤ v ⬝ᵥ (K *ᵥ v) := by simpa using hK.dotProduct_mulVec_nonneg v
  have h := quad_add_le hK u v
  calc ENNReal.ofReal ((u + v) ⬝ᵥ (K *ᵥ (u + v)))
      ≤ ENNReal.ofReal (2 * (u ⬝ᵥ (K *ᵥ u)) + 2 * (v ⬝ᵥ (K *ᵥ v))) := ENNReal.ofReal_le_ofReal h
    _ = _ := by
        rw [ENNReal.ofReal_add (by positivity) (by positivity), ENNReal.ofReal_mul (by norm_num),
          ENNReal.ofReal_mul (by norm_num), ENNReal.ofReal_ofNat]

theorem measurable_quadP0 (c : Fin p → ℝ) :
    Measurable fun y : Fin p → ℝ => ENNReal.ofReal ((y - c) ⬝ᵥ (M.P0 *ᵥ (y - c))) :=
  ENNReal.measurable_ofReal.comp ((continuous_id.sub continuous_const).dotProduct
    (continuous_const.matrix_mulVec (continuous_id.sub continuous_const))).measurable

theorem lintegral_quad_piGamma_lt_top (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hLC : M.LC) (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin)
    (c : Fin p → ℝ) :
    ∫⁻ y, ENNReal.ofReal ((y - c) ⬝ᵥ (M.P0 *ᵥ (y - c))) ∂M.piGamma < ⊤ := by
  obtain ⟨-, -, hqint⟩ := M.postMoments hE1 hLC hLB hP0 hR
  exact (hqint c).lintegral_lt_top

/-- Invariance in integral form: `∫∫ g dK(x) dπ_γ(x) = ∫ g dπ_γ`. -/
theorem lintegral_lintegral_gammaKernel (hLC : M.LC) (hLB : M.LB Cmin) (hP0 : M.P0.PosDef)
    {g : (Fin p → ℝ) → ℝ≥0∞} (hg : Measurable g) :
    ∫⁻ x, ∫⁻ y, g y ∂M.gammaKernel x ∂M.piGamma = ∫⁻ y, g y ∂M.piGamma := by
  conv_rhs => rw [← M.gammaKernel_invariant hLC hLB hP0]
  rw [Measure.lintegral_bind M.gammaKernel.measurable.aemeasurable hg.aemeasurable]

/-- **W₁ contraction** (from Theorem 3.1(1)):
`W_{1,P₀}(K(x), K(y)) ≤ ρ_hi ‖x - y‖_{P₀}`. -/
theorem W1_contraction (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (x y : Fin p → ℝ) :
    optCost (distK M.P0) (M.gammaKernel x) (M.gammaKernel y)
      ≤ ENNReal.ofReal (M.rhoHi Cmin * (distK M.P0 x y).toReal) := by
  have hK := M.isMarkovKernel_gammaKernel hLC hLB
  obtain ⟨K2, hfst, hsnd, hbd⟩ := M.theorem3_1_1 hE1 hE2 hE3 hE4 hLC hLB hP0
  have hρ0 : 0 ≤ M.rhoHi Cmin := M.rhoG_nonneg Cmin
  have hprob : IsProbabilityMeasure (K2 (x, y)) := by
    have h1 : (K2 (x, y)) univ = (M.gammaKernel x) univ := by
      rw [← hfst x y, Measure.map_apply measurable_fst MeasurableSet.univ, preimage_univ]
    exact ⟨h1.trans measure_univ⟩
  have hq0 : ∀ z : (Fin p → ℝ) × (Fin p → ℝ), 0 ≤ (z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2)) :=
    fun z => by simpa using M.P0_posSemidef.dotProduct_mulVec_nonneg (z.1 - z.2)
  have hqm : Measurable fun z : (Fin p → ℝ) × (Fin p → ℝ) => (z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2)) :=
    ((continuous_fst.sub continuous_snd).dotProduct
      (continuous_const.matrix_mulVec (continuous_fst.sub continuous_snd))).measurable
  have hfin : ∫⁻ z, ENNReal.ofReal ((z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2))) ∂K2 (x, y) ≠ ⊤ :=
    ne_top_of_le_ne_top ENNReal.ofReal_ne_top (hbd x y)
  obtain ⟨hsi, hsle⟩ := integral_sqrt_le (μ := K2 (x, y)) hqm hq0 hfin
  have hint : ∫ z, (z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2)) ∂K2 (x, y)
      ≤ M.rhoHi Cmin ^ 2 * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y))) := by
    rw [integral_eq_lintegral_of_nonneg_ae (ae_of_all _ hq0) hqm.aestronglyMeasurable]
    have h0 : 0 ≤ M.rhoHi Cmin ^ 2 * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y))) :=
      mul_nonneg (sq_nonneg _) (by simpa using M.P0_posSemidef.dotProduct_mulVec_nonneg (x - y))
    exact (ENNReal.toReal_le_toReal hfin ENNReal.ofReal_ne_top).2 (hbd x y) |>.trans
      (ENNReal.toReal_ofReal h0).le
  calc optCost (distK M.P0) (M.gammaKernel x) (M.gammaKernel y)
      ≤ ∫⁻ z, distK M.P0 z.1 z.2 ∂K2 (x, y) := optCost_le ⟨hfst x y, hsnd x y⟩
    _ = ENNReal.ofReal (∫ z, √((z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2))) ∂K2 (x, y)) :=
        (ofReal_integral_eq_lintegral_ofReal hsi (ae_of_all _ fun z => Real.sqrt_nonneg _)).symm
    _ ≤ ENNReal.ofReal (√(M.rhoHi Cmin ^ 2 * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y))))) :=
        ENNReal.ofReal_le_ofReal (hsle.trans (Real.sqrt_le_sqrt hint))
    _ = ENNReal.ofReal (M.rhoHi Cmin * (distK M.P0 x y).toReal) := by
        rw [distK, ENNReal.toReal_ofReal (Real.sqrt_nonneg _), Real.sqrt_mul (sq_nonneg _),
          Real.sqrt_sq hρ0]

/-- **Finite first moments**: `∫ ‖x - y‖_{P₀} dK(x)(y) < ∞` for every `x`. -/
theorem lintegral_dist_lt_top (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (x : Fin p → ℝ) :
    ∫⁻ y, distK M.P0 x y ∂M.gammaKernel x < ⊤ := by
  have hK := M.isMarkovKernel_gammaKernel hLC hLB
  have hπ := M.isProbabilityMeasure_piGamma (M.piGammaU_ne_zero hLC)
    (M.piGammaU_ne_top hLC hLB hP0 hR)
  have hps := M.P0_posSemidef
  -- a point `y₀` whose next-step second moment about `x` is finite
  have hmeas : Measurable fun y => ∫⁻ y', ENNReal.ofReal ((y' - x) ⬝ᵥ (M.P0 *ᵥ (y' - x)))
      ∂M.gammaKernel y := (M.measurable_quadP0 x).lintegral_kernel
  have hfin : ∫⁻ y, ∫⁻ y', ENNReal.ofReal ((y' - x) ⬝ᵥ (M.P0 *ᵥ (y' - x))) ∂M.gammaKernel y
      ∂M.piGamma < ⊤ := by
    rw [M.lintegral_lintegral_gammaKernel hLC hLB hP0 (M.measurable_quadP0 x)]
    exact M.lintegral_quad_piGamma_lt_top hE1 hLC hLB hP0 hR x
  have : (ae M.piGamma).NeBot := ae_neBot.2 (IsProbabilityMeasure.ne_zero _)
  obtain ⟨y0, hy0⟩ := (ae_lt_top hmeas hfin.ne).exists
  -- couple the steps from `x` and `y₀`
  obtain ⟨K2, hfst, hsnd, hbd⟩ := M.theorem3_1_1 hE1 hE2 hE3 hE4 hLC hLB hP0
  have hq2 : ∫⁻ y, ENNReal.ofReal ((y - x) ⬝ᵥ (M.P0 *ᵥ (y - x))) ∂M.gammaKernel x < ⊤ := by
    have hm1 : Measurable fun z : (Fin p → ℝ) × (Fin p → ℝ) =>
        ENNReal.ofReal ((z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2))) :=
      ENNReal.measurable_ofReal.comp ((continuous_fst.sub continuous_snd).dotProduct
        (continuous_const.matrix_mulVec (continuous_fst.sub continuous_snd))).measurable
    rw [← hfst x y0, lintegral_map (M.measurable_quadP0 x) measurable_fst]
    calc ∫⁻ z, ENNReal.ofReal ((z.1 - x) ⬝ᵥ (M.P0 *ᵥ (z.1 - x))) ∂K2 (x, y0)
        ≤ ∫⁻ z, (2 * ENNReal.ofReal ((z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2)))
            + 2 * ENNReal.ofReal ((z.2 - x) ⬝ᵥ (M.P0 *ᵥ (z.2 - x)))) ∂K2 (x, y0) :=
          lintegral_mono fun z => by
            have h := ofReal_quad_add_le hps (z.1 - z.2) (z.2 - x)
            rwa [sub_add_sub_cancel] at h
      _ = 2 * ∫⁻ z, ENNReal.ofReal ((z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2))) ∂K2 (x, y0)
            + 2 * ∫⁻ z, ENNReal.ofReal ((z.2 - x) ⬝ᵥ (M.P0 *ᵥ (z.2 - x))) ∂K2 (x, y0) := by
          rw [lintegral_add_left (hm1.const_mul 2), lintegral_const_mul _ hm1,
            lintegral_const_mul _ (show Measurable fun z : (Fin p → ℝ) × (Fin p → ℝ) =>
              ENNReal.ofReal ((z.2 - x) ⬝ᵥ (M.P0 *ᵥ (z.2 - x))) from
                (M.measurable_quadP0 x).comp measurable_snd)]
      _ < ⊤ := by
          have h2 : ∫⁻ z, ENNReal.ofReal ((z.2 - x) ⬝ᵥ (M.P0 *ᵥ (z.2 - x))) ∂K2 (x, y0)
              = ∫⁻ y', ENNReal.ofReal ((y' - x) ⬝ᵥ (M.P0 *ᵥ (y' - x))) ∂M.gammaKernel y0 := by
            rw [← hsnd x y0, lintegral_map (M.measurable_quadP0 x) measurable_snd]
          rw [h2]
          exact ENNReal.add_lt_top.2 ⟨ENNReal.mul_lt_top ENNReal.ofNat_lt_top
            (lt_of_le_of_lt (hbd x y0) ENNReal.ofReal_lt_top),
            ENNReal.mul_lt_top ENNReal.ofNat_lt_top hy0⟩
  -- `‖x - y‖ ≤ 1 + ‖y - x‖²`
  have hone : IsProbabilityMeasure (M.gammaKernel x) := inferInstance
  calc ∫⁻ y, distK M.P0 x y ∂M.gammaKernel x
      ≤ ∫⁻ y, (1 + ENNReal.ofReal ((y - x) ⬝ᵥ (M.P0 *ᵥ (y - x)))) ∂M.gammaKernel x :=
        lintegral_mono fun y => by
          have hq : 0 ≤ (y - x) ⬝ᵥ (M.P0 *ᵥ (y - x)) := by
            simpa using hps.dotProduct_mulVec_nonneg (y - x)
          have hsym : (x - y) ⬝ᵥ (M.P0 *ᵥ (x - y)) = (y - x) ⬝ᵥ (M.P0 *ᵥ (y - x)) := by
            rw [← neg_sub y x, mulVec_neg, neg_dotProduct, dotProduct_neg, neg_neg]
          rw [distK, hsym, ← ENNReal.ofReal_one, ← ENNReal.ofReal_add zero_le_one hq]
          refine ENNReal.ofReal_le_ofReal ?_
          have := Real.sqrt_le_sqrt (show (y - x) ⬝ᵥ (M.P0 *ᵥ (y - x)) ≤ (1 + (y - x) ⬝ᵥ (M.P0 *ᵥ (y - x))) ^ 2 by nlinarith)
          rw [Real.sqrt_sq (by linarith)] at this
          exact this
    _ = 1 + ∫⁻ y, ENNReal.ofReal ((y - x) ⬝ᵥ (M.P0 *ᵥ (y - x))) ∂M.gammaKernel x := by
        rw [lintegral_add_left measurable_const, lintegral_const, measure_univ, one_mul]
    _ < ⊤ := ENNReal.add_lt_top.2 ⟨ENNReal.one_lt_top, hq2⟩

/-- **Finite average spread**: `∫∫∫ ‖y - z‖²_{P₀} dK(x)(y) dK(x)(z) dπ_γ(x) < ∞`. -/
theorem spread_lt_top (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) :
    ∫⁻ x, ∫⁻ y, ∫⁻ z, distK M.P0 y z ^ 2 ∂M.gammaKernel x ∂M.gammaKernel x ∂M.piGamma < ⊤ := by
  have hK := M.isMarkovKernel_gammaKernel hLC hLB
  have hps := M.P0_posSemidef
  set Q : (Fin p → ℝ) → ℝ≥0∞ := fun y => ENNReal.ofReal ((y - 0) ⬝ᵥ (M.P0 *ᵥ (y - 0))) with hQ
  have hQm : Measurable Q := M.measurable_quadP0 0
  have hpt : ∀ y z : Fin p → ℝ, distK M.P0 y z ^ 2 ≤ 2 * Q y + 2 * Q z := fun y z => by
    rw [distK_sq hps]
    have h := ofReal_quad_add_le hps (y - 0) (0 - z)
    have e1 : y - 0 + (0 - z) = y - z := by abel
    have e2 : (0 - z) ⬝ᵥ (M.P0 *ᵥ (0 - z)) = (z - 0) ⬝ᵥ (M.P0 *ᵥ (z - 0)) := by
      rw [← neg_sub z 0, mulVec_neg, neg_dotProduct, dotProduct_neg, neg_neg]
    rwa [e1, e2] at h
  have hinner : ∀ x, ∫⁻ y, ∫⁻ z, distK M.P0 y z ^ 2 ∂M.gammaKernel x ∂M.gammaKernel x
      ≤ 4 * ∫⁻ y, Q y ∂M.gammaKernel x := fun x => by
    calc ∫⁻ y, ∫⁻ z, distK M.P0 y z ^ 2 ∂M.gammaKernel x ∂M.gammaKernel x
        ≤ ∫⁻ y, ∫⁻ z, (2 * Q y + 2 * Q z) ∂M.gammaKernel x ∂M.gammaKernel x :=
          lintegral_mono fun y => lintegral_mono fun z => hpt y z
      _ = ∫⁻ y, (2 * Q y + 2 * ∫⁻ z, Q z ∂M.gammaKernel x) ∂M.gammaKernel x := by
          refine lintegral_congr fun y => ?_
          rw [lintegral_add_left measurable_const, lintegral_const, measure_univ, mul_one,
            lintegral_const_mul _ hQm]
      _ = 4 * ∫⁻ y, Q y ∂M.gammaKernel x := by
          rw [lintegral_add_left (hQm.const_mul 2), lintegral_const, measure_univ, mul_one,
            lintegral_const_mul _ hQm]
          ring
  calc ∫⁻ x, ∫⁻ y, ∫⁻ z, distK M.P0 y z ^ 2 ∂M.gammaKernel x ∂M.gammaKernel x ∂M.piGamma
      ≤ ∫⁻ x, 4 * ∫⁻ y, Q y ∂M.gammaKernel x ∂M.piGamma := lintegral_mono hinner
    _ = 4 * ∫⁻ y, Q y ∂M.piGamma := by
        rw [lintegral_const_mul _ hQm.lintegral_kernel,
          M.lintegral_lintegral_gammaKernel hLC hLB hP0 hQm]
    _ < ⊤ := ENNReal.mul_lt_top ENNReal.ofNat_lt_top
        (M.lintegral_quad_piGamma_lt_top hE1 hLC hLB hP0 hR 0)

/-! ### Theorem 3.1(3) -/

/-- **Core 29, Theorem 3.1(3).** Under LC, LB, `P₀ ≻ 0` and Condition R, with
E1–E5: for every mean-zero `f ∈ L²(π_γ)`, `‖Kf‖_{L²(π_γ)} ≤ ρ_hi ‖f‖_{L²(π_γ)}`. -/
theorem theorem3_1_3 (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hE5 : Literature.Ollivier2009.Proposition29)
    (hLC : M.LC) (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin)
    (f : (Fin p → ℝ) → ℝ) (hf : MemLp f 2 M.piGamma) (hf0 : ∫ x, f x ∂M.piGamma = 0) :
    ∫ x, (∫ y, f y ∂M.gammaKernel x) ^ 2 ∂M.piGamma
      ≤ M.rhoHi Cmin ^ 2 * ∫ x, f x ^ 2 ∂M.piGamma := by
  have hK := M.isMarkovKernel_gammaKernel hLC hLB
  have hZt := M.piGammaU_ne_top hLC hLB hP0 hR
  have hπ := M.isProbabilityMeasure_piGamma (M.piGammaU_ne_zero hLC) hZt
  have hR' : M.rhoHi Cmin < 1 := hR
  have h := hE5 p M.P0 hP0 M.gammaKernel M.piGamma (M.gammaKernel_reversible hLC hLB hP0 hZt)
    (M.lintegral_dist_lt_top hE1 hE2 hE3 hE4 hLC hLB hP0 hR) (1 - M.rhoHi Cmin)
    (by linarith) (fun x y => by
      rw [sub_sub_cancel]
      exact M.W1_contraction hE1 hE2 hE3 hE4 hLC hLB hP0 x y)
    (M.spread_lt_top hE1 hLC hLB hP0 hR) f hf hf0
  rwa [sub_sub_cancel] at h

/-- **Core 29, Theorem 3.1(3)**: `ρ⋆ ≤ ρ_hi` (Definition 2.5). -/
theorem theorem3_1_3_rate (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hE5 : Literature.Ollivier2009.Proposition29)
    (hLC : M.LC) (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) :
    l2Rate M.gammaKernel M.piGamma ≤ M.rhoHi Cmin :=
  l2Rate_le (M.rhoG_nonneg Cmin) fun f hf hf0 =>
    M.theorem3_1_3 hE1 hE2 hE3 hE4 hE5 hLC hLB hP0 hR f hf hf0

end Model

end TwoBlockGibbs.LogConcaveGroups
