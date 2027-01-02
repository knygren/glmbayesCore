module

public import TwoBlockGibbs.LogConcaveGroups.Corollary41
public import StatFoundations.Probability.TotalVariation.Tilt

/-!
# Distance to the true posterior (Core 29, §5)

For the ridge model `M^ω` (Definition 2.1, `Model.ridge`) with reference data
`mᵢ, gᵢ, C_i^Q`, let `S(β) = Σᵢ (T_{mᵢ}(βᵢ) - ℓᵢ(βᵢ))` (`Sdev`). Then exactly

`π^ω(γ, β) ∝ π(γ, β) e^{ωS(β)}` (`ridge_jointDens`, `ridge_jointLaw`),

so the joint ridge posterior is the exponential tilt of the true joint posterior
`π` (`jointLaw`), whose `γ`-marginal is `π_γ` (`map_fst_jointLaw`).

* **Proposition 5.2** (`proposition5_2_marginal`, `proposition5_2_a`,
  `proposition5_2_b`): `TV(π_γ, π^ω_γ) ≤ TV(π, π^ω)`, and the two bounds of
  `StatFoundations.tv_tilt_le_a` / `tv_tilt_le_b` for `TV(π, π^ω)`, with the
  moments of `S` under the true posterior.
* **Theorem 5.3** (`theorem5_3`, LC only): for the ridge sampler started in the
  admissible set of the ridge model,
  `TV(L^ω(γ⁽ᵏ⁾), π_γ) ≤ ρ^G(ωC^Q)^k √(p/(2π(1 - ρ^G(ωC^Q)))) + TV(π^ω_γ, π_γ)`.
  Triangle inequality, Corollary 4.1(2) for the ridge model (LC and LB by
  Lemma 2.9), and `ρ_hi ≤ ρ^G(ωC^Q)`.

Theorem 5.3 uses E1–E4 as hypotheses; Proposition 5.2 assumes nothing.
-/

@[expose] public section

open Real Matrix MeasureTheory ProbabilityTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

namespace Model

variable {J p q : ℕ} (M : Model J p q)

/-- Under LC, Assumption LB holds with the floor `0`. -/
theorem LB_zero (hLC : M.LC) : M.LB 0 := fun i =>
  ⟨PosSemidef.zero, (hLC i).congr fun b _ => by simp⟩

/-! ### The joint posterior -/

/-- The joint posterior of `(γ, β)`, unnormalized. -/
noncomputable def jointU : Measure ((Fin p → ℝ) × (Fin J → Fin q → ℝ)) :=
  volume.withDensity fun z => M.jointDens z.1 z.2

/-- The joint posterior `π` of `(γ, β)`. -/
noncomputable def jointLaw : Measure ((Fin p → ℝ) × (Fin J → Fin q → ℝ)) :=
  (M.jointU univ)⁻¹ • M.jointU

theorem map_fst_jointU (hLC : M.LC) : M.jointU.map Prod.fst = M.piGammaU := by
  have hJ := M.measurable_jointDens hLC
  ext s hs
  rw [Measure.map_apply measurable_fst hs, jointU, withDensity_apply _ (measurable_fst hs),
    piGammaU, withDensity_apply _ hs, ← Set.prod_univ, Measure.volume_eq_prod,
    ← Measure.prod_restrict, Measure.restrict_univ, lintegral_prod _ hJ.aemeasurable]
  exact lintegral_congr fun γ => M.lintegral_jointDens_beta hLC (M.LB_zero hLC) γ

theorem jointU_univ (hLC : M.LC) : M.jointU univ = M.piGammaU univ := by
  rw [← M.map_fst_jointU hLC, Measure.map_apply measurable_fst MeasurableSet.univ, preimage_univ]

/-- The `γ`-marginal of the joint posterior is `π_γ`. -/
theorem map_fst_jointLaw (hLC : M.LC) : M.jointLaw.map Prod.fst = M.piGamma := by
  rw [jointLaw, Measure.map_smul, M.map_fst_jointU hLC, M.jointU_univ hLC]
  · rfl
  · exact measurable_fst.aemeasurable

theorem isProbabilityMeasure_jointLaw (hLC : M.LC) (hZt : M.piGammaU univ ≠ ⊤) :
    IsProbabilityMeasure M.jointLaw :=
  ⟨by rw [jointLaw, smul_apply, smul_eq_mul, M.jointU_univ hLC,
    ENNReal.inv_mul_cancel (M.piGammaU_ne_zero hLC) hZt]⟩

/-! ### The ridge posterior is an exponential tilt -/

variable (ω : ℝ) (m g : Fin J → Fin q → ℝ) (CQ : Fin J → Matrix (Fin q) (Fin q) ℝ)

/-- `S(β) = Σᵢ (T_{mᵢ}(βᵢ) - ℓᵢ(βᵢ))`. -/
noncomputable def Sdev (β : Fin J → Fin q → ℝ) : ℝ :=
  ∑ i, (taylorQuad (M.ell i (m i)) (m i) (g i) (CQ i) (β i) - M.ell i (β i))

theorem continuous_Sdev (hLC : M.LC) : Continuous (M.Sdev m g CQ) := by
  unfold Sdev taylorQuad
  refine continuous_finsetSum _ fun i _ => ?_
  have hb : Continuous fun β : Fin J → Fin q → ℝ => β i - m i :=
    (continuous_apply i).sub continuous_const
  exact ((continuous_const.add (continuous_const.dotProduct hb)).sub
    (continuous_const.mul (hb.dotProduct (continuous_const.matrix_mulVec hb)))).sub
    ((M.continuous_ell hLC i).comp (continuous_apply i))

theorem ridge_jointDens (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) :
    (M.ridge ω m g CQ).jointDens γ β
      = M.jointDens γ β * ENNReal.ofReal (exp (ω * M.Sdev m g CQ β)) := by
  have hc : ∀ i, (M.ridge ω m g CQ).condDensU i γ (β i) = M.condDensU i γ (β i)
      * ENNReal.ofReal (exp (ω * (taylorQuad (M.ell i (m i)) (m i) (g i) (CQ i) (β i)
        - M.ell i (β i)))) := fun i => by
    unfold condDensU
    rw [← ENNReal.ofReal_mul (exp_pos _).le, ← Real.exp_add]
    congr 2
    simp only [ridge, ridgeEll]
    ring
  rw [jointDens, jointDens, Finset.prod_congr rfl fun i _ => hc i, Finset.prod_mul_distrib,
    ← mul_assoc, ← ENNReal.ofReal_prod_of_nonneg fun i _ => (exp_pos _).le, ← Real.exp_sum,
    Sdev, Finset.mul_sum]
  rfl

theorem ridge_jointU (hLC : M.LC) :
    (M.ridge ω m g CQ).jointU
      = M.jointU.withDensity fun z => ENNReal.ofReal (exp (ω * M.Sdev m g CQ z.2)) := by
  have hJ := M.measurable_jointDens hLC
  have hS : Measurable fun z : (Fin p → ℝ) × (Fin J → Fin q → ℝ) =>
      ENNReal.ofReal (exp (ω * M.Sdev m g CQ z.2)) :=
    ENNReal.measurable_ofReal.comp
      ((measurable_const.mul ((M.continuous_Sdev m g CQ hLC).measurable.comp measurable_snd)).exp)
  rw [jointU, jointU, ← withDensity_mul _ hJ hS]
  congr 1
  funext z
  exact M.ridge_jointDens ω m g CQ z.1 z.2

/-- Under the true posterior, `e^{ωS}` is integrable when the ridge posterior is
normalizable. -/
theorem integrable_exp_Sdev (hLC : M.LC) (hNLC : (M.ridge ω m g CQ).LC)
    (hZt' : (M.ridge ω m g CQ).piGammaU univ ≠ ⊤) :
    Integrable (fun z => exp (ω * M.Sdev m g CQ z.2)) M.jointLaw := by
  have hSm : Measurable fun z : (Fin p → ℝ) × (Fin J → Fin q → ℝ) => exp (ω * M.Sdev m g CQ z.2) :=
    (measurable_const.mul ((M.continuous_Sdev m g CQ hLC).measurable.comp measurable_snd)).exp
  refine ⟨hSm.aestronglyMeasurable, (hasFiniteIntegral_iff_ofReal
    (ae_of_all _ fun z => (exp_pos _).le)).2 ?_⟩
  have h : (M.ridge ω m g CQ).jointU univ
      = ∫⁻ z, ENNReal.ofReal (exp (ω * M.Sdev m g CQ z.2)) ∂M.jointU := by
    rw [M.ridge_jointU ω m g CQ hLC, withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]
  have hNt : (M.ridge ω m g CQ).jointU univ ≠ ⊤ := by
    rwa [(M.ridge ω m g CQ).jointU_univ hNLC]
  have hZ0 : M.jointU univ ≠ 0 := by
    rw [M.jointU_univ hLC]
    exact M.piGammaU_ne_zero hLC
  rw [jointLaw, lintegral_smul_measure, ← h]
  exact ENNReal.mul_lt_top (ENNReal.inv_lt_top.2 (pos_iff_ne_zero.2 hZ0)) hNt.lt_top

/-- **The ridge posterior is the exponential tilt of the true posterior**:
`π^ω = π^{ωS}`. -/
theorem ridge_jointLaw (hLC : M.LC) (hNLC : (M.ridge ω m g CQ).LC) (hZt : M.piGammaU univ ≠ ⊤)
    (hZt' : (M.ridge ω m g CQ).piGammaU univ ≠ ⊤) :
    (M.ridge ω m g CQ).jointLaw = tiltLaw M.jointLaw fun z => ω * M.Sdev m g CQ z.2 := by
  have hπ := M.isProbabilityMeasure_jointLaw hLC hZt
  have hπ' := (M.ridge ω m g CQ).isProbabilityMeasure_jointLaw hNLC hZt'
  have hSm : Measurable fun z : (Fin p → ℝ) × (Fin J → Fin q → ℝ) => ω * M.Sdev m g CQ z.2 :=
    measurable_const.mul ((M.continuous_Sdev m g CQ hLC).measurable.comp measurable_snd)
  have hZ0 : M.jointU univ ≠ 0 := by rw [M.jointU_univ hLC]; exact M.piGammaU_ne_zero hLC
  have hZt0 : M.jointU univ ≠ ⊤ := by rwa [M.jointU_univ hLC]
  have hU : M.jointU = M.jointU univ • M.jointLaw := by
    rw [jointLaw, smul_smul, ENNReal.mul_inv_cancel hZ0 hZt0, one_smul]
  refine tiltLaw_eq_of_smul hSm (M.integrable_exp_Sdev ω m g CQ hLC hNLC hZt')
    (c := ((M.ridge ω m g CQ).jointU univ)⁻¹ * M.jointU univ) ?_
  have hNU : (M.ridge ω m g CQ).jointU = M.jointU univ
      • M.jointLaw.withDensity fun z => ENNReal.ofReal (exp (ω * M.Sdev m g CQ z.2)) := by
    rw [M.ridge_jointU ω m g CQ hLC]
    conv_lhs => rw [hU]
    rw [withDensity_smul_measure]
  show ((M.ridge ω m g CQ).jointU univ)⁻¹ • (M.ridge ω m g CQ).jointU = _
  conv_lhs => arg 2; rw [hNU]
  rw [smul_smul]

/-- **Proposition 5.2 (marginal).** `TV(π_γ, π^ω_γ) ≤ TV(π, π^ω)`. -/
theorem proposition5_2_marginal (hLC : M.LC) (hNLC : (M.ridge ω m g CQ).LC)
    (hZt : M.piGammaU univ ≠ ⊤) (hZt' : (M.ridge ω m g CQ).piGammaU univ ≠ ⊤) :
    tv M.piGamma (M.ridge ω m g CQ).piGamma ≤ tv M.jointLaw (M.ridge ω m g CQ).jointLaw := by
  have hπ := M.isProbabilityMeasure_jointLaw hLC hZt
  have hπ' := (M.ridge ω m g CQ).isProbabilityMeasure_jointLaw hNLC hZt'
  have h := tv_map_le M.jointLaw (M.ridge ω m g CQ).jointLaw measurable_fst
  rwa [M.map_fst_jointLaw hLC, (M.ridge ω m g CQ).map_fst_jointLaw hNLC] at h

/-- **Core 29, Proposition 5.2(a).** With `S = Sdev`, `m = E_π S`, `V = E_π(S - m)²`
and `Λ = log E_π e^{ω(S - m)}`, for `ω ≥ 0`:
`TV(π_γ, π^ω_γ) ≤ TV(π, π^ω) ≤ ½(ω²V + Λ²)^{1/2}(1 + E_π e^{2ω(S - m)})^{1/2}`. -/
theorem proposition5_2_a (hLC : M.LC) (hNLC : (M.ridge ω m g CQ).LC)
    (hZt : M.piGammaU univ ≠ ⊤) (hZt' : (M.ridge ω m g CQ).piGammaU univ ≠ ⊤) (hω : 0 ≤ ω)
    (hS : Integrable (fun z => M.Sdev m g CQ z.2) M.jointLaw)
    (hV : Integrable (fun z => (M.Sdev m g CQ z.2 - ∫ y, M.Sdev m g CQ y.2 ∂M.jointLaw) ^ 2)
      M.jointLaw)
    (hE2 : Integrable (fun z => exp (2 * (ω * (M.Sdev m g CQ z.2
      - ∫ y, M.Sdev m g CQ y.2 ∂M.jointLaw)))) M.jointLaw) :
    tv M.piGamma (M.ridge ω m g CQ).piGamma ≤ tv M.jointLaw (M.ridge ω m g CQ).jointLaw ∧
      tv M.jointLaw (M.ridge ω m g CQ).jointLaw
        ≤ 1 / 2 * √(ω ^ 2 * ∫ z, (M.Sdev m g CQ z.2 - ∫ y, M.Sdev m g CQ y.2 ∂M.jointLaw) ^ 2
            ∂M.jointLaw + log (∫ z, exp (ω * (M.Sdev m g CQ z.2
              - ∫ y, M.Sdev m g CQ y.2 ∂M.jointLaw)) ∂M.jointLaw) ^ 2)
          * √(1 + ∫ z, exp (2 * (ω * (M.Sdev m g CQ z.2
              - ∫ y, M.Sdev m g CQ y.2 ∂M.jointLaw))) ∂M.jointLaw) := by
  have hπ := M.isProbabilityMeasure_jointLaw hLC hZt
  refine ⟨M.proposition5_2_marginal ω m g CQ hLC hNLC hZt hZt', ?_⟩
  rw [M.ridge_jointLaw ω m g CQ hLC hNLC hZt hZt']
  exact tv_tilt_le_a ((M.continuous_Sdev m g CQ hLC).measurable.comp measurable_snd) hS hω hV
    (M.integrable_exp_Sdev ω m g CQ hLC hNLC hZt') hE2

/-- **Core 29, Proposition 5.2(b).** If `S ≤ Mb`, with `Δ = Mb - E_π S`:
`TV(π_γ, π^ω_γ) ≤ TV(π, π^ω) ≤ (ω/2)e^{ωΔ}(E_π|S - E_πS| + (ω/2)e^{ωΔ}V)`. -/
theorem proposition5_2_b (hLC : M.LC) (hNLC : (M.ridge ω m g CQ).LC)
    (hZt : M.piGammaU univ ≠ ⊤) (hZt' : (M.ridge ω m g CQ).piGammaU univ ≠ ⊤) (hω : 0 ≤ ω)
    (hS : Integrable (fun z => M.Sdev m g CQ z.2) M.jointLaw)
    (hV : Integrable (fun z => (M.Sdev m g CQ z.2 - ∫ y, M.Sdev m g CQ y.2 ∂M.jointLaw) ^ 2)
      M.jointLaw) {Mb : ℝ} (hMb : ∀ β, M.Sdev m g CQ β ≤ Mb) :
    tv M.piGamma (M.ridge ω m g CQ).piGamma ≤ tv M.jointLaw (M.ridge ω m g CQ).jointLaw ∧
      tv M.jointLaw (M.ridge ω m g CQ).jointLaw
        ≤ ω / 2 * exp (ω * (Mb - ∫ y, M.Sdev m g CQ y.2 ∂M.jointLaw))
          * (∫ z, |M.Sdev m g CQ z.2 - ∫ y, M.Sdev m g CQ y.2 ∂M.jointLaw| ∂M.jointLaw
            + ω / 2 * exp (ω * (Mb - ∫ y, M.Sdev m g CQ y.2 ∂M.jointLaw))
              * ∫ z, (M.Sdev m g CQ z.2 - ∫ y, M.Sdev m g CQ y.2 ∂M.jointLaw) ^ 2 ∂M.jointLaw) := by
  have hπ := M.isProbabilityMeasure_jointLaw hLC hZt
  refine ⟨M.proposition5_2_marginal ω m g CQ hLC hNLC hZt hZt', ?_⟩
  rw [M.ridge_jointLaw ω m g CQ hLC hNLC hZt hZt']
  exact tv_tilt_le_b ((M.continuous_Sdev m g CQ hLC).measurable.comp measurable_snd) hS hω hV
    (M.integrable_exp_Sdev ω m g CQ hLC hNLC hZt') fun z => hMb z.2

/-! ### Theorem 5.3 -/

/-- **Core 29, Theorem 5.3 (end-to-end bound; LC only).** Suppose LC, `P₀ ≻ 0`,
the true posterior is proper, `ω ∈ [0, 1]`, `C_i^Q ⪰ 0` and
`ρ^G(ωC^Q) < 1`, with E1–E4. For the ridge sampler started at `γ⁽⁰⁾` in the
admissible set of the ridge model (floors `ωC_i^Q`) and `k ≥ 1`,
`TV(L^ω(γ⁽ᵏ⁾), π_γ) ≤ ρ^G(ωC^Q)^k √(p/(2π(1 - ρ^G(ωC^Q)))) + TV(π^ω_γ, π_γ)`. -/
theorem theorem5_3 (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hP0 : M.P0.PosDef)
    (hZt : M.piGammaU univ ≠ ⊤) {ω : ℝ} (hω0 : 0 ≤ ω) (hω1 : ω ≤ 1)
    (m g : Fin J → Fin q → ℝ) {CQ : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hCQ : ∀ i, (CQ i).PosSemidef) (hRG : M.rhoG (fun i => ω • CQ i) < 1) (γ0 : Fin p → ℝ)
    (hγ0 : (M.ridge ω m g CQ).admissible (ridgeFloor ω 0 CQ) γ0) {k : ℕ} (hk : 1 ≤ k) :
    tv ((M.ridge ω m g CQ).chainLaw (Measure.dirac γ0) k) M.piGamma
      ≤ M.rhoG (fun i => ω • CQ i) ^ k * √(p / (2 * π * (1 - M.rhoG fun i => ω • CQ i)))
        + tv (M.ridge ω m g CQ).piGamma M.piGamma := by
  set N := M.ridge ω m g CQ with hN
  have hLB0 := M.LB_zero hLC
  have hNLC : N.LC := M.ridge_LC hω0 hω1 hLB0 m g hCQ
  have hNLB : N.LB (ridgeFloor ω 0 CQ) := M.ridge_LB hω0 hω1 hLB0 m g hCQ
  have hρ : N.rhoHi (ridgeFloor ω 0 CQ) ≤ M.rhoG fun i => ω • CQ i :=
    M.lemma2_9_rhoHi hω0 hω1 (fun _ => PosSemidef.zero) m g hCQ
  have hNR : N.ConditionR (ridgeFloor ω 0 CQ) := lt_of_le_of_lt hρ hRG
  have hNP0 : N.P0.PosDef := hP0
  have h1 := N.corollary4_1_2 hE1 hE2 hE3 hE4 hNLC hNLB hNP0 hNR γ0 hγ0 hk
  have hρ0 : 0 ≤ N.rhoHi (ridgeFloor ω 0 CQ) := N.rhoG_nonneg _
  have hden : 0 < 2 * π * (1 - M.rhoG fun i => ω • CQ i) := by
    have := Real.pi_pos
    have : 0 < 1 - M.rhoG fun i => ω • CQ i := by linarith
    positivity
  have hmono : N.rhoHi (ridgeFloor ω 0 CQ) ^ k
        * √(p / (2 * π * (1 - N.rhoHi (ridgeFloor ω 0 CQ))))
      ≤ M.rhoG (fun i => ω • CQ i) ^ k * √(p / (2 * π * (1 - M.rhoG fun i => ω • CQ i))) := by
    refine mul_le_mul (pow_le_pow_left₀ hρ0 hρ k) (Real.sqrt_le_sqrt ?_) (Real.sqrt_nonneg _)
      (pow_nonneg (hρ0.trans hρ) k)
    refine div_le_div_of_nonneg_left (Nat.cast_nonneg p) hden ?_
    have := Real.pi_pos
    nlinarith
  -- probabilities
  have hK : IsMarkovKernel N.gammaKernel := by
    unfold gammaKernel
    have := N.isMarkovKernel_block2
    have := N.isMarkovKernel_block1 hNLC hNLB
    infer_instance
  have hL : IsProbabilityMeasure (N.chainLaw (Measure.dirac γ0) k) :=
    isProbabilityMeasure_iterComp N.gammaKernel (Measure.dirac γ0) k
  have hπN := N.isProbabilityMeasure_piGamma (N.piGammaU_ne_zero hNLC)
    (N.piGammaU_ne_top hNLC hNLB hNP0 hNR)
  have hπ := M.isProbabilityMeasure_piGamma (M.piGammaU_ne_zero hLC) hZt
  have htri := tv_triangle (N.chainLaw (Measure.dirac γ0) k) N.piGamma M.piGamma
  linarith

end Model

end TwoBlockGibbs.LogConcaveGroups
