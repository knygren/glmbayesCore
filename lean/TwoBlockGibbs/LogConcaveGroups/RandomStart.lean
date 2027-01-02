module

public import TwoBlockGibbs.LogConcaveGroups.Certificate

/-!
# A random start (Core 29, Proposition A.11)

For a random start `γ⁽⁰⁾ ∼ μ₀` and any mode `γ⋆` of `π_γ`, with `γ̄` the
posterior mean,

`TV(L(γ⁽ᵏ⁾), π_γ) ≤ 2Φ(½ρ_hi^k (E_{μ₀}‖γ⁽⁰⁾ - γ̄‖²_{P₀} + p/(1 - ρ_hi) - ‖γ⋆ - γ̄‖²_{P₀})^{1/2}) - 1`

(`propositionA11`). The law from `μ₀` is the `μ₀`-mixture of the laws from
fixed starts (`iterComp_eq`, `iterComp_dirac`), so the TV is at most the
`μ₀`-average of the fixed-start bounds (`tv_bind_le`). For a fixed start `x`,
Theorem 3.1(2) with `c = x` and `B = ‖x - γ̄‖²_{P₀} + tr(P₀ Cov)` (bias–variance)
gives `2Φ(½ρ_hi^k √B) - 1`; Jensen for the concave `2Φ(·/2) - 1` and for `√`
moves the average inside, and Lemma A.8's bound at the mode,
`tr(P₀ Cov) + ‖γ⋆ - γ̄‖²_{P₀} ≤ p/(1 - ρ_hi)`, finishes.

Uses E1–E4 as hypotheses.
-/

@[expose] public section

open Real Matrix MeasureTheory ProbabilityTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

section Chain

variable {α : Type*} [MeasurableSpace α]

/-- The `j`-step kernel `Kʲ`. -/
noncomputable def kpow (K : Kernel α α) : ℕ → Kernel α α
  | 0 => Kernel.id
  | j + 1 => K ∘ₖ kpow K j

theorem isMarkovKernel_kpow (K : Kernel α α) [IsMarkovKernel K] : ∀ j, IsMarkovKernel (kpow K j)
  | 0 => by
    show IsMarkovKernel Kernel.id
    infer_instance
  | j + 1 => by
    have := isMarkovKernel_kpow K j
    show IsMarkovKernel (K ∘ₖ kpow K j)
    infer_instance

theorem iterComp_eq (K : Kernel α α) (ν0 : Measure α) : ∀ j, iterComp K ν0 j = kpow K j ∘ₘ ν0
  | 0 => by
    show ν0 = Kernel.id ∘ₘ ν0
    rw [Measure.id_comp]
  | j + 1 => by
    show K ∘ₘ iterComp K ν0 j = (K ∘ₖ kpow K j) ∘ₘ ν0
    rw [iterComp_eq K ν0 j, Measure.comp_assoc]

theorem iterComp_dirac (K : Kernel α α) (x : α) (j : ℕ) :
    iterComp K (Measure.dirac x) j = kpow K j x := by
  rw [iterComp_eq]
  exact Measure.dirac_bind (kpow K j).measurable x

end Chain

theorem Phi_le_one (t : ℝ) : Phi t ≤ 1 := by
  have h := Phi_neg t
  have h0 : 0 ≤ Phi (-t) := measureReal_nonneg
  linarith

theorem tvShape_le_one (x : ℝ) : tvShape x ≤ 1 := by
  unfold tvShape
  linarith [Phi_le_one (x / 2)]

namespace Model

variable {J p q : ℕ} (M : Model J p q) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}

/-- **Core 29, Proposition A.11 (random start).** Under LC, LB, `P₀ ≻ 0` and
Condition R, with E1–E4: for a start law `μ₀` with
`E_{μ₀}‖γ⁽⁰⁾ - γ̄‖²_{P₀} < ∞`, any mode `γ⋆` of `π_γ` and `k ≥ 1`,
`TV(L(γ⁽ᵏ⁾), π_γ) ≤ 2Φ(½ρ_hi^k (E_{μ₀}‖γ⁽⁰⁾ - γ̄‖²_{P₀} + p/(1 - ρ_hi) - ‖γ⋆ - γ̄‖²_{P₀})^{1/2}) - 1`. -/
theorem propositionA11 (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (μ0 : Measure (Fin p → ℝ))
    [IsProbabilityMeasure μ0]
    (hμ0 : Integrable (fun x => (x - M.postMean) ⬝ᵥ (M.P0 *ᵥ (x - M.postMean))) μ0)
    {γs : Fin p → ℝ} (hmode : ∀ γ, M.margDens γ ≤ M.margDens γs) {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw μ0 k) M.piGamma
      ≤ tvShape (M.rhoHi Cmin ^ k * √(∫ x, (x - M.postMean) ⬝ᵥ (M.P0 *ᵥ (x - M.postMean)) ∂μ0
          + p / (1 - M.rhoHi Cmin) - (γs - M.postMean) ⬝ᵥ (M.P0 *ᵥ (γs - M.postMean)))) := by
  have hR' : M.rhoHi Cmin < 1 := hR
  have hρ1 : 0 < 1 - M.rhoHi Cmin := by linarith
  have hρ0 : 0 ≤ M.rhoHi Cmin := M.rhoG_nonneg Cmin
  have hZ0 := M.piGammaU_ne_zero hLC
  have hZt := M.piGammaU_ne_top hLC hLB hP0 hR
  obtain ⟨hπ, -, hqint⟩ := M.postMoments hE1 hLC hLB hP0 hR
  set m := M.postMean with hm
  have hq0 : ∀ y c : Fin p → ℝ, 0 ≤ (y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)) := fun y c => by
    have h := M.P0_posSemidef.dotProduct_mulVec_nonneg (y - c)
    simpa using h
  have hqc : ∀ c : Fin p → ℝ, Continuous fun y : Fin p → ℝ => (y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)) :=
    fun c => (continuous_id.sub continuous_const).dotProduct
      (continuous_const.matrix_mulVec (continuous_id.sub continuous_const))
  set V := ∫ y, (y - m) ⬝ᵥ (M.P0 *ᵥ (y - m)) ∂M.piGamma with hV
  have hV0 : 0 ≤ V := integral_nonneg fun y => hq0 y m
  -- the bound at the mode: `V + ‖γ⋆ - γ̄‖² ≤ p/(1 - ρ)`
  have hVle : V + (γs - m) ⬝ᵥ (M.P0 *ᵥ (γs - m)) ≤ p / (1 - M.rhoHi Cmin) := by
    have hadm := M.mode_admissible hE1 hLC hLB hP0 hR hmode
    unfold admissible at hadm
    rw [← ofReal_integral_eq_lintegral_ofReal (hqint γs) (ae_of_all _ fun y => hq0 y γs),
      ENNReal.ofReal_le_ofReal_iff (div_nonneg (Nat.cast_nonneg p) hρ1.le)] at hadm
    rw [M.integral_quad_sub hE1 hLC hLB hP0 hR γs] at hadm
    exact hadm
  -- fixed starts
  set B : (Fin p → ℝ) → ℝ := fun x => (x - m) ⬝ᵥ (M.P0 *ᵥ (x - m)) + V with hB
  have hB0 : ∀ x, 0 ≤ B x := fun x => add_nonneg (hq0 x m) hV0
  have hBc : Continuous B := (hqc m).add continuous_const
  have hfix : ∀ x, tv (M.chainLaw (Measure.dirac x) k) M.piGamma
      ≤ tvShape (M.rhoHi Cmin ^ k * √(B x)) := fun x => by
    have hc : ∫⁻ y, ENNReal.ofReal ((y - x) ⬝ᵥ (M.P0 *ᵥ (y - x))) ∂M.piGamma
        ≤ ENNReal.ofReal (B x) := by
      rw [← ofReal_integral_eq_lintegral_ofReal (hqint x) (ae_of_all _ fun y => hq0 y x),
        M.integral_quad_sub hE1 hLC hLB hP0 hR x, add_comm]
    have h := M.theorem3_1_2_bounded_of_le hE1 hE2 hE3 hE4 hLC hLB hP0 hZ0 hZt x x (hB0 x) hc hk
    rwa [sub_self, zero_dotProduct, Real.sqrt_zero, zero_add] at h
  -- mix over the start
  have hK : IsMarkovKernel M.gammaKernel := by
    unfold gammaKernel
    have := M.isMarkovKernel_block2
    have := M.isMarkovKernel_block1 hLC hLB
    infer_instance
  have hKk := isMarkovKernel_kpow M.gammaKernel k
  set g : (Fin p → ℝ) → ℝ := fun x => tvShape (M.rhoHi Cmin ^ k * √(B x)) with hg
  have hgm : Measurable g :=
    measurable_tvShape.comp ((continuous_const.mul hBc.sqrt).measurable)
  have hgint : Integrable g μ0 :=
    (integrable_const (1 : ℝ)).mono' hgm.aestronglyMeasurable (ae_of_all _ fun x => by
      rw [Real.norm_eq_abs, abs_of_nonneg (tvShape_nonneg (by positivity))]
      exact tvShape_le_one _)
  have hL : M.chainLaw μ0 k = kpow M.gammaKernel k ∘ₘ μ0 := iterComp_eq _ _ _
  have hPi : M.piGamma = Kernel.const _ M.piGamma ∘ₘ μ0 := by
    rw [Measure.const_comp, measure_univ, one_smul]
  have hmix := tv_bind_le μ0 (kpow M.gammaKernel k) (Kernel.const _ M.piGamma) hgint
    fun x => by
      rw [Kernel.const_apply, ← iterComp_dirac]
      exact hfix x
  rw [← hL, ← hPi] at hmix
  -- Jensen twice
  have hBint : Integrable B μ0 := hμ0.add (integrable_const V)
  obtain ⟨hsi, hsle⟩ := integral_sqrt_le (μ := μ0) hBc.measurable hB0
    (hBint.lintegral_lt_top).ne
  have hfi : Integrable (fun x => M.rhoHi Cmin ^ k * √(B x)) μ0 := hsi.const_mul _
  have hj := concaveOn_tvShape.le_map_integral (μ := μ0) continuousOn_tvShape isClosed_Ici
    (ae_of_all _ fun x => (mul_nonneg (pow_nonneg hρ0 k) (Real.sqrt_nonneg _) : _)) hfi hgint
  have hBsum : ∫ x, B x ∂μ0 = ∫ x, (x - m) ⬝ᵥ (M.P0 *ᵥ (x - m)) ∂μ0 + V := by
    have hone : μ0.real univ = 1 := by simp
    rw [hB, integral_add hμ0 (integrable_const V), integral_const, hone, one_smul]
  calc tv (M.chainLaw μ0 k) M.piGamma ≤ ∫ x, g x ∂μ0 := hmix
    _ ≤ tvShape (∫ x, M.rhoHi Cmin ^ k * √(B x) ∂μ0) := hj
    _ ≤ tvShape (M.rhoHi Cmin ^ k * √(∫ x, (x - m) ⬝ᵥ (M.P0 *ᵥ (x - m)) ∂μ0
          + p / (1 - M.rhoHi Cmin) - (γs - m) ⬝ᵥ (M.P0 *ᵥ (γs - m)))) := by
        refine tvShape_mono ?_
        rw [integral_const_mul]
        refine mul_le_mul_of_nonneg_left (hsle.trans (Real.sqrt_le_sqrt ?_)) (pow_nonneg hρ0 k)
        rw [hBsum]
        linarith

end Model

end TwoBlockGibbs.LogConcaveGroups
