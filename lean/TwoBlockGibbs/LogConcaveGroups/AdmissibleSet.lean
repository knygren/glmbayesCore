module

public import TwoBlockGibbs.LogConcaveGroups.MarginalPosterior

/-!
# Lemma A.8 at the mode; Theorem 3.1(2) and Corollary 4.1(2) without extra hypotheses

* `piGamma_eq`: `π_γ = e^{-W} dγ` with `W` from Lemma A.7(2).
* `mode_admissible` (Lemma A.8 at `γ⋆`): a mode `γ⋆` of `π_γ` is admissible
  (Definition 2.14): `E_π‖γ̃ - γ⋆‖²_{P₀} ≤ p/(1 - ρ_hi)`, by Lemma A.2(ii) for
  the `(1 - ρ_hi)P₀`-strongly convex `W`.
* `theorem3_1_2`, `corollary4_1_2`: the bounds of round 5c with the
  normalizability of `π_γ` now proved (`piGammaU_ne_zero`, `piGammaU_ne_top`);
  `corollary4_1_2_mode`: started at a mode,
  `TV(L(γ⁽ᵏ⁾), π_γ) ≤ ρ_hi^k √(p/(2π(1 - ρ_hi)))`.

Uses E1–E4 as hypotheses.
-/

@[expose] public section

open Real Matrix MeasureTheory ProbabilityTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

namespace Model

variable {J p q : ℕ} (M : Model J p q) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}

/-- `π_γ = e^{-W} dγ` for the potential `W` of Lemma A.7(2). -/
theorem piGamma_eq (hLC : M.LC) (W : (Fin p → ℝ) → ℝ)
    (hW : ∀ γ, M.margDens γ * (M.piGammaU univ)⁻¹ = ENNReal.ofReal (Real.exp (-W γ))) :
    M.piGamma = volume.withDensity fun γ => ENNReal.ofReal (Real.exp (-W γ)) := by
  have e : (fun γ => ENNReal.ofReal (Real.exp (-W γ))) = (M.piGammaU univ)⁻¹ • M.margDens := by
    funext γ
    rw [← hW γ, Pi.smul_apply, smul_eq_mul, mul_comm]
  rw [e, piGamma, piGammaU, withDensity_smul _ (M.measurable_margDens hLC)]

/-- **Lemma A.8 at the mode.** Under LC, LB, `P₀ ≻ 0` and Condition R, with E1,
every mode `γ⋆` of `π_γ` (a maximizer of its density) is admissible. -/
theorem mode_admissible (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) {γs : Fin p → ℝ}
    (hmode : ∀ γ, M.margDens γ ≤ M.margDens γs) : M.admissible Cmin γs := by
  obtain ⟨W, -, hW, hWf⟩ := M.lemma_A7_2 hE1 hLC hLB hP0 hR
  have hR' : M.rhoHi Cmin < 1 := hR
  have hρ1 : 0 < 1 - M.rhoHi Cmin := by linarith
  have hK : ((1 - M.rhoHi Cmin) • M.P0).PosDef := hP0.smul hρ1
  have hZ0 := M.piGammaU_ne_zero hLC
  have hZt := M.piGammaU_ne_top hLC hLB hP0 hR
  -- `γ⋆` minimizes `W`
  have hmin : ∀ γ, W γs ≤ W γ := by
    intro γ
    have h : M.margDens γ * (M.piGammaU univ)⁻¹ ≤ M.margDens γs * (M.piGammaU univ)⁻¹ := by
      gcongr
      exact hmode γ
    rw [hWf, hWf, ENNReal.ofReal_le_ofReal_iff (Real.exp_pos _).le, Real.exp_le_exp] at h
    linarith
  have hWc : Continuous W := hW.continuous
  -- `∫ e^{-W} = 1`
  have h1 : ∫⁻ γ, ENNReal.ofReal (Real.exp (-W γ)) = 1 := by
    have hZ' : ∫⁻ γ, M.margDens γ = M.piGammaU univ := by
      rw [piGammaU, withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]
    simp_rw [← hWf]
    rw [lintegral_mul_const _ (M.measurable_margDens hLC), hZ']
    exact ENNReal.mul_inv_cancel hZ0 hZt
  have hA2 := lemma_A2_ii hK hW hmin
  rw [h1, mul_one, Fintype.card_fin] at hA2
  -- rescale from `(1 - ρ)P₀` to `P₀`
  have hq : Continuous fun y : Fin p → ℝ => (y - γs) ⬝ᵥ (M.P0 *ᵥ (y - γs)) :=
    (continuous_id.sub continuous_const).dotProduct
      (continuous_const.matrix_mulVec (continuous_id.sub continuous_const))
  have hqm : Measurable fun y : Fin p → ℝ => ENNReal.ofReal ((y - γs) ⬝ᵥ (M.P0 *ᵥ (y - γs))) :=
    ENNReal.measurable_ofReal.comp hq.measurable
  unfold admissible
  rw [M.piGamma_eq hLC W hWf, lintegral_withDensity_eq_lintegral_mul _
    (measurable_exp_neg hWc.measurable) hqm]
  have e : ∀ y : Fin p → ℝ, ENNReal.ofReal (Real.exp (-W y))
        * ENNReal.ofReal ((y - γs) ⬝ᵥ (M.P0 *ᵥ (y - γs)))
      = ENNReal.ofReal ((1 - M.rhoHi Cmin)⁻¹) * ENNReal.ofReal
          ((y - γs) ⬝ᵥ (((1 - M.rhoHi Cmin) • M.P0) *ᵥ (y - γs)) * Real.exp (-W y)) := by
    intro y
    rw [← ENNReal.ofReal_mul (inv_nonneg.2 hρ1.le), smul_mulVec, dotProduct_smul,
      smul_eq_mul, ← ENNReal.ofReal_mul (Real.exp_pos _).le]
    congr 1
    rw [mul_assoc (1 - M.rhoHi Cmin), inv_mul_cancel_left₀ hρ1.ne', mul_comm]
  have hm2 : Measurable fun y : Fin p → ℝ => ENNReal.ofReal
      ((y - γs) ⬝ᵥ (((1 - M.rhoHi Cmin) • M.P0) *ᵥ (y - γs)) * Real.exp (-W y)) := by
    fun_prop
  refine (lintegral_congr e).trans_le ?_
  rw [lintegral_const_mul _ hm2]
  calc ENNReal.ofReal ((1 - M.rhoHi Cmin)⁻¹) * ∫⁻ y, ENNReal.ofReal
          ((y - γs) ⬝ᵥ (((1 - M.rhoHi Cmin) • M.P0) *ᵥ (y - γs)) * Real.exp (-W y))
      ≤ ENNReal.ofReal ((1 - M.rhoHi Cmin)⁻¹) * p := by gcongr
    _ = ENNReal.ofReal (p / (1 - M.rhoHi Cmin)) := by
        rw [div_eq_mul_inv, mul_comm (p : ℝ), ENNReal.ofReal_mul (inv_nonneg.2 hρ1.le),
          ENNReal.ofReal_natCast]

/-- **Core 29, Theorem 3.1(2).** Under LC, LB, `P₀ ≻ 0` and Condition R, with
E1–E4: for every start `γ⁽⁰⁾`, every `k ≥ 1` and every admissible `c`
(Definition 2.14),
`TV(L(γ⁽ᵏ⁾), π_γ) ≤ ρ_hi^k/√(2π) · (‖γ⁽⁰⁾ - c‖_{P₀} + √(p/(1 - ρ_hi)))`. -/
theorem theorem3_1_2 (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (γ0 c : Fin p → ℝ) (hc : M.admissible Cmin c)
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma
      ≤ M.rhoHi Cmin ^ k / √(2 * π)
        * (√((γ0 - c) ⬝ᵥ (M.P0 *ᵥ (γ0 - c))) + √(p / (1 - M.rhoHi Cmin))) :=
  M.theorem3_1_2_of_normalizable hE1 hE2 hE3 hE4 hLC hLB hP0 hR (M.piGammaU_ne_zero hLC)
    (M.piGammaU_ne_top hLC hLB hP0 hR) γ0 c hc hk

/-- **Core 29, Corollary 4.1(2).** From an admissible start,
`TV(L(γ⁽ᵏ⁾), π_γ) ≤ ρ_hi^k √(p/(2π(1 - ρ_hi)))` for `k ≥ 1`. -/
theorem corollary4_1_2 (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (γ0 : Fin p → ℝ) (hγ0 : M.admissible Cmin γ0)
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma
      ≤ M.rhoHi Cmin ^ k * √(p / (2 * π * (1 - M.rhoHi Cmin))) :=
  M.corollary4_1_2_of_normalizable hE1 hE2 hE3 hE4 hLC hLB hP0 hR (M.piGammaU_ne_zero hLC)
    (M.piGammaU_ne_top hLC hLB hP0 hR) γ0 hγ0 hk

/-- **Corollary 4.1(2) at the posterior mode.** Started at a mode `γ⋆` of `π_γ`,
`TV(L(γ⁽ᵏ⁾), π_γ) ≤ ρ_hi^k √(p/(2π(1 - ρ_hi)))` for `k ≥ 1`. -/
theorem corollary4_1_2_mode (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) {γs : Fin p → ℝ}
    (hmode : ∀ γ, M.margDens γ ≤ M.margDens γs) {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γs) k) M.piGamma
      ≤ M.rhoHi Cmin ^ k * √(p / (2 * π * (1 - M.rhoHi Cmin))) :=
  M.corollary4_1_2 hE1 hE2 hE3 hE4 hLC hLB hP0 hR γs
    (M.mode_admissible hE1 hLC hLB hP0 hR hmode) hk

end Model

end TwoBlockGibbs.LogConcaveGroups
