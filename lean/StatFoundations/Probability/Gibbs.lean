module

public import StatFoundations.Probability.Coupling
public import StatFoundations.Analysis.ConvexGrowth
public import StatFoundations.Analysis.SLCTransform

/-!
# Laws with density `∝ e^{-U}`

Basic facts about `gibbs U = e^{-U} dx / ∫ e^{-U}` for a `K`-strongly convex
`U`, `K ≻ 0`: the normalizer is finite and positive, `gibbs U` is a
probability measure, its density is in `SLC K` and vanishes nowhere, and
`∫ g d(gibbs U) = ∫ g e^{-U} / ∫ e^{-U}`.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory Matrix
open scoped ENNReal

namespace StatFoundations

variable {ι : Type*} [Fintype ι] {K : Matrix ι ι ℝ} {U : (ι → ℝ) → ℝ}

/-- The normalizer `∫ e^{-U}`. -/
noncomputable def gibbsNorm (U : (ι → ℝ) → ℝ) : ℝ≥0∞ :=
  ∫⁻ x, ENNReal.ofReal (Real.exp (-U x))

theorem gibbsDens_eq (U : (ι → ℝ) → ℝ) (x : ι → ℝ) :
    gibbsDens U x = ENNReal.ofReal (Real.exp (-U x)) * (gibbsNorm U)⁻¹ :=
  div_eq_mul_inv _ _

theorem StrongConvexWith.continuous (hU : StrongConvexWith K U) : Continuous U :=
  continuousOn_univ.1 (ConvexOn.continuousOn (f := U) isOpen_univ hU.1)

omit [Fintype ι] in
theorem measurable_exp_neg (hU : Measurable U) :
    Measurable fun x => ENNReal.ofReal (Real.exp (-U x)) := by
  fun_prop

theorem gibbsNorm_ne_zero (hU : Measurable U) : gibbsNorm U ≠ 0 :=
  (lintegral_pos_of_ne_zero (measurable_exp_neg hU)
    fun _ => (ENNReal.ofReal_pos.2 (Real.exp_pos _)).ne').ne'

theorem gibbsNorm_ne_top [DecidableEq ι] (hK : K.PosDef) (hU : StrongConvexWith K U) :
    gibbsNorm U ≠ ⊤ :=
  (hU.lintegral_exp_neg_lt_top hK).ne

theorem measurable_gibbsDens (hU : Measurable U) : Measurable (gibbsDens U) := by
  have h : gibbsDens U = fun x => ENNReal.ofReal (Real.exp (-U x)) * (gibbsNorm U)⁻¹ :=
    funext (gibbsDens_eq U)
  rw [h]
  exact (measurable_exp_neg hU).mul_const _

/-- `∫ g d(gibbs U) = (∫ e^{-U} g) / ∫ e^{-U}`. -/
theorem lintegral_gibbs (hU : Measurable U) {g : (ι → ℝ) → ℝ≥0∞} (hg : Measurable g) :
    ∫⁻ x, g x ∂gibbs U
      = (∫⁻ x, ENNReal.ofReal (Real.exp (-U x)) * g x) * (gibbsNorm U)⁻¹ := by
  have hm : Measurable fun x => ENNReal.ofReal (Real.exp (-U x)) * g x :=
    (measurable_exp_neg hU).mul hg
  rw [gibbs, lintegral_withDensity_eq_lintegral_mul _ (measurable_gibbsDens hU) hg,
    ← lintegral_mul_const _ hm]
  refine lintegral_congr fun x => ?_
  simp only [Pi.mul_apply, gibbsDens_eq]
  ring

theorem lintegral_gibbsDens [DecidableEq ι] (hK : K.PosDef) (hU : StrongConvexWith K U) :
    ∫⁻ x, gibbsDens U x = 1 := by
  simp only [gibbsDens_eq]
  rw [lintegral_mul_const _ (measurable_exp_neg hU.continuous.measurable)]
  exact ENNReal.mul_inv_cancel (gibbsNorm_ne_zero hU.continuous.measurable)
    (gibbsNorm_ne_top hK hU)

theorem isProbabilityMeasure_gibbs [DecidableEq ι] (hK : K.PosDef)
    (hU : StrongConvexWith K U) : IsProbabilityMeasure (gibbs U) :=
  ⟨by rw [gibbs, withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]
      exact lintegral_gibbsDens hK hU⟩

theorem gibbsDens_ne_zero [DecidableEq ι] (hK : K.PosDef) (hU : StrongConvexWith K U)
    (x : ι → ℝ) : gibbsDens U x ≠ 0 := by
  rw [gibbsDens_eq]
  exact mul_ne_zero (ENNReal.ofReal_pos.2 (Real.exp_pos _)).ne'
    (ENNReal.inv_ne_zero.2 (gibbsNorm_ne_top hK hU))

/-- The density of `gibbs U` is `K`-strongly log-concave. -/
theorem slc_gibbsDens (hU : StrongConvexWith K U) : SLC K (gibbsDens U) := by
  have h := (slc_of_strongConvexWith hU).const_mul (c := (gibbsNorm U)⁻¹)
    (ENNReal.inv_ne_top.2 (gibbsNorm_ne_zero hU.continuous.measurable))
  have e : gibbsDens U = fun x => (gibbsNorm U)⁻¹ * ENNReal.ofReal (Real.exp (-U x)) :=
    funext fun x => by rw [gibbsDens_eq, mul_comm]
  rw [e]
  exact h

end StatFoundations
