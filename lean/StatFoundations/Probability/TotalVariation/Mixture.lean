module

public import StatFoundations.Probability.TotalVariation.Basic

/-!
# Convexity of total variation over mixtures

**`tv_bind_le`.** For Markov kernels `P, Q` and a probability `λ`, if
`TV(P_z, Q_z) ≤ g(z)` with `g` integrable, then
`TV(∫P_z λ(dz), ∫Q_z λ(dz)) ≤ ∫ g dλ`. The second part of Core 29's
Lemma A.9. Stated with a bound `g` so that no measurability of
`z ↦ TV(P_z, Q_z)` is needed.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory Set
open scoped ENNReal

namespace StatFoundations

variable {Z Ω : Type*} [MeasurableSpace Z] [MeasurableSpace Ω]

lemma bind_real_eq (lam : Measure Z) (R : Kernel Z Ω) [IsMarkovKernel R] {A : Set Ω}
    (hA : MeasurableSet A) : (R ∘ₘ lam).real A = ∫ z, (R z).real A ∂lam := by
  rw [measureReal_def, Measure.bind_apply hA R.measurable.aemeasurable,
    ← integral_toReal (R.measurable_coe hA).aemeasurable
      (ae_of_all _ fun z => measure_lt_top _ _)]
  rfl

lemma integrable_kernel_real (lam : Measure Z) [IsProbabilityMeasure lam] (R : Kernel Z Ω)
    [IsMarkovKernel R] {A : Set Ω} (hA : MeasurableSet A) :
    Integrable (fun z => (R z).real A) lam := by
  refine integrable_toReal_of_lintegral_ne_top (R.measurable_coe hA).aemeasurable ?_
  rw [← Measure.bind_apply hA R.measurable.aemeasurable]
  exact measure_ne_top _ _

/-- **TV is convex over mixtures** (Core 29, Lemma A.9, second part). -/
theorem tv_bind_le (lam : Measure Z) [IsProbabilityMeasure lam] (P Q : Kernel Z Ω)
    [IsMarkovKernel P] [IsMarkovKernel Q] {g : Z → ℝ} (hg : Integrable g lam)
    (h : ∀ z, tv (P z) (Q z) ≤ g z) : tv (P ∘ₘ lam) (Q ∘ₘ lam) ≤ ∫ z, g z ∂lam := by
  refine tv_le_of_forall fun A hA => ?_
  have hP := integrable_kernel_real lam P hA
  have hQ := integrable_kernel_real lam Q hA
  rw [bind_real_eq lam P hA, bind_real_eq lam Q hA, ← integral_sub hP hQ]
  refine (abs_integral_le_integral_abs).trans (integral_mono (hP.sub hQ).abs hg fun z => ?_)
  exact (abs_sub_le_tv (P z) (Q z) hA).trans (h z)

end StatFoundations
