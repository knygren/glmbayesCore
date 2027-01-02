module

public import TwoBlockGibbs.LogConcaveGroups.CoupledKernel
public import StatFoundations.Probability.Gaussian.Smoothing
public import StatFoundations.Probability.TotalVariation.Mixture

/-!
# Lemma A.9: Gaussian smoothing by block 2

`block2_apply`: `block2 β = mean₂(β) + N(0, P₀⁻¹)`. `lemma_A9`:
`TV(block2 β, block2 β') ≤ ‖mean₂β - mean₂β'‖_{P₀}/√(2π)`. The convexity half
of Lemma A.9 is `StatFoundations.tv_bind_le`.

Nothing is assumed.
-/

@[expose] public section

open Real Matrix MeasureTheory ProbabilityTheory StatFoundations

namespace TwoBlockGibbs.LogConcaveGroups

namespace Model

variable {J p q : ℕ} (M : Model J p q)

theorem block2_apply (β : Fin J → Fin q → ℝ) :
    M.block2 β = M.noise2.map fun z => M.mean2 β + z := by
  have hg : Measurable fun x : (Fin J → Fin q → ℝ) × (Fin p → ℝ) => M.mean2 x.1 + x.2 :=
    (M.measurable_mean2.comp measurable_fst).add measurable_snd
  rw [block2, Kernel.map_apply _ hg, Kernel.prod_apply, Kernel.id_apply, Kernel.const_apply,
    Measure.dirac_prod, Measure.map_map hg measurable_prodMk_left]
  rfl

/-- **Lemma A.9, exact shape.**
`TV(block2 β, block2 β') ≤ 2Φ(½‖mean₂β - mean₂β'‖_{P₀}) - 1`. -/
theorem lemma_A9_shape (hP0 : M.P0.PosDef) (β β' : Fin J → Fin q → ℝ) :
    tv (M.block2 β) (M.block2 β')
      ≤ tvShape √((M.mean2 β - M.mean2 β') ⬝ᵥ (M.P0 *ᵥ (M.mean2 β - M.mean2 β'))) := by
  have h := tv_gaussian_translate_le_shape hP0.inv (M.mean2 β) (M.mean2 β')
  rw [Matrix.nonsing_inv_nonsing_inv _ ((Matrix.isUnit_iff_isUnit_det _).1 hP0.isUnit)] at h
  rw [M.block2_apply, M.block2_apply]
  unfold noise2
  exact h

/-- **Lemma A.9 (Gaussian smoothing).**
`TV(block2 β, block2 β') ≤ ‖mean₂β - mean₂β'‖_{P₀}/√(2π)`. -/
theorem lemma_A9 (hP0 : M.P0.PosDef) (β β' : Fin J → Fin q → ℝ) :
    tv (M.block2 β) (M.block2 β')
      ≤ √((M.mean2 β - M.mean2 β') ⬝ᵥ (M.P0 *ᵥ (M.mean2 β - M.mean2 β'))) / √(2 * π) := by
  have h := tv_gaussian_translate_le hP0.inv (M.mean2 β) (M.mean2 β')
  rw [Matrix.nonsing_inv_nonsing_inv _ ((Matrix.isUnit_iff_isUnit_det _).1 hP0.isUnit)] at h
  rw [M.block2_apply, M.block2_apply]
  unfold noise2
  exact h

end Model

end TwoBlockGibbs.LogConcaveGroups
