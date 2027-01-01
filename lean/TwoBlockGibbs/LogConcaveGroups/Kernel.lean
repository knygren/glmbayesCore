module

public import TwoBlockGibbs.LogConcaveGroups.Defs
public import Mathlib.Analysis.Convex.Continuous
public import Mathlib.Probability.Distributions.Gaussian.Multivariate
public import Mathlib.Probability.Kernel.WithDensity
public import Mathlib.Probability.Kernel.Composition.Comp
public import Mathlib.Probability.Kernel.Composition.Prod
public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic

/-!
# Core 29, Section 2.3: the two block updates and the γ-chain

Definitions (round 1b), for the model of `Defs.lean` (the true sampler; the
ridge sampler is the same with `ℓᵢ` replaced by `ℓᵢ^ω`).

* **Block 1.** Given `γ`, the `βᵢ` are independent with densities
  `fᵢ(βᵢ | γ) ∝ e^{ℓᵢ(βᵢ)} φ_q(βᵢ; Hᵢγ, Ψᵢ)`. `condDensU` is the
  unnormalized density `e^{ℓᵢ(b) - ½(b - Hᵢγ)ᵀΨᵢ⁻¹(b - Hᵢγ)}`, `condNorm` its
  integral, and `block1` the kernel `γ ↦ Πᵢ fᵢ(· | γ)` with density
  `Πᵢ condDensU i γ (βᵢ) / condNorm i γ`.
* **Block 2.** Given `β`, `γ' ~ N(P₀⁻¹(Λμ_γ + Σᵢ Aᵢᵀβᵢ), P₀⁻¹)` (`block2`):
  the mean `mean2 β` plus independent noise `N(0, P₀⁻¹)` (`noise2`), built
  as the image of `Kernel.id ×ₖ Kernel.const noise2`, so it is measurable
  by construction (as `StatFoundations.affineGaussKernel`).
* **The γ-chain** `K = block2 ∘ₖ block1` (`gammaKernel`): one iteration from
  `γ` to `γ'`. Core 29's `K^ω` is `gammaKernel` of the ridge-modified model.

`continuous_ell`: under Assumption LC each `ℓᵢ` is continuous (a finite
concave function on `ℝ^q`), so the densities are measurable.
-/

@[expose] public section

open Matrix MeasureTheory ProbabilityTheory
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

namespace Model

variable {J p q : ℕ} (M : Model J p q)

/-! ### Block 1 -/

/-- The unnormalized block-1 density of group `i` at `b` given `γ`:
`e^{ℓᵢ(b) - ½(b - Hᵢγ)ᵀΨᵢ⁻¹(b - Hᵢγ)}`. -/
noncomputable def condDensU (i : Fin J) (γ : Fin p → ℝ) (b : Fin q → ℝ) : ℝ≥0∞ :=
  ENNReal.ofReal (Real.exp (M.ell i b
    - 1 / 2 * ((b - M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (b - M.H i *ᵥ γ)))))

/-- The normalizing constant `∫ e^{ℓᵢ} φ(·; Hᵢγ, Ψᵢ)`, up to the Gaussian's
constant. -/
noncomputable def condNorm (i : Fin J) (γ : Fin p → ℝ) : ℝ≥0∞ := ∫⁻ b, M.condDensU i γ b

/-- The block-1 density of all groups given `γ`: `Πᵢ fᵢ(βᵢ | γ)`. -/
noncomputable def block1Dens (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) : ℝ≥0∞ :=
  ∏ i, M.condDensU i γ (β i) / M.condNorm i γ

/-- **Block 1**: `γ ↦ Πᵢ fᵢ(· | γ)`. -/
noncomputable def block1 : Kernel (Fin p → ℝ) (Fin J → Fin q → ℝ) :=
  (Kernel.const (Fin p → ℝ) volume).withDensity M.block1Dens

/-! ### Block 2 -/

/-- The block-2 mean `P₀⁻¹(Λμ_γ + Σᵢ Aᵢᵀβᵢ)`. -/
noncomputable def mean2 (β : Fin J → Fin q → ℝ) : Fin p → ℝ :=
  M.P0⁻¹ *ᵥ (M.Lam *ᵥ M.muGamma + ∑ i, (M.A i)ᵀ *ᵥ β i)

/-- The block-2 noise `N(0, P₀⁻¹)`, on `ℝᵖ`. -/
noncomputable def noise2 : Measure (Fin p → ℝ) :=
  (multivariateGaussian (0 : EuclideanSpace ℝ (Fin p)) M.P0⁻¹).map WithLp.ofLp

/-- **Block 2**: `β ↦ N(mean2 β, P₀⁻¹)`. -/
noncomputable def block2 : Kernel (Fin J → Fin q → ℝ) (Fin p → ℝ) :=
  (Kernel.id ×ₖ Kernel.const _ M.noise2).map fun x => M.mean2 x.1 + x.2

/-! ### The γ-chain -/

/-- **The γ-chain (Section 2.3)**: one iteration, block 1 then block 2. -/
noncomputable def gammaKernel : Kernel (Fin p → ℝ) (Fin p → ℝ) := M.block2 ∘ₖ M.block1

/-! ### Measurability -/

/-- Under Assumption LC each `ℓᵢ` is continuous. -/
theorem continuous_ell (hLC : M.LC) (i : Fin J) : Continuous (M.ell i) :=
  continuousOn_univ.1 ((hLC i).continuousOn isOpen_univ)

theorem measurable_condDensU (hLC : M.LC) (i : Fin J) :
    Measurable fun x : (Fin p → ℝ) × (Fin q → ℝ) => M.condDensU i x.1 x.2 := by
  have h := M.continuous_ell hLC i
  unfold condDensU
  fun_prop

theorem measurable_condNorm (hLC : M.LC) (i : Fin J) : Measurable (M.condNorm i) :=
  (M.measurable_condDensU hLC i).lintegral_prod_right'

theorem measurable_block1Dens (hLC : M.LC) :
    Measurable (Function.uncurry M.block1Dens) := by
  unfold block1Dens
  refine Finset.measurable_prod _ fun i _ => ?_
  exact ((M.measurable_condDensU hLC i).comp
      (measurable_fst.prodMk ((measurable_pi_apply i).comp measurable_snd))).div
    ((M.measurable_condNorm hLC i).comp measurable_fst)

theorem measurable_mean2 : Measurable M.mean2 := by
  unfold mean2
  fun_prop

end Model

end TwoBlockGibbs.LogConcaveGroups
