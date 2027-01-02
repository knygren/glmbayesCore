module

public import StatFoundations.Probability.Coupling
public import Mathlib.Probability.Kernel.Composition.MeasureCompProd
public import Mathlib.MeasureTheory.Function.LpSpace.Basic
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.MeasureTheory.Integral.Bochner.Basic
public import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
# The `L²` rate of a Markov kernel and the `K`-distance

* `distK K x y = ‖x - y‖_K` (as `ℝ≥0∞`); `optCost (distK K)` is `W_{1,K}`.
* `l2Rate m ν` (**Core 29, Definition 2.5**): the supremum of
  `‖mf‖_{L²(ν)}/‖f‖_{L²(ν)}` over `f ∈ L²(ν)` with `E_ν f = 0`, `f ≠ 0`, where
  `(mf)(x) = ∫ f dm(x)`. For a reversible kernel this is the spectral radius on
  `L²₀(ν)`.
* `l2Rate_le`: a bound `‖mf‖² ≤ ρ²‖f‖²` on `L²₀(ν)` gives `l2Rate m ν ≤ ρ`.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory Matrix Real
open scoped ENNReal

namespace StatFoundations

/-- `‖x - y‖_K`; `optCost (distK K)` is `W_{1,K}`. -/
noncomputable def distK {ι : Type*} [Fintype ι] (K : Matrix ι ι ℝ) (x y : ι → ℝ) : ℝ≥0∞ :=
  ENNReal.ofReal √((x - y) ⬝ᵥ (K *ᵥ (x - y)))

variable {X : Type*} [MeasurableSpace X]

/-- **The `L²` rate (Core 29, Definition 2.5).** -/
noncomputable def l2Rate (m : Kernel X X) (ν : Measure X) : ℝ :=
  sSup {r | ∃ f : X → ℝ, MemLp f 2 ν ∧ ∫ x, f x ∂ν = 0 ∧ 0 < ∫ x, f x ^ 2 ∂ν ∧
    r = √(∫ x, (∫ y, f y ∂m x) ^ 2 ∂ν) / √(∫ x, f x ^ 2 ∂ν)}

theorem l2Rate_le {m : Kernel X X} {ν : Measure X} {ρ : ℝ} (hρ : 0 ≤ ρ)
    (h : ∀ f : X → ℝ, MemLp f 2 ν → ∫ x, f x ∂ν = 0 →
      ∫ x, (∫ y, f y ∂m x) ^ 2 ∂ν ≤ ρ ^ 2 * ∫ x, f x ^ 2 ∂ν) : l2Rate m ν ≤ ρ := by
  refine Real.sSup_le ?_ hρ
  rintro r ⟨f, hf, hf0, hpos, rfl⟩
  rw [div_le_iff₀ (Real.sqrt_pos.2 hpos)]
  calc √(∫ x, (∫ y, f y ∂m x) ^ 2 ∂ν) ≤ √(ρ ^ 2 * ∫ x, f x ^ 2 ∂ν) :=
        Real.sqrt_le_sqrt (h f hf hf0)
    _ = ρ * √(∫ x, f x ^ 2 ∂ν) := by
        rw [Real.sqrt_mul (sq_nonneg ρ), Real.sqrt_sq hρ]

end StatFoundations
