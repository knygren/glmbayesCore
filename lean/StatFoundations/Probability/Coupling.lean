module

public import StatFoundations.Analysis.LogConcave
public import Mathlib.MeasureTheory.Measure.Prod
public import Mathlib.MeasureTheory.Measure.WithDensity
public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic

/-!
# Couplings and optimal transport cost

Definitions for Core 29's Definitions 2.3–2.4 and Lemma A.4, which Mathlib
does not have.

* `IsCoupling π μ ν`: `π` on `X × X` has marginals `μ` and `ν`.
* `optCost c μ ν = inf_π ∫ c dπ` over couplings: with
  `c = costK K`, `c(x, y) = ‖x - y‖²_K`, this is `W_{2,K}(μ, ν)²`.
* `gibbs U`: the probability law with density `∝ e^{-U}` on `ℝ^ι`.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory Matrix
open scoped ENNReal

namespace StatFoundations

section General

variable {X : Type*} [MeasurableSpace X]

/-- **Coupling (Core 29, Definition 2.4(1)).** `π` has marginals `μ` and `ν`. -/
def IsCoupling (π : Measure (X × X)) (μ ν : Measure X) : Prop :=
  π.map Prod.fst = μ ∧ π.map Prod.snd = ν

/-- **The optimal transport cost** `inf{∫ c dπ : π a coupling of μ and ν}`. -/
noncomputable def optCost (c : X → X → ℝ≥0∞) (μ ν : Measure X) : ℝ≥0∞ :=
  ⨅ (π : Measure (X × X)) (_ : IsCoupling π μ ν), ∫⁻ z, c z.1 z.2 ∂π

theorem optCost_le {c : X → X → ℝ≥0∞} {μ ν : Measure X} {π : Measure (X × X)}
    (h : IsCoupling π μ ν) : optCost c μ ν ≤ ∫⁻ z, c z.1 z.2 ∂π :=
  iInf₂_le π h

end General

section Euclidean

variable {ι : Type*} [Fintype ι]

/-- The squared `K`-distance `‖x - y‖²_K`; `optCost (costK K)` is `W_{2,K}²`. -/
noncomputable def costK (K : Matrix ι ι ℝ) (x y : ι → ℝ) : ℝ≥0∞ :=
  ENNReal.ofReal ((x - y) ⬝ᵥ (K *ᵥ (x - y)))

/-- The normalized density `e^{-U} / ∫ e^{-U}`. -/
noncomputable def gibbsDens (U : (ι → ℝ) → ℝ) (x : ι → ℝ) : ℝ≥0∞ :=
  ENNReal.ofReal (Real.exp (-U x)) / ∫⁻ y, ENNReal.ofReal (Real.exp (-U y))

/-- The probability law with density `∝ e^{-U}`. -/
noncomputable def gibbs (U : (ι → ℝ) → ℝ) : Measure (ι → ℝ) :=
  volume.withDensity (gibbsDens U)

end Euclidean

end StatFoundations
