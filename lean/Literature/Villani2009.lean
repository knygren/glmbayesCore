module

public import StatFoundations.Probability.Coupling
public import StatFoundations.Probability.OptimalCoupling
public import StatFoundations.Probability.OptimalCouplingSelection
public import Mathlib.Probability.Kernel.Defs
public import Mathlib.Topology.MetricSpace.Polish
public import Mathlib.Topology.Semicontinuity.Defs

/-!
# Villani (2009): existence and measurable selection of optimal couplings

C. Villani (2009). *Optimal Transport: Old and New*. Grundlehren der
mathematischen Wissenschaften 338. Springer. doi:10.1007/978-3-540-71050-9.

* **Theorem 4.1 (existence of an optimal coupling).** On Polish spaces, for a
  lower semicontinuous cost bounded below, an optimal coupling of two
  probability measures exists. (Core 29's E3.)
* **Corollary 5.22 (measurable selection of optimal plans).** On Polish
  spaces, for a continuous cost bounded below and a measurable family
  `ω ↦ (μ_ω, ν_ω)` of pairs of probability measures, an optimal coupling
  `π_ω` can be chosen measurably in `ω`. (Core 29's E4.)

**As stated here.** One space `X` for both marginals; costs `ℝ≥0∞`-valued
(so bounded below), finite-valued in Corollary 5.22. A measurable family of
probability measures is a Markov kernel (Mathlib's σ-algebra on measures,
which on a Polish space is the Borel σ-algebra of the weak topology used by
Villani); a measurable choice of couplings is a kernel into `X × X`.

**Status:** Theorem 4.1 proved (`theorem41`, from Prokhorov's theorem and
the portmanteau theorem in Mathlib; `StatFoundations/Probability/OptimalCoupling.lean`).
Corollary 5.22 proved (`corollary522`, from a Kuratowski–Ryll-Nardzewski
selection theorem for compact values and the identification of the Giry and Borel
σ-algebras on probability measures; `StatFoundations/Probability/OptimalCouplingSelection.lean`).

**Used in:** Core 29, Lemma A.4(iii), hence Theorem 3.1(1) for general `Aᵢ`.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory StatFoundations
open scoped ENNReal

namespace Literature.Villani2009

/-- **Villani (2009), Theorem 4.1.** Optimal couplings exist. -/
def Theorem41 : Prop :=
  ∀ (X : Type) [TopologicalSpace X] [PolishSpace X] [MeasurableSpace X] [BorelSpace X]
    (c : X → X → ℝ≥0∞), LowerSemicontinuous (fun z : X × X => c z.1 z.2) →
    ∀ (μ ν : Measure X) [IsProbabilityMeasure μ] [IsProbabilityMeasure ν],
      ∃ π : Measure (X × X), IsCoupling π μ ν ∧ ∫⁻ z, c z.1 z.2 ∂π = optCost c μ ν

/-- **Theorem 4.1 holds** (`StatFoundations.exists_optimal_coupling`). -/
theorem theorem41 : Theorem41 := by
  intro X _ _ _ _ c hc μ ν _ _
  exact StatFoundations.exists_optimal_coupling c hc μ ν

/-- **Villani (2009), Corollary 5.22.** Optimal couplings can be chosen
measurably. -/
def Corollary522 : Prop :=
  ∀ (X : Type) [TopologicalSpace X] [PolishSpace X] [MeasurableSpace X] [BorelSpace X]
    (c : X → X → ℝ≥0∞), Continuous (fun z : X × X => c z.1 z.2) → (∀ x y, c x y ≠ ⊤) →
    ∀ (Ω : Type) [MeasurableSpace Ω] (κ₁ κ₂ : Kernel Ω X) [IsMarkovKernel κ₁]
      [IsMarkovKernel κ₂],
      ∃ η : Kernel Ω (X × X), ∀ ω,
        IsCoupling (η ω) (κ₁ ω) (κ₂ ω) ∧ ∫⁻ z, c z.1 z.2 ∂η ω = optCost c (κ₁ ω) (κ₂ ω)

/-- **Corollary 5.22 holds** (`StatFoundations.exists_measurable_optimal_coupling`). -/
theorem corollary522 : Corollary522 := by
  intro X _ _ _ _ c hc _ Ω _ κ₁ κ₂ _ _
  exact StatFoundations.exists_measurable_optimal_coupling c hc.lowerSemicontinuous Ω κ₁ κ₂

end Literature.Villani2009
