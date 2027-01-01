module

public import StatFoundations.Probability.TotalVariation.Basic
public import Statlib.Divergence.TotalVariation
public import Statlib.Divergence.FDiv.CompProd

/-!
# Bridge to Statlib (smoke test)

Checks that Statlib builds against our Mathlib pin, and transfers three of
its results to `tv = tvDist / 2` (`TotalVariation/Basic.lean`):

* `tv_comp_le`: data processing for a **Markov kernel**
  (Statlib `tvDist_comp_le`). Core 28-S02's G1.
* `tv_map_le'`: data processing for a measurable map
  (Statlib `tvDist_map_le`); the same statement as our `tv_map_le`.
* `tv_compProd_left`: a **common Markov kernel** does not change TV,
  `TV(P ⊗ κ, Q ⊗ κ) = TV(P, Q)` (Statlib `fDiv_compProd_left` with
  `fDiv_tvDivFun`). Core 28-S02's G2, and a kernel form of our F4.

Not imported by `StatFoundations.lean`, so a failure here does not affect
the main build. Build it on its own with
`lake build StatFoundations.Probability.TotalVariation.StatlibBridge`.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory

namespace StatFoundations

variable {Ω Ω' : Type*} [MeasurableSpace Ω] [MeasurableSpace Ω']

/-- **Data processing for Markov kernels** (from Statlib). -/
theorem tv_comp_le (P Q : Measure Ω) [IsProbabilityMeasure P] [IsProbabilityMeasure Q]
    (κ : Kernel Ω Ω') [IsMarkovKernel κ] : tv (κ ∘ₘ P) (κ ∘ₘ Q) ≤ tv P Q := by
  rw [tv_eq_half_tvDist, tv_eq_half_tvDist]
  have := tvDist_comp_le P Q κ
  linarith

/-- **Data processing for measurable maps** (from Statlib). -/
theorem tv_map_le' (P Q : Measure Ω) [IsProbabilityMeasure P] [IsProbabilityMeasure Q]
    {f : Ω → Ω'} (hf : Measurable f) : tv (P.map f) (Q.map f) ≤ tv P Q := by
  rw [tv_eq_half_tvDist, tv_eq_half_tvDist]
  have := tvDist_map_le P Q hf
  linarith

/-- **A common Markov kernel does not change TV** (from Statlib):
`TV(P ⊗ₘ κ, Q ⊗ₘ κ) = TV(P, Q)`. -/
theorem tv_compProd_left (P Q : Measure Ω) [IsProbabilityMeasure P] [IsProbabilityMeasure Q]
    (κ : Kernel Ω Ω') [IsMarkovKernel κ] : tv (P ⊗ₘ κ) (Q ⊗ₘ κ) = tv P Q := by
  have h : etvDist (P ⊗ₘ κ) (Q ⊗ₘ κ) = etvDist P Q := by
    rw [← fDiv_tvDivFun, ← fDiv_tvDivFun, fDiv_compProd_left]
  have h' := congrArg ENNReal.toReal h
  rw [← ofReal_tvDist, ← ofReal_tvDist, ENNReal.toReal_ofReal tvDist_nonneg,
    ENNReal.toReal_ofReal tvDist_nonneg] at h'
  rw [tv_eq_half_tvDist, tv_eq_half_tvDist, h']

end StatFoundations
