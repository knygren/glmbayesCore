module

public import StatFoundations.SpecialFunctions.ErfN

/-!
# Core 27, Layer 0: definitions

Definitions of Core 27 (Nygren 2020) used by the Layer 1 results. The
multivariate normal law and the Gibbs kernels (Definitions 4–6) are added
with Layers 3–4, once the representation of `N(μ, Σ)` is decided
(`PLAN.md` §3).

Numbering follows `vignettes/Core-27.Rmd`.
-/

@[expose] public section

open Real MeasureTheory Set

open StatFoundations

namespace TwoBlockGibbs.GaussianTarget

-- Definition 1 (the generalized error function `erfN`) and the constants
-- `erfMax`, `erfConst` of Remark 2 are in
-- `StatFoundations/SpecialFunctions/ErfN.lean`.

/-- The term `dᵢ` of **Lemma 2**, as a function of the dimension
`m = n + 1 - i` and the ratio `r = rᵢ`:
`erf_m(√(r/(r-1) · m ln r / 2)) - erf_m(√(1/(r-1) · m ln r / 2))` for
`r > 1`, and `0` otherwise. -/
noncomputable def dTerm (m : ℕ) (r : ℝ) : ℝ :=
  if 1 < r then
    erfN m (√(r / (r - 1) * ((m : ℝ) * log r / 2)))
      - erfN m (√(1 / (r - 1) * ((m : ℝ) * log r / 2)))
  else 0

-- Definition 2 (total variation) is `StatFoundations.tv`
-- (`StatFoundations/Probability/TotalVariation/Basic.lean`).

/-- **Definition 7** (geometric ergodicity), stated for a family of
distances: `d l x` is the distance after `l` steps from the start `x` to
the target. Core 27's display writes `t^k`; the intended exponent is `l`.
Layer 4 instantiates `d` with the TV distance of the `l`-step kernel
`Q^{(l)}_{X₁}`. -/
def GeomErgodic {α : Type*} (d : ℕ → α → ℝ) : Prop :=
  ∃ g : α → ℝ, ∃ t : ℝ, 0 < t ∧ t < 1 ∧ ∀ x : α, ∀ l : ℕ, 1 ≤ l → d l x ≤ g x * t ^ l

end TwoBlockGibbs.GaussianTarget
