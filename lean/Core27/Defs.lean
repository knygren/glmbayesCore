import Mathlib

/-!
# Core 27, Layer 0: definitions

Definitions of Core 27 (Nygren 2020) used by the Layer 1 results. The
multivariate normal law and the Gibbs kernels (Definitions 4–6) are added
with Layers 3–4, once the representation of `N(μ, Σ)` is decided
(`PLAN.md` §3).

Numbering follows `vignettes/Core-27.Rmd`.
-/

open Real MeasureTheory Set

namespace Core27

/-- The integrand `u ^ (n - 1) * exp (-u ^ 2)` of Definition 1, with real
exponents. For `n = 1` it is `exp (-u ^ 2)`, since `u ^ (0 : ℝ) = 1`
(including `u = 0`). -/
noncomputable def erfIntegrand (n : ℕ) (u : ℝ) : ℝ :=
  u ^ ((n : ℝ) - 1) * exp (-u ^ (2 : ℝ))

/-- The denominator `∫₀^∞ e^{-u²} u^{n-1} du` of Definition 1. -/
noncomputable def erfDen (n : ℕ) : ℝ :=
  ∫ u in Ioi (0 : ℝ), erfIntegrand n u

/-- **Definition 1** (Brown 1963): the generalized `n`-dimensional error
function `erfₙ(x) = ∫₀ˣ e^{-u²}u^{n-1}du / ∫₀^∞ e^{-u²}u^{n-1}du`, for
`x ≥ 0`. -/
noncomputable def erfN (n : ℕ) (x : ℝ) : ℝ :=
  (∫ u in (0 : ℝ)..x, erfIntegrand n u) / erfDen n

/-- The maximum of the integrand over `u ≥ 0`, attained at
`u* = √((n-1)/2)`. In Core 27's notation this is
`e^{-(n-1)/2} [√((n-1)/2)]^{n-1}`, written here as
`((n-1)/2)^((n-1)/2) * e^{-(n-1)/2}`. For `n = 1` it is `1`. -/
noncomputable def erfMax (n : ℕ) : ℝ :=
  (((n : ℝ) - 1) / 2) ^ (((n : ℝ) - 1) / 2) * exp (-(((n : ℝ) - 1) / 2))

/-- The constant of **Remark 2**: `cₙ = erfMax n / erfDen n`. In the code it
is `c_m` with `m = n - 1`. -/
noncomputable def erfConst (n : ℕ) : ℝ :=
  erfMax n / erfDen n

/-- The term `dᵢ` of **Lemma 2**, as a function of the dimension
`m = n + 1 - i` and the ratio `r = rᵢ`:
`erf_m(√(r/(r-1) · m ln r / 2)) - erf_m(√(1/(r-1) · m ln r / 2))` for
`r > 1`, and `0` otherwise. -/
noncomputable def dTerm (m : ℕ) (r : ℝ) : ℝ :=
  if 1 < r then
    erfN m (√(r / (r - 1) * ((m : ℝ) * log r / 2)))
      - erfN m (√(1 / (r - 1) * ((m : ℝ) * log r / 2)))
  else 0

/-- **Definition 2**: the total variation distance between two measures,
`sup over measurable A of |P(A) - Q(A)|`. Intended for probability
measures, where all values are in `[0, 1]`. -/
noncomputable def tv {Ω : Type*} [MeasurableSpace Ω] (P Q : Measure Ω) : ℝ :=
  ⨆ A : {A : Set Ω // MeasurableSet A}, |(P A.1).toReal - (Q A.1).toReal|

/-- **Definition 7** (geometric ergodicity), stated for a family of
distances: `d l x` is the distance after `l` steps from the start `x` to
the target. Core 27's display writes `t^k`; the intended exponent is `l`.
Layer 4 instantiates `d` with the TV distance of the `l`-step kernel
`Q^{(l)}_{X₁}`. -/
def GeomErgodic {α : Type*} (d : ℕ → α → ℝ) : Prop :=
  ∃ g : α → ℝ, ∃ t : ℝ, 0 < t ∧ t < 1 ∧ ∀ x : α, ∀ l : ℕ, 1 ≤ l → d l x ≤ g x * t ^ l

end Core27
