module

public import StatFoundations.Probability.Coupling
public import Mathlib.MeasureTheory.Integral.Bochner.Basic

/-!
# Bobkov and Ledoux (2000): the transportation inequality

S. G. Bobkov and M. Ledoux (2000). From Brunn–Minkowski to Brascamp–Lieb
and to logarithmic Sobolev inequalities. *Geometric and Functional
Analysis* 10, 1028–1052. doi:10.1007/PL00001645.

**Proposition 4.2**, in the case Core 29 uses (Core 29-S01, Appendix D):
for `μ = e^{-V} dx` on a finite-dimensional normed space, `V` convex with
their condition (3.6) for `p = 2`, and `ν ≪ μ` with finite second moment,
`W₂(ν, μ)² ≤ (2/c) D(ν ‖ μ)`. Core 29 applies it in the norm `‖·‖_K`, where
`K`-strong convexity of `V` gives (3.6) with `p = 2`, `c = 1`:

`W_{2,K}(f·μ, μ)² ≤ 2 ∫ f log f dμ`.

**As stated here.** `μ = StatFoundations.gibbs V` with `V` `K`-strongly
convex, `K ≻ 0`; `ν = μ.withDensity f` a probability measure
(`∫ f dμ = 1`) with finite second moment (`∫ ‖x - x₀‖²_K dν < ∞` for
some `x₀`, hence for all); the relative
entropy is `D(ν ‖ μ) = ∫ log f dν`, with `log f` `ν`-integrable;
`W_{2,K}²` is `StatFoundations.optCost (costK K)`.

**Status:** assumed (Core 29's E2). For the Euclidean `K`-norm this is the
Talagrand-type inequality for strongly log-concave measures (also from
Bakry–Émery or Otto–Villani).

**Used in:** Core 29, Lemma A.4(ii), hence Theorem 3.1(1) for general `Aᵢ`.
-/

@[expose] public section

open MeasureTheory Matrix StatFoundations
open scoped ENNReal

namespace Literature.BobkovLedoux2000

/-- **Bobkov and Ledoux (2000), Proposition 4.2** (Euclidean `K`-norm,
`p = 2`, `c = 1`). -/
def Proposition42 : Prop :=
  ∀ (ι : Type) [Fintype ι] [DecidableEq ι] (K : Matrix ι ι ℝ) (V : (ι → ℝ) → ℝ),
    K.PosDef → StrongConvexWith K V →
    ∀ f : (ι → ℝ) → ℝ≥0∞, Measurable f → ∫⁻ x, f x ∂gibbs V = 1 →
      (∃ x₀, ∫⁻ x, costK K x x₀ ∂(gibbs V).withDensity f < ⊤) →
      Integrable (fun x => Real.log (f x).toReal) ((gibbs V).withDensity f) →
      optCost (costK K) ((gibbs V).withDensity f) (gibbs V)
        ≤ 2 * ENNReal.ofReal (∫ x, Real.log (f x).toReal ∂(gibbs V).withDensity f)

end Literature.BobkovLedoux2000
