module

public import StatFoundations.Probability.MarkovRate

/-!
# Ollivier (2009): spectral gap from positive coarse Ricci curvature

Y. Ollivier (2009). Ricci curvature of Markov chains on metric spaces.
*J. Funct. Anal.* 256, 810–864. doi:10.1016/j.jfa.2008.11.001;
arXiv:math/0701886v4.

**Proposition 29** (as numbered in arXiv:math/0701886v4). For a random walk
`(X, d, m)` on a Polish metric space, with `x ↦ mₓ` measurable and each `mₓ`
of finite first moment (his Definitions 1–3), coarse Ricci curvature
`κ(x, y) = 1 - W₁(mₓ, m_y)/d(x, y) ≥ κ > 0`, finite average spread
`σ² = ∫ σ(x)² dν < ∞` with `σ(x)² = ½∬ d(y, z)² dmₓ(y) dmₓ(z)`
(Definition 18), and a reversible invariant law `ν`: the spectral radius of
the averaging operator `f ↦ ∫ f dmₓ` on `L²(X, ν)/{const}` is at most
`1 - κ`. (Core 29's E5.)

**As stated here.** The case used by Core 29: `X = ℝⁿ` with
`d(x, y) = ‖x - y‖_K` for a `K ≻ 0` (a Polish metric with the usual Borel
σ-algebra). Reversibility is `(ν ⊗ mₓ) ∘ swap = ν ⊗ mₓ`. For a reversible
walk the averaging operator is self-adjoint on `L²(ν)` and leaves the mean-zero
functions (the orthogonal complement of the constants) invariant, so its
spectral radius there equals its operator norm; the conclusion is stated as the
norm bound `‖mf‖² ≤ (1 - κ)²‖f‖²` for mean-zero `f ∈ L²(ν)`.

**Status:** assumed (Core 29's E5).

**Used in:** Core 29, Lemma A.10, hence Theorem 3.1(3).
-/

@[expose] public section

open MeasureTheory ProbabilityTheory Matrix StatFoundations
open scoped ENNReal

namespace Literature.Ollivier2009

/-- **Ollivier (2009), Proposition 29**, on `(ℝⁿ, ‖·‖_K)`. -/
def Proposition29 : Prop :=
  ∀ (n : ℕ) (K : Matrix (Fin n) (Fin n) ℝ), K.PosDef →
    ∀ (m : Kernel (Fin n → ℝ) (Fin n → ℝ)) [IsMarkovKernel m] (ν : Measure (Fin n → ℝ))
      [IsProbabilityMeasure ν],
      (ν ⊗ₘ m).map Prod.swap = ν ⊗ₘ m →
      (∀ x, ∫⁻ y, distK K x y ∂m x < ⊤) →
      ∀ κ : ℝ, 0 < κ →
      (∀ x y, optCost (distK K) (m x) (m y) ≤ ENNReal.ofReal ((1 - κ) * (distK K x y).toReal)) →
      (∫⁻ x, ∫⁻ y, ∫⁻ z, distK K y z ^ 2 ∂m x ∂m x ∂ν < ⊤) →
      ∀ f : (Fin n → ℝ) → ℝ, MemLp f 2 ν → ∫ x, f x ∂ν = 0 →
        ∫ x, (∫ y, f y ∂m x) ^ 2 ∂ν ≤ (1 - κ) ^ 2 * ∫ x, f x ^ 2 ∂ν

end Literature.Ollivier2009
