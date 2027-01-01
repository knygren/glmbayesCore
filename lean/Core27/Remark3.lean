import StatFoundations.Probability.Gaussian.ChiLaw

/-!
# Core 27, Layer 3: Remark 3

**Remark 3.** If `X ~ N(μ, Σ)` in dimension `n`, then
`P(‖Σ^{-1/2}(X - μ)‖ ≤ α) = erfₙ(α/√2)` for `α ≥ 0`. As in Layer 2,
`Σ^{-1/2}` is replaced by any `W` with `W Σ Wᴴ = 1`.

Proved in `StatFoundations/Probability/Gaussian/ChiLaw.lean` as
`multivariateGaussian_ball`, from F7 (the hypothesis `ChiNormLaw`);
restated here under Core 27's name. (Formerly `Core27/Chi.lean`.)
-/

open Real MeasureTheory ProbabilityTheory Matrix StatFoundations

namespace Core27

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- **Remark 3.** Under F7, for `X ~ N(μ, S)` and any `W` with `W S Wᴴ = 1`,
`P(‖W (X - μ)‖ ≤ α) = erfₙ(α/√2)`, with `n = card ι ≥ 1` and `α ≥ 0`. -/
theorem remark3 (hF7 : ChiNormLaw ι) (hn : 1 ≤ Fintype.card ι) (μ : EuclideanSpace ℝ ι)
    {S : Matrix ι ι ℝ} (hS : S.PosSemidef) {W : Matrix ι ι ℝ} (hW : W * S * Wᴴ = 1)
    {α : ℝ} (hα : 0 ≤ α) :
    (multivariateGaussian μ S).real {x | ‖toEuclideanCLM (𝕜 := ℝ) W (x - μ)‖ ≤ α}
      = erfN (Fintype.card ι) (α / √2) :=
  multivariateGaussian_ball hF7 hn μ hS hW hα

end Core27
