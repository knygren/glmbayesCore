module

public import StatFoundations.Probability.Gaussian.TVSameCovariance

/-!
# Core 27, Layer 3: Lemma 1

**Lemma 1.** For `Σ ≻ 0`,

    ‖N(μ₁, Σ), N(μ₂, Σ)‖_TV = erf₁(½ δ / √2),   δ = √((μ₂−μ₁)ᵀ Σ⁻¹ (μ₂−μ₁)),

equivalently `2Φ(δ/2) − 1`.

As in Layers 2 and 3, `Σ^{-1/2}` is replaced by any `W` with `W Σ Wᴴ = 1`
that has a left inverse `V` (`V W = 1`); then `δ = ‖W (μ₂ − μ₁)‖`.

The Φ form is a classical result, proved in StatFoundations
(`Probability/Gaussian/TVSameCovariance.lean`, `tv_gaussian_same_cov`; the
1-D case and `2Φ(a) − 1 = erf₁(a/√2)` in `OneDim.lean`). This file restates
it in Core 27's erf₁ form and with Core 27's δ (`lemma1_mahalanobis`, via
`whiten_norm_sq`). `lemma1_std` and `lemma1_Phi` keep Core 27's names for
the library results.

Core 27 gets `2Φ(a) − 1 = erf₁(a/√2)` from Remark 3 with `n = 1`; here it is
proved directly, so Lemma 1 needs no cited assumption (F7 is not used).
Every result is proved; nothing is assumed. (Round 2c moved the general
results; formerly all of them were in this file.)
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Set Matrix WithLp
open scoped RealInnerProductSpace

open StatFoundations

namespace TwoBlockGibbs.GaussianTarget

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- **Lemma 1 for identity covariance** (`StatFoundations.tv_gaussian_id_cov`).
`TV(N(m₁, I), N(m₂, I)) = 2Φ(‖m₂ − m₁‖/2) − 1`. -/
theorem lemma1_std (m₁ m₂ : EuclideanSpace ℝ ι) :
    tv (multivariateGaussian m₁ 1) (multivariateGaussian m₂ 1)
      = 2 * Phi (‖m₂ - m₁‖ / 2) - 1 :=
  tv_gaussian_id_cov m₁ m₂

/-- **Lemma 1, Φ form** (`StatFoundations.tv_gaussian_same_cov`). For `S ⪰ 0`
and `W` with `W S Wᴴ = 1` and `V W = 1`,
`TV(N(μ₁, S), N(μ₂, S)) = 2Φ(δ/2) − 1` with `δ = ‖W (μ₂ − μ₁)‖`. -/
theorem lemma1_Phi (μ₁ μ₂ : EuclideanSpace ℝ ι) {S : Matrix ι ι ℝ} (hS : S.PosSemidef)
    {W V : Matrix ι ι ℝ} (hW : W * S * Wᴴ = 1) (hVW : V * W = 1) :
    tv (multivariateGaussian μ₁ S) (multivariateGaussian μ₂ S)
      = 2 * Phi (‖toEuclideanCLM (𝕜 := ℝ) W (μ₂ - μ₁)‖ / 2) - 1 :=
  tv_gaussian_same_cov μ₁ μ₂ hS hW hVW

/-- **Lemma 1** (Core 27's form). Under the hypotheses of `lemma1_Phi`,
`TV(N(μ₁, S), N(μ₂, S)) = erf₁(½ δ / √2)` with `δ = ‖W (μ₂ − μ₁)‖`. -/
theorem lemma1 (μ₁ μ₂ : EuclideanSpace ℝ ι) {S : Matrix ι ι ℝ} (hS : S.PosSemidef)
    {W V : Matrix ι ι ℝ} (hW : W * S * Wᴴ = 1) (hVW : V * W = 1) :
    tv (multivariateGaussian μ₁ S) (multivariateGaussian μ₂ S)
      = erfN 1 (‖toEuclideanCLM (𝕜 := ℝ) W (μ₂ - μ₁)‖ / 2 / √2) := by
  rw [lemma1_Phi μ₁ μ₂ hS hW hVW,
    two_Phi_sub_one (a := ‖toEuclideanCLM (𝕜 := ℝ) W (μ₂ - μ₁)‖ / 2) (by positivity)]

/-! ### Core 27's δ -/

/-- **Lemma 1 with Core 27's δ.** Under the hypotheses of `lemma1_Phi`,
`TV(N(μ₁, S), N(μ₂, S)) = erf₁(½ √((μ₂−μ₁)ᵀ S⁻¹ (μ₂−μ₁)) / √2)`. -/
theorem lemma1_mahalanobis (μ₁ μ₂ : EuclideanSpace ℝ ι) {S : Matrix ι ι ℝ}
    (hS : S.PosSemidef) {W V : Matrix ι ι ℝ} (hW : W * S * Wᴴ = 1) (hVW : V * W = 1) :
    tv (multivariateGaussian μ₁ S) (multivariateGaussian μ₂ S)
      = erfN 1 (√(ofLp (μ₂ - μ₁) ⬝ᵥ S⁻¹ *ᵥ ofLp (μ₂ - μ₁)) / 2 / √2) := by
  rw [lemma1 μ₁ μ₂ hS hW hVW, ← whiten_norm_sq (μ₂ - μ₁) hW hVW,
    Real.sqrt_sq (norm_nonneg _)]

end TwoBlockGibbs.GaussianTarget
