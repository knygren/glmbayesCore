module

public import TwoBlockGibbs.GaussianTarget.Lemma1
public import TwoBlockGibbs.GaussianTarget.Lemma2

/-!
# Core 27, Layer 3: Theorem 2

**Theorem 2.** Under Lemma 2's hypotheses,

    ‖N(μ₁, Σ₁), N(μ₂, Σ₂)‖_TV ≤ Σᵢ dᵢ + erf₁(½ √((μ₂−μ₁)ᵀ Σ₂⁻¹ (μ₂−μ₁)) / √2).

**Proof, as in Core 27.** Pass through `N(μ₁, Σ₂)` with the triangle
inequality (F1). Lemma 2 bounds the first step (same mean, different
covariances), and Lemma 1 with covariance `Σ₂` gives the second step
exactly (same covariance, different means). The same `W` serves both: it
whitens `Σ₂` and has the left inverse `V` that Lemma 1 needs.

**Assumptions.** None (F7, used through Lemma 2, is proved in
StatFoundations `Gaussian/ChiLawProof.lean`). The `W` and
`k` of Lemma 2 are hypotheses in `theorem2`; `theorem2_core` constructs
them with `lemma2_eigen` (F8) and states Theorem 2 in Core 27's own terms
(moved here from `Lemma2Eigen.lean` in round 2d).
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Matrix WithLp

open StatFoundations

namespace TwoBlockGibbs.GaussianTarget

/-- **Theorem 2.** Let `Σ₁, Σ₂ ⪰ 0`, and let `W`, `V` with
`V W = 1`, `W Σ₂ Wᴴ = 1` and `W Σ₁ Wᴴ = diag(1/k_{j+1})`, where `k` is
monotone with `k 0 = 1`. Then
`TV(N(μ₁, Σ₁), N(μ₂, Σ₂)) ≤ Σ_{i<n} dTerm (n − i) (k_{i+1}/kᵢ)
  + erf₁(½ √((μ₂−μ₁)ᵀ Σ₂⁻¹ (μ₂−μ₁)) / √2)`. -/
theorem theorem2 {n : ℕ} (μ₁ μ₂ : EuclideanSpace ℝ (Fin n))
    {S₁ S₂ : Matrix (Fin n) (Fin n) ℝ} (h₁ : S₁.PosSemidef) (h₂ : S₂.PosSemidef)
    {W V : Matrix (Fin n) (Fin n) ℝ} (hVW : V * W = 1) (hW₂ : W * S₂ * Wᴴ = 1)
    {k : ℕ → ℝ} (hW₁ : W * S₁ * Wᴴ = diagonal fun j : Fin n => (k ((j : ℕ) + 1))⁻¹)
    (hk0 : k 0 = 1) (hmono : Monotone k) :
    tv (multivariateGaussian μ₁ S₁) (multivariateGaussian μ₂ S₂)
      ≤ (∑ i ∈ Finset.range n, dTerm (n - i) (k (i + 1) / k i))
        + erfN 1 (√(ofLp (μ₂ - μ₁) ⬝ᵥ S₂⁻¹ *ᵥ ofLp (μ₂ - μ₁)) / 2 / √2) := by
  have h1 := lemma2 μ₁ h₁ h₂ hVW hW₂ hW₁ hk0 hmono
  have h2 := lemma1_mahalanobis μ₁ μ₂ h₂ hW₂ hVW
  have h3 := tv_triangle (multivariateGaussian μ₁ S₁) (multivariateGaussian μ₁ S₂)
    (multivariateGaussian μ₂ S₂)
  linarith

open Polynomial in
/-- **Theorem 2 (Core 27's statement).** For `Σ₁, Σ₂ ≻ 0` with
`Σ₁⁻¹ − Σ₂⁻¹ ⪰ 0`, with `k` as in `lemma2_core`,
`TV(N(μ₁, Σ₁), N(μ₂, Σ₂)) ≤ Σᵢ dᵢ + erf₁(½ √((μ₂−μ₁)ᵀΣ₂⁻¹(μ₂−μ₁)) / √2)`. -/
theorem theorem2_core {n : ℕ} (μ₁ μ₂ : EuclideanSpace ℝ (Fin n))
    {S₁ S₂ : Matrix (Fin n) (Fin n) ℝ} (h₁ : S₁.PosDef) (h₂ : S₂.PosDef)
    (hle : (S₁⁻¹ - S₂⁻¹).PosSemidef) :
    ∃ k : ℕ → ℝ, k 0 = 1 ∧ Monotone k ∧
      (S₁⁻¹ * S₂).charpoly = ∏ j : Fin n, (X - C (k ((j : ℕ) + 1))) ∧
      tv (multivariateGaussian μ₁ S₁) (multivariateGaussian μ₂ S₂)
        ≤ (∑ i ∈ Finset.range n, dTerm (n - i) (k (i + 1) / k i))
          + erfN 1 (√(ofLp (μ₂ - μ₁) ⬝ᵥ S₂⁻¹ *ᵥ ofLp (μ₂ - μ₁)) / 2 / √2) := by
  obtain ⟨W, V, k, hVW, hW2, hW1, hk0, hmono, hchar⟩ := lemma2_eigen h₁ h₂ hle
  exact ⟨k, hk0, hmono, hchar,
    theorem2 μ₁ μ₂ h₁.posSemidef h₂.posSemidef hVW hW2 hW1 hk0 hmono⟩

end TwoBlockGibbs.GaussianTarget
