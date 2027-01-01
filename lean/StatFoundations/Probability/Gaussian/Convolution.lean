module

public import StatFoundations.Probability.Gaussian.Basic

/-!
# Sums of independent normals and the rank-one normal

Moved from `Core27/Lemma1.lean` (round 2c, 31 Dec 2026).

* `multivariateGaussian_conv` (F5): `N(m₁, S₁) ∗ N(m₂, S₂) = N(m₁ + m₂, S₁ + S₂)`
  for `S₁, S₂ ⪰ 0`, by characteristic functions.
* `multivariateGaussian_rankOne`: `N(c b, bbᵀ)` is the image of `N(c, 1)`
  under `s ↦ s b`.

Nothing is assumed.
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Set Matrix WithLp
open scoped RealInnerProductSpace

namespace StatFoundations

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- **F5 (sums of independent normals).** `N(m₁, S₁) ∗ N(m₂, S₂) = N(m₁ + m₂, S₁ + S₂)`
for `S₁, S₂ ⪰ 0`, by characteristic functions. -/
theorem multivariateGaussian_conv (m₁ m₂ : EuclideanSpace ℝ ι) {S₁ S₂ : Matrix ι ι ℝ}
    (h₁ : S₁.PosSemidef) (h₂ : S₂.PosSemidef) :
    (multivariateGaussian m₁ S₁) ∗ (multivariateGaussian m₂ S₂)
      = multivariateGaussian (m₁ + m₂) (S₁ + S₂) := by
  apply Measure.ext_of_charFun
  funext x
  rw [charFun_conv, charFun_multivariateGaussian h₁, charFun_multivariateGaussian h₂,
    charFun_multivariateGaussian (h₁.add h₂), ← Complex.exp_add]
  congr 1
  rw [inner_add_right, add_mulVec, dotProduct_add]
  push_cast
  ring

/-! ### The rank-one normal `N(c b, bbᵀ)` -/

/-- `x ↦ (vecMulVec b eᵢ) x = xᵢ b`. -/
lemma toEuclideanCLM_vecMulVec_single (b : EuclideanSpace ℝ ι) (i₀ : ι)
    (x : EuclideanSpace ℝ ι) :
    toEuclideanCLM (𝕜 := ℝ) (vecMulVec (ofLp b) (Pi.single i₀ 1)) x = x i₀ • b := by
  ext i
  simp [Matrix.mulVec, dotProduct, vecMulVec_apply, Pi.single_apply, mul_comm]

lemma vecMulVec_single_mul (b : EuclideanSpace ℝ ι) (i₀ : ι) :
    vecMulVec (ofLp b) (Pi.single i₀ (1 : ℝ)) * 1 * (vecMulVec (ofLp b) (Pi.single i₀ 1))ᴴ
      = vecMulVec (ofLp b) (ofLp b) := by
  ext i j
  simp [Matrix.mul_apply, vecMulVec_apply, Pi.single_apply]

/-- `N(c b, bbᵀ)` is the image of `N(c, 1)` under `s ↦ s b`. -/
theorem multivariateGaussian_rankOne (b : EuclideanSpace ℝ ι) (i₀ : ι) (c : ℝ) :
    multivariateGaussian (c • b) (vecMulVec (ofLp b) (ofLp b))
      = (gaussianReal c 1).map (fun s => s • b) := by
  have hlin := multivariateGaussian_map_linear (c • EuclideanSpace.single i₀ (1 : ℝ))
    PosSemidef.one (vecMulVec (ofLp b) (Pi.single i₀ (1 : ℝ)))
  have hmean : toEuclideanCLM (𝕜 := ℝ) (vecMulVec (ofLp b) (Pi.single i₀ (1 : ℝ)))
      (c • EuclideanSpace.single i₀ (1 : ℝ)) = c • b := by
    rw [toEuclideanCLM_vecMulVec_single]
    simp
  rw [hmean, vecMulVec_single_mul] at hlin
  rw [← hlin]
  have hfun : ⇑(toEuclideanCLM (𝕜 := ℝ) (vecMulVec (ofLp b) (Pi.single i₀ (1 : ℝ))))
      = (fun s : ℝ => s • b) ∘ (fun x : EuclideanSpace ℝ ι => x i₀) := by
    funext x
    rw [toEuclideanCLM_vecMulVec_single]
    rfl
  have heval : (multivariateGaussian (c • EuclideanSpace.single i₀ (1 : ℝ)) 1).map
      (fun x : EuclideanSpace ℝ ι => x i₀) = gaussianReal c 1 := by
    rw [(measurePreserving_eval_multivariateGaussian
      (μ := c • EuclideanSpace.single i₀ (1 : ℝ)) PosSemidef.one (i := i₀)).map_eq]
    simp
  rw [hfun, ← Measure.map_map (by fun_prop) (by fun_prop), heval]

end StatFoundations
