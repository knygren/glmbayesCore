module

public import Mathlib

/-!
# Gaussian facts: affine images, whitening, the normal CDF

Moved from `Core27/Gaussian.lean` (31 Dec 2026). In Core 27 these are
F5 and F9.

N(μ, Σ) is Mathlib's `multivariateGaussian μ Σ` on `EuclideanSpace ℝ ι`
(`MATHLIB_INVENTORY.md` §3). Matrices act through `Matrix.toEuclideanCLM`,
written `T M` in the docstrings below. Real matrices have `Mᴴ = Mᵀ`.

* **F5, linear images:** `multivariateGaussian_map_linear`,
  `T M # N(μ, S) = N(M μ, M S Mᴴ)`.
* **F5, translations:** `multivariateGaussian_map_const_add`.
* **F5, affine images:** `multivariateGaussian_map_affine`.
* **Whitening:** `multivariateGaussian_whiten`. If `W S Wᴴ = 1`, then
  `x ↦ W (x - μ)` maps N(μ, S) to the standard normal.
* **F9:** `Phi` is the standard normal CDF, and `Phi_neg` is
  `Φ(-t) = 1 - Φ(t)`.

Already in Mathlib (`MATHLIB_INVENTORY.md` §1), and not restated: the 1-D
law of `⟪t, X⟫` and of each coordinate, the product structure of the
standard normal, and its invariance under linear isometries.

Every result is proved; nothing is assumed.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory Set Matrix
open scoped RealInnerProductSpace

namespace StatFoundations

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-! ### F5: images of the multivariate normal -/

/-- **F5 (linear images).** `T M # N(μ, S) = N(M μ, M S Mᴴ)` for `S ⪰ 0`. -/
theorem multivariateGaussian_map_linear (μ : EuclideanSpace ℝ ι) {S : Matrix ι ι ℝ}
    (hS : S.PosSemidef) (M : Matrix ι ι ℝ) :
    (multivariateGaussian μ S).map (toEuclideanCLM (𝕜 := ℝ) M)
      = multivariateGaussian (toEuclideanCLM (𝕜 := ℝ) M μ) (M * S * Mᴴ) := by
  apply IsGaussian.ext
  · show ∫ x, x ∂((multivariateGaussian μ S).map (toEuclideanCLM (𝕜 := ℝ) M))
        = ∫ x, x ∂(multivariateGaussian (toEuclideanCLM (𝕜 := ℝ) M μ) (M * S * Mᴴ))
    rw [(toEuclideanCLM (𝕜 := ℝ) M).integral_id_map IsGaussian.integrable_id,
      integral_id_multivariateGaussian, integral_id_multivariateGaussian]
  · ext u v
    rw [covarianceBilin_map (μ := multivariateGaussian μ S) IsGaussian.memLp_two_id, covarianceBilin_multivariateGaussian hS,
      covarianceBilin_multivariateGaussian (hS.mul_mul_conjTranspose_same M),
      ← inner_toEuclideanCLM, ← inner_toEuclideanCLM, map_mul, map_mul,
      ← Matrix.star_eq_conjTranspose, map_star, ContinuousLinearMap.star_eq_adjoint,
      mul_apply_eq_comp, mul_apply_eq_comp,
      ContinuousLinearMap.adjoint_inner_left]

/-- **F5 (translations).** `(c + ·) # N(μ, S) = N(c + μ, S)`. This holds for
any `S`, directly from the definition. -/
theorem multivariateGaussian_map_const_add (c μ : EuclideanSpace ℝ ι) (S : Matrix ι ι ℝ) :
    (multivariateGaussian μ S).map (fun x => c + x) = multivariateGaussian (c + μ) S := by
  simp only [multivariateGaussian]
  rw [Measure.map_map (measurable_const_add c) (by fun_prop)]
  congr 1
  funext x
  simp [add_assoc]

/-- **F5 (affine images).** `x ↦ c + M x` maps N(μ, S) to
N(c + M μ, M S Mᴴ), for `S ⪰ 0`. -/
theorem multivariateGaussian_map_affine (c μ : EuclideanSpace ℝ ι) {S : Matrix ι ι ℝ}
    (hS : S.PosSemidef) (M : Matrix ι ι ℝ) :
    (multivariateGaussian μ S).map (fun x => c + toEuclideanCLM (𝕜 := ℝ) M x)
      = multivariateGaussian (c + toEuclideanCLM (𝕜 := ℝ) M μ) (M * S * Mᴴ) := by
  have h : (fun x => c + toEuclideanCLM (𝕜 := ℝ) M x)
      = (fun y => c + y) ∘ (toEuclideanCLM (𝕜 := ℝ) M) := rfl
  rw [h, ← Measure.map_map (measurable_const_add c) (by fun_prop),
    multivariateGaussian_map_linear μ hS M, multivariateGaussian_map_const_add]

/-- **Whitening.** If `W S Wᴴ = 1`, then `x ↦ W (x - μ)` maps N(μ, S) to the
standard normal. Core 27 uses `W = S^{-1/2}`, but any such `W` works. -/
theorem multivariateGaussian_whiten (μ : EuclideanSpace ℝ ι) {S : Matrix ι ι ℝ}
    (hS : S.PosSemidef) {W : Matrix ι ι ℝ} (hW : W * S * Wᴴ = 1) :
    (multivariateGaussian μ S).map (fun x => toEuclideanCLM (𝕜 := ℝ) W (x - μ))
      = stdGaussian (EuclideanSpace ℝ ι) := by
  have h : (fun x => toEuclideanCLM (𝕜 := ℝ) W (x - μ))
      = fun x => -(toEuclideanCLM (𝕜 := ℝ) W μ) + toEuclideanCLM (𝕜 := ℝ) W x := by
    funext x
    rw [map_sub]
    abel
  rw [h, multivariateGaussian_map_affine _ μ hS W, hW, neg_add_cancel,
    multivariateGaussian_zero_one]

/-! ### F9: the 1-D standard normal CDF -/

/-- The standard normal CDF, `Φ(t) = P(Z ≤ t)` for `Z ~ N(0, 1)`. -/
noncomputable def Phi (t : ℝ) : ℝ := (gaussianReal 0 1).real (Iic t)

/-- **F9 (symmetry).** `Φ(-t) = 1 - Φ(t)`. -/
theorem Phi_neg (t : ℝ) : Phi (-t) = 1 - Phi t := by
  have := nullSingletonClass_gaussianReal (μ := 0) (v := 1) one_ne_zero
  have hneg : (gaussianReal 0 1).map (fun x => -x) = gaussianReal 0 1 := by
    rw [gaussianReal_map_neg, neg_zero]
  have h1 : (gaussianReal 0 1).real (Iic (-t)) = (gaussianReal 0 1).real (Ici t) := by
    conv_lhs => rw [← hneg]
    simp only [Measure.real]
    rw [Measure.map_apply measurable_neg measurableSet_Iic]
    congr 2
    ext x
    simp
  have h2 : (gaussianReal 0 1).real (Iio t) = (gaussianReal 0 1).real (Iic t) := by
    simp only [Measure.real]
    rw [measure_congr (Iio_ae_eq_Iic (μ := gaussianReal 0 1) (a := t))]
  unfold Phi
  rw [h1, ← compl_Iio, probReal_compl_eq_one_sub measurableSet_Iio, h2]

end StatFoundations
