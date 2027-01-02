module

public import StatFoundations.Probability.Gaussian.TVSameCovariance
public import StatFoundations.LinearAlgebra.SimultaneousDiag

/-!
# Gaussian smoothing

* `two_Phi_half_sub_one_le`: `2Φ(x/2) - 1 ≤ x/√(2π)` for `x ≥ 0`.
* `tv_gaussian_translate_le`: for `S ≻ 0`, the translates `a + N(0, S)` and
  `b + N(0, S)` on `ℝ^ι` are within `‖a - b‖_{S⁻¹}/√(2π)` in TV.

Together with `tv_bind_le`, Core 29's Lemma A.9. Nothing is assumed.
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Set Matrix WithLp
open scoped RealInnerProductSpace

namespace StatFoundations

/-- `2Φ(x/2) - 1 ≤ x φ(0) = x/√(2π)` for `x ≥ 0`. -/
theorem two_Phi_half_sub_one_le {x : ℝ} (hx : 0 ≤ x) : 2 * Phi (x / 2) - 1 ≤ x / √(2 * π) := by
  have ha : 0 ≤ x / 2 := by linarith
  have h2 : 2 * Phi (x / 2) - 1 = Phi (x / 2) - Phi (-(x / 2)) := by rw [Phi_neg]; ring
  have hle : ∀ t, gaussianPDFReal 0 1 t ≤ (√(2 * π))⁻¹ := fun t => by
    simp only [gaussianPDFReal, NNReal.coe_one, mul_one, sub_zero]
    exact mul_le_of_le_one_right (by positivity) (Real.exp_le_one_iff.2 (by nlinarith [sq_nonneg t]))
  rw [h2, Phi_sub_Phi_neg ha]
  calc ∫ t in (-(x / 2))..(x / 2), gaussianPDFReal 0 1 t
      ≤ ∫ _t in (-(x / 2))..(x / 2), (√(2 * π))⁻¹ :=
        intervalIntegral.integral_mono_on (by linarith)
          (integrable_gaussianPDFReal 0 1).intervalIntegrable intervalIntegrable_const
          fun t _ => hle t
    _ = x / √(2 * π) := by
        rw [intervalIntegral.integral_const, smul_eq_mul]
        ring

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

lemma map_ofLp_translate (S : Matrix ι ι ℝ) (c : ι → ℝ) :
    ((multivariateGaussian 0 S).map ofLp).map (fun z => c + z)
      = (multivariateGaussian (toLp 2 c) S).map ofLp := by
  have e : multivariateGaussian (toLp 2 c) S
      = (multivariateGaussian 0 S).map (fun x => toLp 2 c + x) := by
    rw [multivariateGaussian_map_const_add, add_zero]
  rw [Measure.map_map (measurable_const_add c) (WithLp.measurable_ofLp 2 _), e,
    Measure.map_map (WithLp.measurable_ofLp 2 _) (measurable_const_add _)]
  congr 1

/-- `x ↦ 2Φ(x/2) - 1`: the TV between `N(0, 1)` and `N(x, 1)`. -/
noncomputable def tvShape (x : ℝ) : ℝ := 2 * Phi (x / 2) - 1

/-- **Gaussian smoothing, exact shape.** For `S ≻ 0`,
`TV(a + N(0, S), b + N(0, S)) ≤ 2Φ(½‖a - b‖_{S⁻¹}) - 1`. -/
theorem tv_gaussian_translate_le_shape {S : Matrix ι ι ℝ} (hS : S.PosDef) (a b : ι → ℝ) :
    tv (((multivariateGaussian 0 S).map ofLp).map (fun z => a + z))
        (((multivariateGaussian 0 S).map ofLp).map (fun z => b + z))
      ≤ tvShape √((a - b) ⬝ᵥ (S⁻¹ *ᵥ (a - b))) := by
  obtain ⟨W, V, hVW, hW⟩ := exists_whitening hS
  rw [map_ofLp_translate, map_ofLp_translate]
  refine (tv_map_le _ _ (WithLp.measurable_ofLp 2 _)).trans ?_
  rw [tv_gaussian_same_cov _ _ hS.posSemidef hW hVW]
  have hn : ‖toEuclideanCLM (𝕜 := ℝ) W (toLp 2 b - toLp 2 a)‖
      = √((a - b) ⬝ᵥ (S⁻¹ *ᵥ (a - b))) := by
    rw [← Real.sqrt_sq (norm_nonneg _), whiten_norm_sq _ hW hVW]
    congr 1
    have hba : b - a = -(a - b) := (neg_sub a b).symm
    simp only [WithLp.ofLp_sub]
    rw [hba, mulVec_neg, neg_dotProduct, dotProduct_neg, neg_neg]
  rw [hn]
  rfl

/-- **Gaussian smoothing.** For `S ≻ 0`,
`TV(a + N(0, S), b + N(0, S)) ≤ ‖a - b‖_{S⁻¹}/√(2π)`. -/
theorem tv_gaussian_translate_le {S : Matrix ι ι ℝ} (hS : S.PosDef) (a b : ι → ℝ) :
    tv (((multivariateGaussian 0 S).map ofLp).map (fun z => a + z))
        (((multivariateGaussian 0 S).map ofLp).map (fun z => b + z))
      ≤ √((a - b) ⬝ᵥ (S⁻¹ *ᵥ (a - b))) / √(2 * π) :=
  (tv_gaussian_translate_le_shape hS a b).trans (two_Phi_half_sub_one_le (Real.sqrt_nonneg _))

end StatFoundations
