module

public import StatFoundations.Probability.TotalVariation.Basic
public import StatFoundations.Probability.Gaussian.Basic
public import StatFoundations.SpecialFunctions.ErfN

/-!
# Total variation between 1-D normals, and `2Φ(a) − 1 = erf₁(a/√2)`

Moved from `Core27/Lemma1.lean` (round 2c, 31 Dec 2026).

* `tv_gaussianReal_std`: `TV(N(0,1), N(h,1)) = 2Φ(h/2) − 1` for `h ≥ 0`,
  by Scheffé (F2): the first density is larger exactly on `{x < h/2}`.
* `tv_gaussianReal_shift`: translation does not change TV.
* `two_Phi_sub_one`: `2Φ(a) − 1 = erf₁(a/√2)` for `a ≥ 0`, by evenness of
  the density and the substitution `x = √2 u`.

These are classical facts, proved here from Mathlib because Mathlib has no
results on TV between normals. Nothing is assumed.
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Set Matrix WithLp
open scoped RealInnerProductSpace

namespace StatFoundations

lemma Phi_zero : Phi 0 = 1 / 2 := by
  have h := Phi_neg 0
  rw [neg_zero] at h
  linarith

lemma real_Iio_eq_Phi (c : ℝ) : (gaussianReal 0 1).real (Iio c) = Phi c := by
  have := nullSingletonClass_gaussianReal (μ := 0) (v := 1) one_ne_zero
  unfold Phi
  simp only [Measure.real]
  rw [measure_congr (Iio_ae_eq_Iic (μ := gaussianReal 0 1) (a := c))]

/-- Where the `N(h, 1)` density is below the `N(0, 1)` density: `{x < h/2}`. -/
lemma gaussianPDF_lt_iff {h : ℝ} (hh : 0 < h) :
    {x | gaussianPDF h 1 x < gaussianPDF 0 1 x} = Iio (h / 2) := by
  ext x
  simp only [mem_ofPred_eq, mem_Iio, gaussianPDF]
  rw [ENNReal.ofReal_lt_ofReal_iff (gaussianPDFReal_pos 0 1 x one_ne_zero)]
  simp only [gaussianPDFReal, NNReal.coe_one, mul_one, sub_zero]
  have hc : 0 < (√(2 * π))⁻¹ := by positivity
  constructor
  · intro H
    have H' := Real.exp_lt_exp.1 (lt_of_mul_lt_mul_left H hc.le)
    nlinarith
  · intro H
    refine mul_lt_mul_of_pos_left (Real.exp_lt_exp.2 ?_) hc
    nlinarith

/-- **Lemma 1 in one dimension.** `TV(N(0,1), N(h,1)) = 2Φ(h/2) − 1` for
`h ≥ 0`. -/
theorem tv_gaussianReal_std {h : ℝ} (hh : 0 ≤ h) :
    tv (gaussianReal 0 1) (gaussianReal h 1) = 2 * Phi (h / 2) - 1 := by
  rcases hh.eq_or_lt with rfl | hh
  · rw [tv_self, zero_div, Phi_zero]; norm_num
  have hP : gaussianReal 0 1 = volume.withDensity (gaussianPDF 0 1) :=
    gaussianReal_of_var_ne_zero 0 one_ne_zero
  have hQ : gaussianReal h 1 = volume.withDensity (gaussianPDF h 1) :=
    gaussianReal_of_var_ne_zero h one_ne_zero
  have : IsProbabilityMeasure (volume.withDensity (gaussianPDF 0 1)) := hP ▸ (inferInstance : IsProbabilityMeasure (gaussianReal 0 1))
  have : IsProbabilityMeasure (volume.withDensity (gaussianPDF h 1)) := hQ ▸ (inferInstance : IsProbabilityMeasure (gaussianReal h 1))
  have hS := scheffe volume (measurable_gaussianPDF 0 1) (measurable_gaussianPDF h 1)
  rw [gaussianPDF_lt_iff hh, ← hP, ← hQ] at hS
  rw [hS, real_Iio_eq_Phi]
  -- `N(h, 1)` is `N(0, 1)` shifted by `h`
  have hmap : (gaussianReal 0 1).map (· + h) = gaussianReal h 1 := by
    rw [gaussianReal_map_add_const, zero_add]
  have hQI : (gaussianReal h 1).real (Iio (h / 2)) = Phi (-(h / 2)) := by
    rw [← hmap, ← real_Iio_eq_Phi]
    simp only [Measure.real]
    rw [Measure.map_apply (measurable_add_const h) measurableSet_Iio]
    congr 2
    ext x
    simp only [mem_preimage, mem_Iio]
    constructor <;> intro H <;> linarith
  rw [hQI, Phi_neg]
  ring

/-- Translation does not change TV: `TV(N(a,1), N(a+h,1)) = TV(N(0,1), N(h,1))`. -/
theorem tv_gaussianReal_shift (a h : ℝ) :
    tv (gaussianReal a 1) (gaussianReal (a + h) 1) = tv (gaussianReal 0 1) (gaussianReal h 1) := by
  have e1 : (gaussianReal 0 1).map (· + a) = gaussianReal a 1 := by
    rw [gaussianReal_map_add_const, zero_add]
  have e2 : (gaussianReal h 1).map (· + a) = gaussianReal (a + h) 1 := by
    rw [gaussianReal_map_add_const, add_comm]
  have e3 : (gaussianReal a 1).map (· + -a) = gaussianReal 0 1 := by
    rw [gaussianReal_map_add_const, add_neg_cancel]
  have e4 : (gaussianReal (a + h) 1).map (· + -a) = gaussianReal h 1 := by
    rw [gaussianReal_map_add_const]
    congr 1
    ring
  apply le_antisymm
  · calc tv (gaussianReal a 1) (gaussianReal (a + h) 1)
        = tv ((gaussianReal 0 1).map (· + a)) ((gaussianReal h 1).map (· + a)) := by
          rw [e1, e2]
      _ ≤ _ := tv_map_le _ _ (measurable_add_const a)
  · calc tv (gaussianReal 0 1) (gaussianReal h 1)
        = tv ((gaussianReal a 1).map (· + -a)) ((gaussianReal (a + h) 1).map (· + -a)) := by
          rw [e3, e4]
      _ ≤ _ := tv_map_le _ _ (measurable_add_const (-a))

/-! ### `2Φ(a) − 1 = erf₁(a/√2)` -/

lemma gaussianPDFReal_neg (x : ℝ) : gaussianPDFReal 0 1 (-x) = gaussianPDFReal 0 1 x := by
  simp [gaussianPDFReal]

lemma Phi_sub_Phi_neg {a : ℝ} (ha : 0 ≤ a) :
    Phi a - Phi (-a) = ∫ x in (-a)..a, gaussianPDFReal 0 1 x := by
  have hset : Iic a \ Iic (-a) = Ioc (-a) a := by
    ext x
    simp [and_comm]
  unfold Phi
  rw [← measureReal_sdiff (Iic_subset_Iic.2 (by linarith)) measurableSet_Iic, hset,
    intervalIntegral.integral_of_le (by linarith)]
  simp only [Measure.real]
  rw [gaussianReal_apply_eq_integral 0 one_ne_zero, ENNReal.toReal_ofReal]
  exact setIntegral_nonneg measurableSet_Ioc fun x _ => gaussianPDFReal_nonneg 0 1 x

lemma integral_gaussianPDFReal_symm (a : ℝ) :
    ∫ x in (-a)..a, gaussianPDFReal 0 1 x = 2 * ∫ x in (0 : ℝ)..a, gaussianPDFReal 0 1 x := by
  have hi : ∀ p q : ℝ, IntervalIntegrable (gaussianPDFReal 0 1) volume p q :=
    fun p q => (integrable_gaussianPDFReal 0 1).intervalIntegrable
  rw [← intervalIntegral.integral_add_adjacent_intervals (hi (-a) 0) (hi 0 a)]
  have hneg : ∫ x in (-a)..0, gaussianPDFReal 0 1 x = ∫ x in (0 : ℝ)..a, gaussianPDFReal 0 1 x := by
    have h := intervalIntegral.integral_comp_neg (a := 0) (b := a) (f := gaussianPDFReal 0 1)
    simp only [gaussianPDFReal_neg, neg_zero] at h
    exact h.symm
  rw [hneg]
  ring

lemma gaussianPDFReal_sqrt_two (u : ℝ) :
    √2 * gaussianPDFReal 0 1 (√2 * u) = (√π)⁻¹ * erfIntegrand 1 u := by
  have hs : √2 ≠ 0 := by positivity
  have hp : √π ≠ 0 := by positivity
  unfold gaussianPDFReal erfIntegrand
  simp only [Nat.cast_one, sub_self, rpow_zero, one_mul, rpow_two, NNReal.coe_one, mul_one,
    sub_zero]
  rw [mul_pow, sq_sqrt (by norm_num : (0 : ℝ) ≤ 2), Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 2)]
  have he : -(2 * u ^ 2) / 2 = -u ^ 2 := by ring
  rw [he]
  field_simp

/-- `2Φ(a) − 1 = erf₁(a/√2)` for `a ≥ 0`. -/
theorem two_Phi_sub_one {a : ℝ} (ha : 0 ≤ a) : 2 * Phi a - 1 = erfN 1 (a / √2) := by
  have hs : (0 : ℝ) < √2 := by positivity
  have hs' : √2 ≠ 0 := hs.ne'
  have hp : √π ≠ 0 := by positivity
  have h2 : 2 * Phi a - 1 = Phi a - Phi (-a) := by rw [Phi_neg]; ring
  rw [h2, Phi_sub_Phi_neg ha, integral_gaussianPDFReal_symm]
  -- substitute `x = √2 u`
  have h1 := intervalIntegral.integral_comp_mul_left (gaussianPDFReal 0 1) hs'
    (a := 0) (b := a / √2)
  have hb : √2 * (a / √2) = a := by field_simp
  rw [mul_zero, hb] at h1
  have h3 : ∫ x in (0 : ℝ)..a, gaussianPDFReal 0 1 x
      = ∫ u in (0 : ℝ)..a / √2, (√π)⁻¹ * erfIntegrand 1 u := by
    simp_rw [← gaussianPDFReal_sqrt_two]
    rw [intervalIntegral.integral_const_mul, h1, smul_eq_mul, ← mul_assoc,
      mul_inv_cancel₀ hs', one_mul]
  rw [h3, intervalIntegral.integral_const_mul, erfN, erfDen_eq le_rfl, Nat.cast_one,
    Real.Gamma_one_half_eq]
  field_simp

end StatFoundations
