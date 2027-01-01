import StatFoundations.Probability.TotalVariation.Basic
import StatFoundations.Probability.Gaussian.Basic
import StatFoundations.SpecialFunctions.ErfN

/-!
# Core 27, Layer 3: Lemma 1

**Lemma 1.** For `Σ ≻ 0`,

    ‖N(μ₁, Σ), N(μ₂, Σ)‖_TV = erf₁(½ δ / √2),   δ = √((μ₂−μ₁)ᵀ Σ⁻¹ (μ₂−μ₁)),

equivalently `2Φ(δ/2) − 1`.

As in Layers 2 and 3, `Σ^{-1/2}` is replaced by any `W` with `W Σ Wᴴ = 1`
that has a left inverse `V` (`V W = 1`); then `δ = ‖W (μ₂ − μ₁)‖`, and
`whiten_norm_sq` shows this is Core 27's `√((μ₂−μ₁)ᵀ Σ⁻¹ (μ₂−μ₁))`
(`lemma1_mahalanobis`).

## Route

Core 27 compares the two densities on a half-space. Mathlib has no density
for a general `N(μ, Σ)`, so the proof here avoids it (`MATHLIB_INVENTORY.md`
§3):

1. **Whitening** (StatFoundations `Gaussian/Basic.lean`, data processing both ways): TV is the
   same for `N(Wμᵢ, I)`.
2. **Lower bound.** Project on the unit vector `b` along `m₂ − m₁`. The two
   laws become `N(a, 1)` and `N(a + δ, 1)` (Mathlib), and data processing
   gives `TV ≥ TV(N(0,1), N(δ,1))`.
3. **Upper bound.** Split `I = (I − bbᵀ) + bbᵀ`, so that
   `N(mₜ, I) = N(m₁, I − bbᵀ) ∗ N(t δ b, bbᵀ)` (convolution of normals), and
   `N(c b, bbᵀ)` is the image of `N(c, 1)` under `s ↦ s b`. A common
   convolution factor (F4 + data processing) and data processing give
   `TV ≤ TV(N(0,1), N(δ,1))`.
4. **The 1-D case** by Scheffé (F2): the set where the first density is
   larger is `{x < δ/2}`, so `TV = Φ(δ/2) − Φ(−δ/2) = 2Φ(δ/2) − 1`.
5. **`2Φ(a) − 1 = erf₁(a/√2)`**, by evenness of the 1-D density and the
   substitution `x = √2 u`. Core 27 gets this step from Remark 3 with
   `n = 1`; here it is proved directly, so Lemma 1 needs no cited
   assumption (F7 is not used).

Every result is proved; nothing is assumed.
-/

open Real MeasureTheory ProbabilityTheory Set Matrix WithLp
open scoped RealInnerProductSpace

open StatFoundations

namespace Core27

/-! ### The 1-D case -/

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

/-! ### Convolution of normals and a common convolution factor -/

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

omit [DecidableEq ι] in
/-- A common convolution factor cannot increase TV:
`TV(R ∗ P, R ∗ Q) ≤ TV(P, Q)` (F4 and data processing). -/
theorem tv_conv_left_le (R P Q : Measure (EuclideanSpace ℝ ι)) [IsProbabilityMeasure R]
    [IsProbabilityMeasure P] [IsProbabilityMeasure Q] : tv (R ∗ P) (R ∗ Q) ≤ tv P Q := by
  unfold Measure.conv
  calc tv ((R.prod P).map fun x => x.1 + x.2) ((R.prod Q).map fun x => x.1 + x.2)
      ≤ tv (R.prod P) (R.prod Q) := tv_map_le _ _ (measurable_fst.add measurable_snd)
    _ = tv P Q := tv_prod_left P Q R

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

/-! ### Lemma 1 for `Σ = I` -/

/-- **Lemma 1 for identity covariance.**
`TV(N(m₁, I), N(m₂, I)) = 2Φ(‖m₂ − m₁‖/2) − 1`. -/
theorem lemma1_std (m₁ m₂ : EuclideanSpace ℝ ι) :
    tv (multivariateGaussian m₁ 1) (multivariateGaussian m₂ 1)
      = 2 * Phi (‖m₂ - m₁‖ / 2) - 1 := by
  set d := m₂ - m₁ with hd
  by_cases hd0 : d = 0
  · have : m₂ = m₁ := by rw [← sub_eq_zero, ← hd, hd0]
    rw [this, tv_self, hd0, norm_zero, zero_div, Phi_zero]
    norm_num
  set δ := ‖d‖ with hδ
  have hδpos : 0 < δ := norm_pos_iff.2 hd0
  obtain ⟨i₀⟩ : Nonempty ι := by
    by_contra hne
    rw [not_nonempty_iff] at hne
    exact hd0 (by ext i; exact isEmptyElim i)
  set b : EuclideanSpace ℝ ι := δ⁻¹ • d with hb
  have hb1 : ‖b‖ = 1 := by
    rw [hb, norm_smul, norm_inv, Real.norm_eq_abs, abs_of_pos hδpos, ← hδ,
      inv_mul_cancel₀ hδpos.ne']
  have hbd : δ • b = d := by rw [hb, smul_smul, mul_inv_cancel₀ hδpos.ne', one_smul]
  -- `b ⬝ᵥ b = 1`
  have hbb : ofLp b ⬝ᵥ ofLp b = 1 := by
    have h := EuclideanSpace.inner_eq_star_dotProduct b b
    rw [real_inner_self_eq_norm_sq, hb1, one_pow, star_trivial] at h
    exact h.symm
  apply le_antisymm
  · -- upper bound
    set B := vecMulVec (ofLp b) (ofLp b) with hB
    have hBh : Bᴴ = B := by
      ext i j
      simp [hB, vecMulVec_apply, mul_comm]
    have hBB : B * B = B := by
      ext i j
      rw [Matrix.mul_apply]
      simp only [hB, vecMulVec_apply]
      calc ∑ k, ofLp b i * ofLp b k * (ofLp b k * ofLp b j)
          = ofLp b i * ofLp b j * ∑ k, ofLp b k * ofLp b k := by
            rw [Finset.mul_sum]
            exact Finset.sum_congr rfl fun k _ => by ring
        _ = ofLp b i * ofLp b j := by
            have : ∑ k, ofLp b k * ofLp b k = 1 := hbb
            rw [this, mul_one]
    have hBpsd : B.PosSemidef := by
      have h := (PosSemidef.one (n := ι) (R := ℝ)).mul_mul_conjTranspose_same B
      rwa [Matrix.mul_one, hBh, hBB] at h
    have hQpsd : (1 - B).PosSemidef := by
      have h := (PosSemidef.one (n := ι) (R := ℝ)).mul_mul_conjTranspose_same (1 - B)
      have e : (1 - B) * 1 * (1 - B)ᴴ = 1 - B := by
        rw [Matrix.mul_one, conjTranspose_sub, conjTranspose_one, hBh, sub_mul, mul_sub,
          mul_sub, hBB]
        simp only [Matrix.one_mul, Matrix.mul_one]
        abel
      rwa [e] at h
    have hsplit : ∀ c : ℝ, multivariateGaussian (m₁ + c • b) 1
        = multivariateGaussian m₁ (1 - B) ∗ (gaussianReal c 1).map (fun s => s • b) := by
      intro c
      rw [← multivariateGaussian_rankOne b i₀ c, ← hB, multivariateGaussian_conv m₁ _ hQpsd hBpsd,
        sub_add_cancel]
    have h0 : multivariateGaussian m₁ 1 = multivariateGaussian (m₁ + (0 : ℝ) • b) 1 := by
      rw [zero_smul, add_zero]
    have h1 : multivariateGaussian m₂ 1 = multivariateGaussian (m₁ + δ • b) 1 := by
      rw [hbd, hd, add_sub_cancel]
    rw [h0, h1, hsplit, hsplit, ← tv_gaussianReal_std hδpos.le]
    calc tv (multivariateGaussian m₁ (1 - B) ∗ (gaussianReal 0 1).map (fun s => s • b))
          (multivariateGaussian m₁ (1 - B) ∗ (gaussianReal δ 1).map (fun s => s • b))
        ≤ tv ((gaussianReal 0 1).map (fun s => s • b))
            ((gaussianReal δ 1).map (fun s => s • b)) := tv_conv_left_le _ _ _
      _ ≤ tv (gaussianReal 0 1) (gaussianReal δ 1) := tv_map_le _ _ (by fun_prop)
  · -- lower bound: project on `b`
    have hproj : ∀ m : EuclideanSpace ℝ ι,
        (multivariateGaussian m 1).map (fun x => ⟪b, x⟫) = gaussianReal ⟪b, m⟫ 1 := by
      intro m
      rw [(measurePreserving_inner_multivariateGaussian (μ := m) PosSemidef.one b).map_eq,
        one_mulVec, hbb, Real.toNNReal_one]
    have hmean : ⟪b, m₂⟫ = ⟪b, m₁⟫ + δ := by
      have : ⟪b, d⟫ = δ := by
        have hδ0 : δ ≠ 0 := hδpos.ne'
        rw [hb, real_inner_smul_left, real_inner_self_eq_norm_sq, ← hδ]
        field_simp
      rw [hd, inner_sub_right] at this
      linarith
    rw [← tv_gaussianReal_std hδpos.le, ← tv_gaussianReal_shift ⟪b, m₁⟫ δ, ← hmean, ← hproj,
      ← hproj]
    exact tv_map_le _ _ (by fun_prop)

/-! ### Lemma 1 for general `Σ` -/

/-- Invertible linear maps leave TV unchanged. -/
theorem tv_map_linear_eq (P Q : Measure (EuclideanSpace ℝ ι)) [IsProbabilityMeasure P]
    [IsProbabilityMeasure Q] {W V : Matrix ι ι ℝ} (hVW : V * W = 1) :
    tv (P.map (toEuclideanCLM (𝕜 := ℝ) W)) (Q.map (toEuclideanCLM (𝕜 := ℝ) W)) = tv P Q := by
  have hid : ⇑(toEuclideanCLM (𝕜 := ℝ) V) ∘ ⇑(toEuclideanCLM (𝕜 := ℝ) W) = id := by
    funext x
    simp only [Function.comp_apply, id_eq]
    rw [← mul_apply_eq_comp, ← map_mul, hVW, map_one, one_apply_eq_self]
  have hback : ∀ R : Measure (EuclideanSpace ℝ ι),
      (R.map (toEuclideanCLM (𝕜 := ℝ) W)).map (toEuclideanCLM (𝕜 := ℝ) V) = R := by
    intro R
    rw [Measure.map_map (toEuclideanCLM (𝕜 := ℝ) V).measurable
      (toEuclideanCLM (𝕜 := ℝ) W).measurable, hid, Measure.map_id]
  apply le_antisymm (tv_map_le _ _ (toEuclideanCLM (𝕜 := ℝ) W).measurable)
  calc tv P Q = tv ((P.map (toEuclideanCLM (𝕜 := ℝ) W)).map (toEuclideanCLM (𝕜 := ℝ) V))
        ((Q.map (toEuclideanCLM (𝕜 := ℝ) W)).map (toEuclideanCLM (𝕜 := ℝ) V)) := by
        rw [hback, hback]
    _ ≤ _ := tv_map_le _ _ (toEuclideanCLM (𝕜 := ℝ) V).measurable

/-- **Lemma 1, Φ form.** For `S ⪰ 0` and `W` with `W S Wᴴ = 1` and `V W = 1`,
`TV(N(μ₁, S), N(μ₂, S)) = 2Φ(δ/2) − 1` with `δ = ‖W (μ₂ − μ₁)‖`. -/
theorem lemma1_Phi (μ₁ μ₂ : EuclideanSpace ℝ ι) {S : Matrix ι ι ℝ} (hS : S.PosSemidef)
    {W V : Matrix ι ι ℝ} (hW : W * S * Wᴴ = 1) (hVW : V * W = 1) :
    tv (multivariateGaussian μ₁ S) (multivariateGaussian μ₂ S)
      = 2 * Phi (‖toEuclideanCLM (𝕜 := ℝ) W (μ₂ - μ₁)‖ / 2) - 1 := by
  rw [← tv_map_linear_eq _ _ hVW, multivariateGaussian_map_linear μ₁ hS W,
    multivariateGaussian_map_linear μ₂ hS W, hW, lemma1_std, map_sub]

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

/-- **Lemma 1** (Core 27's form). Under the hypotheses of `lemma1_Phi`,
`TV(N(μ₁, S), N(μ₂, S)) = erf₁(½ δ / √2)` with `δ = ‖W (μ₂ − μ₁)‖`. -/
theorem lemma1 (μ₁ μ₂ : EuclideanSpace ℝ ι) {S : Matrix ι ι ℝ} (hS : S.PosSemidef)
    {W V : Matrix ι ι ℝ} (hW : W * S * Wᴴ = 1) (hVW : V * W = 1) :
    tv (multivariateGaussian μ₁ S) (multivariateGaussian μ₂ S)
      = erfN 1 (‖toEuclideanCLM (𝕜 := ℝ) W (μ₂ - μ₁)‖ / 2 / √2) := by
  rw [lemma1_Phi μ₁ μ₂ hS hW hVW,
    two_Phi_sub_one (a := ‖toEuclideanCLM (𝕜 := ℝ) W (μ₂ - μ₁)‖ / 2) (by positivity)]

/-! ### Core 27's δ -/

/-- **The whitened norm is the Mahalanobis norm.** If `W S Wᴴ = 1` and
`V W = 1`, then `‖W d‖² = dᵀ S⁻¹ d`, because `WᴴW = S⁻¹`. -/
theorem whiten_norm_sq (d : EuclideanSpace ℝ ι) {S W V : Matrix ι ι ℝ}
    (hW : W * S * Wᴴ = 1) (hVW : V * W = 1) :
    ‖toEuclideanCLM (𝕜 := ℝ) W d‖ ^ 2 = d ⬝ᵥ S⁻¹ *ᵥ d := by
  have hWV : W * V = 1 := mul_eq_one_comm.1 hVW
  have hSV : S = V * Vᴴ := by
    calc S = (V * W) * S * (V * W)ᴴ := by
          rw [hVW, conjTranspose_one, Matrix.one_mul, Matrix.mul_one]
      _ = V * (W * S * Wᴴ) * Vᴴ := by
          rw [conjTranspose_mul]
          simp only [Matrix.mul_assoc]
      _ = V * Vᴴ := by rw [hW, Matrix.mul_one]
  have hinv : S⁻¹ = Wᴴ * W := by
    apply Matrix.inv_eq_left_inv
    rw [hSV, Matrix.mul_assoc, ← Matrix.mul_assoc W, hWV, Matrix.one_mul, ← conjTranspose_mul,
      hVW, conjTranspose_one]
  rw [hinv, ← inner_toEuclideanCLM, map_mul, mul_apply_eq_comp,
    ← Matrix.star_eq_conjTranspose, map_star, ContinuousLinearMap.star_eq_adjoint,
    ContinuousLinearMap.adjoint_inner_right, real_inner_self_eq_norm_sq]

/-- **Lemma 1 with Core 27's δ.** Under the hypotheses of `lemma1_Phi`,
`TV(N(μ₁, S), N(μ₂, S)) = erf₁(½ √((μ₂−μ₁)ᵀ S⁻¹ (μ₂−μ₁)) / √2)`. -/
theorem lemma1_mahalanobis (μ₁ μ₂ : EuclideanSpace ℝ ι) {S : Matrix ι ι ℝ}
    (hS : S.PosSemidef) {W V : Matrix ι ι ℝ} (hW : W * S * Wᴴ = 1) (hVW : V * W = 1) :
    tv (multivariateGaussian μ₁ S) (multivariateGaussian μ₂ S)
      = erfN 1 (√(ofLp (μ₂ - μ₁) ⬝ᵥ S⁻¹ *ᵥ ofLp (μ₂ - μ₁)) / 2 / √2) := by
  rw [lemma1 μ₁ μ₂ hS hW hVW, ← whiten_norm_sq (μ₂ - μ₁) hW hVW,
    Real.sqrt_sq (norm_nonneg _)]

end Core27
