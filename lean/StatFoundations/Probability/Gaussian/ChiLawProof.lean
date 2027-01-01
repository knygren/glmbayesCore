module

public import StatFoundations.Probability.Gaussian.ChiLaw
public import StatLean.MultipleTesting.ForMathlib.ChiSquared

/-!
# F7 proved: the χ law of a standard normal vector

Proves `ChiNormLaw ι` for `card ι ≥ 1`, and hence `ChiNormLawAll`, which
until now were cited assumptions (Core 27's F7).

The probabilistic content comes from Stat-Lean
(https://github.com/StatLean/Stat-Lean, Apache 2.0), file
`StatLean/MultipleTesting/ForMathlib/ChiSquared.lean`:
`map_sum_sq_eq_chiSquared`, the sum of `k` squared independent `N(0, 1)` is
`χ²ₖ = Gamma(k/2, 1/2)` (Mathlib's `gammaMeasure`).

Proved here:
* `map_normSq_stdGaussian_fin`, `map_normSq_stdGaussian`: under the standard
  normal on `ℝ^ι`, `‖z‖² ~ χ²ₙ`, `n = card ι` (via Mathlib's `stdGaussian_map`
  to pass from `Fin n` to any finite `ι`);
* `chiSquared_gamma_pointwise`: after `t = r²`, the Gamma density times
  `|dt/dr| = 2r` is `chiDensity n r`;
* `chiNormLaw`, `chiNormLawAll`: F7 in the form used by `ChiLaw.lean`;
* `multivariateGaussian_ball`: ball probabilities of a normal (Core 27's
  Remark 3), with no hypothesis.
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Set

namespace StatFoundations

/-- `‖z‖² ~ χ²ₖ` under the standard normal on `ℝ^k` (indexed by `Fin k`).
The same argument as Stat-Lean's `noncentralChiSquared_zero`. -/
theorem map_normSq_stdGaussian_fin {k : ℕ} (hk : 0 < k) :
    (stdGaussian (EuclideanSpace ℝ (Fin k))).map (fun z => ‖z‖ ^ 2)
      = StatLean.MultipleTesting.chiSquared k := by
  rw [← map_pi_eq_stdGaussian, Measure.map_map (by fun_prop) (by fun_prop)]
  have hfun : ((fun z : EuclideanSpace ℝ (Fin k) => ‖z‖ ^ 2) ∘ (WithLp.toLp 2))
      = (fun x : Fin k → ℝ => ∑ i, (x i) ^ 2) := by
    funext x
    simp only [Function.comp_apply, EuclideanSpace.real_norm_sq_eq]
  rw [hfun]
  exact StatLean.MultipleTesting.map_sum_sq_eq_chiSquared hk
    (Measure.pi fun _ => gaussianReal 0 1)
    (fun i x => x i) (fun i => measurable_pi_apply i)
    (fun i => (measurePreserving_eval _ i).map_eq)
    (iIndepFun_pi (fun _ => aemeasurable_id))

/-- `‖z‖² ~ χ²ₙ` under the standard normal on `ℝ^ι`, `n = card ι ≥ 1`. -/
theorem map_normSq_stdGaussian {ι : Type*} [Fintype ι] (hn : 0 < Fintype.card ι) :
    (stdGaussian (EuclideanSpace ℝ ι)).map (fun z => ‖z‖ ^ 2)
      = StatLean.MultipleTesting.chiSquared (Fintype.card ι) := by
  let f := LinearIsometryEquiv.piLpCongrLeft 2 ℝ ℝ (Fintype.equivFin ι)
  have hf : (stdGaussian (EuclideanSpace ℝ ι)).map f
      = stdGaussian (EuclideanSpace ℝ (Fin (Fintype.card ι))) := stdGaussian_map f
  have hg : Measurable fun z : EuclideanSpace ℝ (Fin (Fintype.card ι)) => ‖z‖ ^ 2 :=
    (continuous_norm.pow 2).measurable
  rw [← map_normSq_stdGaussian_fin hn, ← hf, Measure.map_map hg f.continuous.measurable]
  congr 1
  funext z
  simp only [Function.comp_apply, LinearIsometryEquiv.norm_map]

/-- **The substitution `t = r²`.** For `r > 0`, the `Gamma(n/2, 1/2)` density
at `r²` times `|2r|` is the χ density `chiDensity n r`. -/
lemma chiSquared_gamma_pointwise (n : ℕ) {r : ℝ} (hr : 0 < r) :
    |2 * r| * ((1 / 2 : ℝ) ^ ((n : ℝ) / 2) / Gamma ((n : ℝ) / 2) * (r ^ 2) ^ ((n : ℝ) / 2 - 1)
      * exp (-(1 / 2 * r ^ 2))) = chiDensity n r := by
  have h2 : (0 : ℝ) < 2 := by norm_num
  have he : -(1 / 2 * r ^ 2) = -r ^ 2 / 2 := by ring
  have hx : ((n : ℝ) - 1) = 1 + ((2 : ℕ) : ℝ) * ((n : ℝ) / 2 - 1) := by push_cast; ring
  rw [he, abs_of_pos (by linarith : (0 : ℝ) < 2 * r), chiDensity, ← Real.rpow_natCast r 2,
    ← Real.rpow_mul hr.le, hx, Real.rpow_add hr, Real.rpow_one, Real.div_rpow zero_le_one h2.le, Real.one_rpow,
    Real.rpow_sub h2, Real.rpow_one]
  ring

/-- **F7, proved.** For `card ι ≥ 1`, `P(‖Z‖ ≤ α) = ∫₀^α chiDensity n` for the
standard normal `Z` on `ℝ^ι`. -/
theorem chiNormLaw {ι : Type*} [Fintype ι] (hn : 1 ≤ Fintype.card ι) : ChiNormLaw ι := by
  intro α hα
  have hn0 : 0 < Fintype.card ι := hn
  have ha : (0 : ℝ) < (Fintype.card ι : ℝ) / 2 := by
    have : (0 : ℝ) < Fintype.card ι := by exact_mod_cast hn0
    linarith
  have hm : Measurable fun z : EuclideanSpace ℝ ι => ‖z‖ ^ 2 :=
    (continuous_norm.pow 2).measurable
  have hset : {z : EuclideanSpace ℝ ι | ‖z‖ ≤ α} = (fun z => ‖z‖ ^ 2) ⁻¹' Iic (α ^ 2) := by
    ext z
    simp only [mem_ofPred_eq, mem_preimage, mem_Iic]
    exact (sq_le_sq₀ (norm_nonneg z) hα).symm
  -- the left side is the `Gamma(n/2, 1/2)` mass of `(-∞, α²]`
  rw [hset, ← map_measureReal_apply hm measurableSet_Iic, map_normSq_stdGaussian hn0,
    StatLean.MultipleTesting.chiSquared]
  simp only [Measure.real]
  rw [gammaMeasure, withDensity_apply _ measurableSet_Iic,
    ← Iic_union_Ioc_eq_Iic (sq_nonneg α), lintegral_union measurableSet_Ioc (Iic_disjoint_Ioc le_rfl)]
  have h0 : ∫⁻ y in Iic (0 : ℝ), gammaPDF ((Fintype.card ι : ℝ) / 2) (1 / 2) y = 0 :=
    (setLIntegral_congr Iio_ae_eq_Iic).symm.trans (lintegral_gammaPDF_of_nonpos le_rfl)
  rw [h0, zero_add]
  -- the substitution `t = r²` on `(0, α]`
  have himage : (fun r : ℝ => r ^ 2) '' Ioc 0 α = Ioc 0 (α ^ 2) := by
    ext t
    simp only [mem_image, mem_Ioc]
    constructor
    · rintro ⟨r, ⟨h0, h1⟩, rfl⟩
      exact ⟨pow_pos h0 2, pow_le_pow_left₀ h0.le h1 2⟩
    · rintro ⟨h0, h1⟩
      refine ⟨√t, ⟨Real.sqrt_pos.2 h0, ?_⟩, Real.sq_sqrt h0.le⟩
      calc √t ≤ √(α ^ 2) := Real.sqrt_le_sqrt h1
        _ = α := Real.sqrt_sq hα
  have hderiv : ∀ r ∈ Ioc (0 : ℝ) α,
      HasDerivWithinAt (fun r : ℝ => r ^ 2) (2 * r) (Ioc 0 α) r := by
    intro r _
    simpa using (hasDerivAt_pow 2 r).hasDerivWithinAt
  have hinj : InjOn (fun r : ℝ => r ^ 2) (Ioc 0 α) := by
    intro x hx y hy hxy
    exact (pow_left_inj₀ hx.1.le hy.1.le two_ne_zero).1 hxy
  rw [← himage, lintegral_image_eq_lintegral_abs_deriv_mul measurableSet_Ioc hderiv hinj]
  have hpt : EqOn (fun r => ENNReal.ofReal |2 * r| * gammaPDF ((Fintype.card ι : ℝ) / 2) (1 / 2) (r ^ 2))
      (fun r => ENNReal.ofReal (chiDensity (Fintype.card ι) r)) (Ioc 0 α) := by
    intro r hr
    show ENNReal.ofReal |2 * r| * gammaPDF ((Fintype.card ι : ℝ) / 2) (1 / 2) (r ^ 2)
      = ENNReal.ofReal (chiDensity (Fintype.card ι) r)
    rw [gammaPDF_of_nonneg (sq_nonneg r), ← ENNReal.ofReal_mul (abs_nonneg _),
      chiSquared_gamma_pointwise _ hr.1]
  rw [setLIntegral_congr_fun measurableSet_Ioc hpt]
  -- the right side, as a Lebesgue integral
  have hnonneg : 0 ≤ᵐ[volume.restrict (Ioc 0 α)] chiDensity (Fintype.card ι) := by
    filter_upwards [ae_restrict_mem measurableSet_Ioc] with r hr
    exact div_nonneg (mul_nonneg (mul_nonneg (Real.rpow_nonneg (by norm_num) _)
      (Real.rpow_nonneg hr.1.le _)) (Real.exp_pos _).le) (Real.Gamma_pos_of_pos ha).le
  have hmeas : Measurable (chiDensity (Fintype.card ι)) := by
    unfold chiDensity
    fun_prop
  rw [intervalIntegral.integral_of_le hα,
    integral_eq_lintegral_of_nonneg_ae hnonneg hmeas.aestronglyMeasurable]

/-- **F7 in every dimension `≥ 1`, proved.** -/
theorem chiNormLawAll : ChiNormLawAll := fun _ _ hJ => chiNormLaw hJ

open Matrix in
/-- **Ball probabilities of a normal** (Core 27's Remark 3). For
`X ~ N(μ, S)` and any `W` with `W S Wᴴ = 1`,
`P(‖W (X - μ)‖ ≤ α) = erfₙ(α/√2)`, with `n = card ι ≥ 1` and `α ≥ 0`. -/
theorem multivariateGaussian_ball {ι : Type*} [Fintype ι] [DecidableEq ι]
    (hn : 1 ≤ Fintype.card ι) (μ : EuclideanSpace ℝ ι)
    {S : Matrix ι ι ℝ} (hS : S.PosSemidef) {W : Matrix ι ι ℝ} (hW : W * S * Wᴴ = 1)
    {α : ℝ} (hα : 0 ≤ α) :
    (multivariateGaussian μ S).real {x | ‖Matrix.toEuclideanCLM (𝕜 := ℝ) W (x - μ)‖ ≤ α}
      = erfN (Fintype.card ι) (α / √2) :=
  multivariateGaussian_ball_of_chiNormLaw (chiNormLaw hn) hn μ hS hW hα

end StatFoundations
