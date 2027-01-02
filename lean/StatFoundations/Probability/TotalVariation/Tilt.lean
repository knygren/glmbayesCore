module

public import StatFoundations.Probability.TotalVariation.Basic
public import Mathlib.Analysis.Calculus.Deriv.MeanValue
public import Mathlib.Algebra.QuadraticDiscriminant
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-!
# Total variation to an exponential tilt (Core 29, Proposition 5.2)

For a probability `μ`, a measurable `S` and `ω ≥ 0`, let
`μ^ω ∝ e^{ωS} μ` (`tiltLaw`), `m = E_μ S`, `V = E_μ(S - m)²` and
`Λ = log E_μ e^{ω(S - m)} ≥ 0`.

* `tv_withDensity_le`: `TV(μ, gμ) ≤ ½ E_μ|g - 1|` for a probability density `g`.
* `tv_tilt_le_a` (**Proposition 5.2(a)**):
  `TV(μ, μ^ω) ≤ ½ (ω²V + Λ²)^{1/2} (1 + E_μ e^{2ω(S - m)})^{1/2}`; for `ω > 0`
  this is the paper's `(ω/2)(V + (Λ/ω)²)^{1/2}(…)^{1/2}` (`half_sqrt_eq`).
* `tv_tilt_le_b` (**Proposition 5.2(b)**): if `S ≤ M`, with `Δ = M - m`,
  `TV(μ, μ^ω) ≤ (ω/2) e^{ωΔ} (E_μ|S - m| + (ω/2) e^{ωΔ} V)`.

The proof is the paper's: the density is `e^{x}`, `x = ω(S - m) - Λ`;
`|eˣ - 1| ≤ |x| max(1, eˣ)` (`abs_exp_sub_one_le`); Cauchy–Schwarz
(`integral_mul_le_sqrt`) for (a); for (b), `Λ ≤ E e^{ω(S-m)} - 1` and
`eʸ ≤ 1 + y + ½y² max(1, eʸ)` (`exp_le_quad`).

Nothing is assumed.
-/

@[expose] public section

open Real MeasureTheory Set
open scoped ENNReal

namespace StatFoundations

/-! ### Elementary inequalities -/

/-- `|eˣ - 1| ≤ |x| max(1, eˣ)`. -/
theorem abs_exp_sub_one_le (x : ℝ) : |exp x - 1| ≤ |x| * max 1 (exp x) := by
  rcases le_or_gt 0 x with hx | hx
  · have h1 := Real.add_one_le_exp (-x)
    have h2 : exp x * exp (-x) = 1 := by rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
    have h3 := mul_le_mul_of_nonneg_left h1 (exp_pos x).le
    rw [abs_of_nonneg (by linarith [Real.add_one_le_exp x] : 0 ≤ exp x - 1), abs_of_nonneg hx]
    have h4 : exp x - 1 ≤ x * exp x := by linarith
    exact h4.trans (mul_le_mul_of_nonneg_left (le_max_right _ _) hx)
  · have h1 := Real.add_one_le_exp x
    have hlt : exp x < 1 := by simpa using Real.exp_lt_exp.2 hx
    rw [abs_of_neg (by linarith : exp x - 1 < 0), abs_of_neg hx]
    have h2 : -x ≤ -x * max 1 (exp x) := le_mul_of_one_le_right (by linarith) (le_max_left _ _)
    linarith

lemma exp_neg_mul_one_add_ge {y : ℝ} (hy : 0 ≤ y) : 1 - y * y / 2 ≤ exp (-y) * (1 + y) := by
  have hd : ∀ t : ℝ, HasDerivAt (fun t => exp (-t) * (1 + t) + t * t / 2 - 1)
      (t * (1 - exp (-t))) t := fun t => by
    have h1 := (((hasDerivAt_neg t).exp.mul ((hasDerivAt_id t).const_add 1)).add
      (((hasDerivAt_id t).mul (hasDerivAt_id t)).div_const 2)).sub_const 1
    refine h1.congr_deriv ?_
    simp only [id]
    ring
  have hmono : MonotoneOn (fun t => exp (-t) * (1 + t) + t * t / 2 - 1) (Ici 0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ici 0)
      (fun t _ => (hd t).continuousAt.continuousWithinAt)
      (fun t _ => (hd t).differentiableAt.differentiableWithinAt) fun t ht => ?_
    rw [interior_Ici] at ht
    rw [(hd t).deriv]
    exact mul_nonneg (le_of_lt ht) (by linarith [Real.exp_le_one_iff.2 (neg_nonpos.2 (le_of_lt ht))])
  have h0 := hmono (mem_Ici.2 le_rfl) hy hy
  simp only [neg_zero, Real.exp_zero] at h0
  linarith

/-- `eʸ ≤ 1 + y + ½y² max(1, eʸ)`. -/
theorem exp_le_quad (y : ℝ) : exp y ≤ 1 + y + y ^ 2 / 2 * max 1 (exp y) := by
  have h2 : exp y * exp (-y) = 1 := by rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
  rcases le_or_gt y 0 with hy | hy
  · have hP := Real.quadratic_le_exp_of_nonneg (neg_nonneg.2 hy)
    have hPpos : 0 < 1 + -y + (-y) ^ 2 / 2 := by nlinarith
    have h3 : exp y * (1 + -y + (-y) ^ 2 / 2) ≤ 1 := by
      have := mul_le_mul_of_nonneg_left hP (exp_pos y).le
      linarith
    have h4 : 1 ≤ (1 + y + y ^ 2 / 2) * (1 + -y + (-y) ^ 2 / 2) := by nlinarith [sq_nonneg (y ^ 2)]
    have h5 : exp y ≤ 1 + y + y ^ 2 / 2 := le_of_mul_le_mul_right (by linarith) hPpos
    have h6 : y ^ 2 / 2 ≤ y ^ 2 / 2 * max 1 (exp y) :=
      le_mul_of_one_le_right (by positivity) (le_max_left _ _)
    linarith
  · have h := exp_neg_mul_one_add_ge hy.le
    have h3 := mul_le_mul_of_nonneg_left h (exp_pos y).le
    have h4 : exp y * (exp (-y) * (1 + y)) = 1 + y := by rw [← mul_assoc, h2, one_mul]
    rw [max_eq_right (Real.one_le_exp hy.le)]
    nlinarith

/-- `(ω/2)(V + (Λ/ω)²)^{1/2} = ½(ω²V + Λ²)^{1/2}` for `ω > 0`. -/
theorem half_sqrt_eq {ω V L : ℝ} (hω : 0 < ω) :
    ω / 2 * √(V + (L / ω) ^ 2) = 1 / 2 * √(ω ^ 2 * V + L ^ 2) := by
  have e : ω ^ 2 * V + L ^ 2 = ω ^ 2 * (V + (L / ω) ^ 2) := by
    field_simp
  rw [e, Real.sqrt_mul (sq_nonneg ω), Real.sqrt_sq hω.le]
  ring

/-! ### Cauchy–Schwarz and a density bound -/

variable {α : Type*} [MeasurableSpace α]

/-- **Cauchy–Schwarz**: `∫ fg ≤ (∫ f²)^{1/2} (∫ g²)^{1/2}`. -/
theorem integral_mul_le_sqrt {μ : Measure α} {f g : α → ℝ}
    (hf2 : Integrable (fun x => f x ^ 2) μ) (hg2 : Integrable (fun x => g x ^ 2) μ)
    (hfg : Integrable (fun x => f x * g x) μ) :
    ∫ x, f x * g x ∂μ ≤ √(∫ x, f x ^ 2 ∂μ) * √(∫ x, g x ^ 2 ∂μ) := by
  have hq : ∀ t : ℝ, 0 ≤ (∫ x, f x ^ 2 ∂μ) * (t * t) + (-2 * ∫ x, f x * g x ∂μ) * t
      + ∫ x, g x ^ 2 ∂μ := fun t => by
    have h0 : 0 ≤ ∫ x, (t * f x - g x) ^ 2 ∂μ := integral_nonneg fun x => sq_nonneg _
    have e : (fun x => (t * f x - g x) ^ 2)
        = fun x => (t * t) * f x ^ 2 + (-2 * t) * (f x * g x) + g x ^ 2 := by
      funext x
      ring
    have i1 : Integrable (fun x => (t * t) * f x ^ 2) μ := hf2.const_mul _
    have i2 : Integrable (fun x => (-2 * t) * (f x * g x)) μ := hfg.const_mul _
    have i3 : Integrable (fun x => (t * t) * f x ^ 2 + (-2 * t) * (f x * g x)) μ := i1.add i2
    rw [e, integral_add i3 hg2, integral_add i1 i2, integral_const_mul,
      integral_const_mul] at h0
    linarith
  have hd := discrim_le_zero hq
  rw [discrim] at hd
  have h2 : (∫ x, f x * g x ∂μ) ^ 2 ≤ (∫ x, f x ^ 2 ∂μ) * ∫ x, g x ^ 2 ∂μ := by nlinarith
  calc ∫ x, f x * g x ∂μ ≤ |∫ x, f x * g x ∂μ| := le_abs_self _
    _ ≤ √((∫ x, f x ^ 2 ∂μ) * ∫ x, g x ^ 2 ∂μ) := Real.abs_le_sqrt h2
    _ = _ := Real.sqrt_mul (integral_nonneg fun x => sq_nonneg _) _

/-- `TV(μ, gμ) ≤ ½ E_μ|g - 1|` for a probability density `g ≥ 0`. -/
theorem tv_withDensity_le {μ : Measure α} [IsProbabilityMeasure μ] {g : α → ℝ}
    (hgm : Measurable g) (hg0 : ∀ x, 0 ≤ g x) (hgi : Integrable g μ) (hg1 : ∫ x, g x ∂μ = 1) :
    tv μ (μ.withDensity fun x => ENNReal.ofReal (g x)) ≤ 1 / 2 * ∫ x, |g x - 1| ∂μ := by
  refine tv_le_of_forall fun A hA => ?_
  have hν : (μ.withDensity fun x => ENNReal.ofReal (g x)).real A = ∫ x in A, g x ∂μ := by
    rw [Measure.real, withDensity_apply _ hA,
      integral_eq_lintegral_of_nonneg_ae (ae_of_all _ hg0) hgm.aestronglyMeasurable]
  have hμA : μ.real A = ∫ x in A, (1 : ℝ) ∂μ := by rw [setIntegral_const, smul_eq_mul, mul_one]
  have hd1 : Integrable (fun x => g x - 1) μ := hgi.sub (integrable_const 1)
  have hone : μ.real univ = 1 := by simp
  have htot : ∫ x in A, (g x - 1) ∂μ + ∫ x in Aᶜ, (g x - 1) ∂μ = 0 := by
    rw [integral_add_compl hA hd1, integral_sub hgi (integrable_const 1), hg1, integral_const,
      hone, smul_eq_mul, mul_one, sub_self]
  have hsplit : ∫ x in A, |g x - 1| ∂μ + ∫ x in Aᶜ, |g x - 1| ∂μ = ∫ x, |g x - 1| ∂μ :=
    integral_add_compl hA hd1.abs
  have h1 : |∫ x in A, (g x - 1) ∂μ| ≤ ∫ x in A, |g x - 1| ∂μ := by
    have := norm_integral_le_integral_norm (μ := μ.restrict A) (fun x => g x - 1)
    simpa only [Real.norm_eq_abs] using this
  have h2 : |∫ x in Aᶜ, (g x - 1) ∂μ| ≤ ∫ x in Aᶜ, |g x - 1| ∂μ := by
    have := norm_integral_le_integral_norm (μ := μ.restrict Aᶜ) (fun x => g x - 1)
    simpa only [Real.norm_eq_abs] using this
  have hdiff : μ.real A - (μ.withDensity fun x => ENNReal.ofReal (g x)).real A
      = -∫ x in A, (g x - 1) ∂μ := by
    rw [hν, hμA, integral_sub hgi.integrableOn (integrable_const (1 : ℝ))]
    ring
  have h3 : |∫ x in Aᶜ, (g x - 1) ∂μ| = |∫ x in A, (g x - 1) ∂μ| := by
    rw [show ∫ x in Aᶜ, (g x - 1) ∂μ = -∫ x in A, (g x - 1) ∂μ by linarith, abs_neg]
  rw [hdiff, abs_neg]
  linarith

/-! ### The exponential tilt -/

/-- The exponential tilt `μ^h ∝ eʰ μ`. -/
noncomputable def tiltLaw (μ : Measure α) (h : α → ℝ) : Measure α :=
  μ.withDensity fun x => ENNReal.ofReal (exp (h x) / ∫ y, exp (h y) ∂μ)

variable {μ : Measure α} [IsProbabilityMeasure μ] {S : α → ℝ}

omit [IsProbabilityMeasure μ] in
/-- A probability of the form `c · eʰ μ` is the tilt `μ^h`. -/
theorem tiltLaw_eq_of_smul [NeZero μ] {ν : Measure α} [IsProbabilityMeasure ν] {h : α → ℝ}
    (hhm : Measurable h) (hE : Integrable (fun x => exp (h x)) μ) {c : ℝ≥0∞}
    (hν : ν = c • μ.withDensity fun x => ENNReal.ofReal (exp (h x))) : ν = tiltLaw μ h := by
  have hEpos : 0 < ∫ x, exp (h x) ∂μ := integral_exp_pos hE
  have hlint : ∫⁻ x, ENNReal.ofReal (exp (h x)) ∂μ = ENNReal.ofReal (∫ x, exp (h x) ∂μ) :=
    (ofReal_integral_eq_lintegral_ofReal hE (ae_of_all _ fun x => (exp_pos _).le)).symm
  have hc : c = (ENNReal.ofReal (∫ x, exp (h x) ∂μ))⁻¹ := by
    have h1 := measure_univ (μ := ν)
    rw [hν, smul_apply, withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ,
      hlint, smul_eq_mul] at h1
    exact ENNReal.eq_inv_of_mul_eq_one_left h1
  have hm : Measurable fun x => ENNReal.ofReal (exp (h x)) :=
    ENNReal.measurable_ofReal.comp hhm.exp
  rw [hν, hc, tiltLaw, ← withDensity_smul _ hm]
  congr 1
  funext x
  rw [Pi.smul_apply, smul_eq_mul, ← ENNReal.ofReal_inv_of_pos hEpos,
    ← ENNReal.ofReal_mul (inv_nonneg.2 hEpos.le)]
  congr 1
  ring

/-- The common setup of Proposition 5.2: with `y = ω(S - m)` and
`Λ = log E e^y ≥ 0`, the tilt has density `e^{y - Λ}`, and `E y = 0`. -/
lemma tilt_setup (_hSm : Measurable S) (hS : Integrable S μ) {ω : ℝ}
    (hE : Integrable (fun x => exp (ω * S x)) μ) :
    Integrable (fun x => exp (ω * (S x - ∫ y, S y ∂μ))) μ ∧
      ∫ x, ω * (S x - ∫ y, S y ∂μ) ∂μ = 0 ∧
      0 ≤ log (∫ x, exp (ω * (S x - ∫ y, S y ∂μ)) ∂μ) ∧
      tiltLaw μ (fun x => ω * S x) = μ.withDensity (fun x => ENNReal.ofReal
        (exp (ω * (S x - ∫ y, S y ∂μ) - log (∫ x, exp (ω * (S x - ∫ y, S y ∂μ)) ∂μ)))) ∧
      ∫ x, exp (ω * (S x - ∫ y, S y ∂μ) - log (∫ x, exp (ω * (S x - ∫ y, S y ∂μ)) ∂μ)) ∂μ = 1 := by
  set m := ∫ y, S y ∂μ with hm
  have hone : μ.real univ = 1 := by simp
  have hsplit : ∀ x, exp (ω * S x) = exp (ω * (S x - m)) * exp (ω * m) := fun x => by
    rw [← Real.exp_add]
    congr 1
    ring
  have hEy : Integrable (fun x => exp (ω * (S x - m))) μ := by
    refine (hE.mul_const (exp (-(ω * m)))).congr (ae_of_all _ fun x => ?_)
    show exp (ω * S x) * exp (-(ω * m)) = exp (ω * (S x - m))
    rw [← Real.exp_add]
    congr 1
    ring
  have hy0 : ∫ x, ω * (S x - m) ∂μ = 0 := by
    rw [integral_const_mul, integral_sub hS (integrable_const m), integral_const, hone, one_smul,
      sub_self, mul_zero]
  have hSc : Integrable (fun x => S x - m) μ := hS.sub (integrable_const m)
  set Z0 := ∫ x, exp (ω * (S x - m)) ∂μ with hZ0
  have hZ1 : 1 ≤ Z0 := by
    have hl : Integrable (fun x => 1 + ω * (S x - m)) μ := (integrable_const 1).add (hSc.const_mul ω)
    have h := integral_mono hl hEy fun x => by
      linarith [Real.add_one_le_exp (ω * (S x - m))]
    rw [integral_add (integrable_const 1) (hSc.const_mul ω), integral_const, hone, one_smul,
      hy0] at h
    linarith
  have hZpos : 0 < Z0 := by linarith
  have hZne := hZpos.ne'
  have hE' : ∫ x, exp (ω * S x) ∂μ = Z0 * exp (ω * m) := by
    simp_rw [hsplit]
    rw [integral_mul_const]
  have hdens : ∀ x, exp (ω * S x) / ∫ y, exp (ω * S y) ∂μ = exp (ω * (S x - m) - log Z0) :=
    fun x => by
      rw [hE', hsplit x, Real.exp_sub, Real.exp_log hZpos]
      field_simp
  refine ⟨hEy, hy0, Real.log_nonneg hZ1, ?_, ?_⟩
  · unfold tiltLaw
    congr 1
    funext x
    rw [hdens x]
  · have e : ∀ x, exp (ω * (S x - m) - log Z0) = exp (ω * (S x - m)) / Z0 := fun x => by
      rw [Real.exp_sub, Real.exp_log hZpos]
    simp_rw [e]
    rw [integral_div, div_self hZpos.ne']

/-- **Core 29, Proposition 5.2(a).** For `ω ≥ 0`, with `m = E S`,
`V = E(S - m)²` and `Λ = log E e^{ω(S - m)}`:
`TV(μ, μ^ω) ≤ ½ (ω²V + Λ²)^{1/2} (1 + E e^{2ω(S - m)})^{1/2}`. -/
theorem tv_tilt_le_a (hSm : Measurable S) (hS : Integrable S μ) {ω : ℝ} (_hω : 0 ≤ ω)
    (hV : Integrable (fun x => (S x - ∫ y, S y ∂μ) ^ 2) μ)
    (hE : Integrable (fun x => exp (ω * S x)) μ)
    (hE2 : Integrable (fun x => exp (2 * (ω * (S x - ∫ y, S y ∂μ)))) μ) :
    tv μ (tiltLaw μ fun x => ω * S x)
      ≤ 1 / 2 * √(ω ^ 2 * ∫ x, (S x - ∫ y, S y ∂μ) ^ 2 ∂μ
          + log (∫ x, exp (ω * (S x - ∫ y, S y ∂μ)) ∂μ) ^ 2)
        * √(1 + ∫ x, exp (2 * (ω * (S x - ∫ y, S y ∂μ))) ∂μ) := by
  obtain ⟨hEy, hy0, hΛ0, htilt, hg1⟩ := tilt_setup hSm hS hE
  set m := ∫ y, S y ∂μ with hm
  set L := log (∫ x, exp (ω * (S x - m)) ∂μ) with hL
  have hone : μ.real univ = 1 := by simp
  have hym : Measurable fun x => ω * (S x - m) := measurable_const.mul (hSm.sub measurable_const)
  have hSc : Integrable (fun x => S x - m) μ := hS.sub (integrable_const m)
  -- the density and its bound
  have hgm : Measurable fun x => exp (ω * (S x - m) - L) := (hym.sub measurable_const).exp
  have hgi : Integrable (fun x => exp (ω * (S x - m) - L)) μ :=
    (hEy.mul_const (exp (-L))).congr (ae_of_all _ fun x => by
      show exp (ω * (S x - m)) * exp (-L) = exp (ω * (S x - m) - L)
      rw [← Real.exp_add]
      congr 1)
  have htv := tv_withDensity_le hgm (fun x => (exp_pos _).le) hgi hg1
  rw [← htilt] at htv
  set u : α → ℝ := fun x => max 1 (exp (ω * (S x - m))) with hu
  have hum : Measurable u := measurable_const.max hym.exp
  have hpt : ∀ x, |exp (ω * (S x - m) - L) - 1| ≤ |ω * (S x - m) - L| * u x := fun x => by
    refine (abs_exp_sub_one_le _).trans (mul_le_mul_of_nonneg_left ?_ (abs_nonneg _))
    exact max_le_max le_rfl (Real.exp_le_exp.2 (by linarith))
  have hu2 : ∀ x, u x ^ 2 ≤ 1 + exp (2 * (ω * (S x - m))) := fun x => by
    have : exp (2 * (ω * (S x - m))) = exp (ω * (S x - m)) ^ 2 := by
      rw [← Real.exp_natCast_mul]
      norm_num
    rw [this]
    rcases le_total 1 (exp (ω * (S x - m))) with h | h
    · rw [show u x = exp (ω * (S x - m)) from max_eq_right h]
      linarith
    · rw [show u x = 1 from max_eq_left h]
      nlinarith [exp_pos (ω * (S x - m))]
  -- integrability
  have hx2 : Integrable (fun x => (ω * (S x - m) - L) ^ 2) μ := by
    refine (((hV.const_mul (ω ^ 2)).sub (hSc.const_mul (2 * ω * L))).add
      (integrable_const (L ^ 2))).congr (ae_of_all _ fun x => ?_)
    simp only [Pi.add_apply, Pi.sub_apply]
    ring
  have hfa2 : Integrable (fun x => |ω * (S x - m) - L| ^ 2) μ :=
    hx2.congr (ae_of_all _ fun x => (sq_abs _).symm)
  have hu2i : Integrable (fun x => u x ^ 2) μ :=
    ((integrable_const 1).add hE2).mono' (hum.pow_const 2).aestronglyMeasurable
      (ae_of_all _ fun x => by
        rw [Real.norm_eq_abs, abs_of_nonneg (sq_nonneg _)]
        exact hu2 x)
  have hfu : Integrable (fun x => |ω * (S x - m) - L| * u x) μ :=
    ((hx2.add hu2i).div_const 2).mono'
      ((continuous_abs.measurable.comp (hym.sub measurable_const)).mul hum).aestronglyMeasurable
      (ae_of_all _ fun x => by
        have hux : 0 ≤ u x := le_trans zero_le_one (le_max_left _ _)
        rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (abs_nonneg _) hux)]
        simp only [Pi.add_apply]
        nlinarith [sq_nonneg (|ω * (S x - m) - L| - u x), sq_abs (ω * (S x - m) - L)])
  have habs : Integrable (fun x => |exp (ω * (S x - m) - L) - 1|) μ :=
    hfu.mono' (continuous_abs.measurable.comp (hgm.sub measurable_const)).aestronglyMeasurable
      (ae_of_all _ fun x => by
      rw [Real.norm_eq_abs, abs_abs]
      exact hpt x)
  -- the moments
  have hEx2 : ∫ x, |ω * (S x - m) - L| ^ 2 ∂μ = ω ^ 2 * ∫ x, (S x - m) ^ 2 ∂μ + L ^ 2 := by
    have e : (fun x => |ω * (S x - m) - L| ^ 2)
        = fun x => ω ^ 2 * (S x - m) ^ 2 - 2 * L * (ω * (S x - m)) + L ^ 2 := by
      funext x
      rw [sq_abs]
      ring
    have i1 : Integrable (fun x => ω ^ 2 * (S x - m) ^ 2) μ := hV.const_mul _
    have i2 : Integrable (fun x => 2 * L * (ω * (S x - m))) μ := (hSc.const_mul ω).const_mul _
    have i3 : Integrable (fun x => ω ^ 2 * (S x - m) ^ 2 - 2 * L * (ω * (S x - m))) μ := i1.sub i2
    rw [e, integral_add i3 (integrable_const _), integral_sub i1 i2, integral_const_mul,
      integral_const_mul, hy0, integral_const, hone, one_smul]
    ring
  have hEu2 : ∫ x, u x ^ 2 ∂μ ≤ 1 + ∫ x, exp (2 * (ω * (S x - m))) ∂μ := by
    have i4 : Integrable (fun x => 1 + exp (2 * (ω * (S x - m)))) μ := (integrable_const 1).add hE2
    have h := integral_mono hu2i i4 hu2
    rw [integral_add (integrable_const 1) hE2, integral_const, hone, one_smul] at h
    exact h
  have hcs := integral_mul_le_sqrt hfa2 hu2i hfu
  rw [hEx2] at hcs
  calc tv μ (tiltLaw μ fun x => ω * S x) ≤ 1 / 2 * ∫ x, |exp (ω * (S x - m) - L) - 1| ∂μ := htv
    _ ≤ 1 / 2 * ∫ x, |ω * (S x - m) - L| * u x ∂μ :=
        mul_le_mul_of_nonneg_left (integral_mono habs hfu hpt) (by norm_num)
    _ ≤ 1 / 2 * (√(ω ^ 2 * ∫ x, (S x - m) ^ 2 ∂μ + L ^ 2) * √(∫ x, u x ^ 2 ∂μ)) :=
        mul_le_mul_of_nonneg_left hcs (by norm_num)
    _ ≤ _ := by
        rw [← mul_assoc]
        exact mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt hEu2) (by positivity)

/-- **Core 29, Proposition 5.2(b).** For `ω ≥ 0` and `S ≤ M`, with `m = E S`,
`Δ = M - m` and `V = E(S - m)²`:
`TV(μ, μ^ω) ≤ (ω/2) e^{ωΔ} (E|S - m| + (ω/2) e^{ωΔ} V)`. -/
theorem tv_tilt_le_b (hSm : Measurable S) (hS : Integrable S μ) {ω : ℝ} (hω : 0 ≤ ω)
    (hV : Integrable (fun x => (S x - ∫ y, S y ∂μ) ^ 2) μ)
    (hE : Integrable (fun x => exp (ω * S x)) μ) {M : ℝ} (hM : ∀ x, S x ≤ M) :
    tv μ (tiltLaw μ fun x => ω * S x)
      ≤ ω / 2 * exp (ω * (M - ∫ y, S y ∂μ))
        * (∫ x, |S x - ∫ y, S y ∂μ| ∂μ
          + ω / 2 * exp (ω * (M - ∫ y, S y ∂μ)) * ∫ x, (S x - ∫ y, S y ∂μ) ^ 2 ∂μ) := by
  obtain ⟨hEy, hy0, hΛ0, htilt, hg1⟩ := tilt_setup hSm hS hE
  set m := ∫ y, S y ∂μ with hm
  set L := log (∫ x, exp (ω * (S x - m)) ∂μ) with hL
  have hone : μ.real univ = 1 := by simp
  have hym : Measurable fun x => ω * (S x - m) := measurable_const.mul (hSm.sub measurable_const)
  have hSc : Integrable (fun x => S x - m) μ := hS.sub (integrable_const m)
  have hmM : m ≤ M := by
    have h := integral_mono hS (integrable_const M) hM
    rwa [integral_const, hone, one_smul] at h
  have hyM : ∀ x, ω * (S x - m) ≤ ω * (M - m) := fun x =>
    mul_le_mul_of_nonneg_left (by linarith [hM x]) hω
  set D := exp (ω * (M - m)) with hD
  have hD1 : 1 ≤ D := Real.one_le_exp (mul_nonneg hω (by linarith))
  have hgm : Measurable fun x => exp (ω * (S x - m) - L) := (hym.sub measurable_const).exp
  have hgi : Integrable (fun x => exp (ω * (S x - m) - L)) μ :=
    (hEy.mul_const (exp (-L))).congr (ae_of_all _ fun x => by
      show exp (ω * (S x - m)) * exp (-L) = exp (ω * (S x - m) - L)
      rw [← Real.exp_add]
      congr 1)
  have htv := tv_withDensity_le hgm (fun x => (exp_pos _).le) hgi hg1
  rw [← htilt] at htv
  -- pointwise bounds
  have hmax : ∀ z, z ≤ ω * (M - m) → max 1 (exp z) ≤ D := fun z hz =>
    max_le hD1 (Real.exp_le_exp.2 hz)
  have hpt : ∀ x, |exp (ω * (S x - m) - L) - 1| ≤ D * (|ω * (S x - m)| + L) := fun x => by
    refine (abs_exp_sub_one_le _).trans ?_
    rw [mul_comm D]
    refine mul_le_mul ?_ (hmax _ (by linarith [hyM x])) (by positivity)
      (add_nonneg (abs_nonneg _) hΛ0)
    calc |ω * (S x - m) - L| ≤ |ω * (S x - m)| + |L| := abs_sub _ _
      _ = |ω * (S x - m)| + L := by rw [abs_of_nonneg hΛ0]
  have hq : ∀ x, exp (ω * (S x - m)) - 1 - ω * (S x - m) ≤ D * ω ^ 2 / 2 * (S x - m) ^ 2 :=
    fun x => by
      have h := exp_le_quad (ω * (S x - m))
      have h2 : (ω * (S x - m)) ^ 2 / 2 * max 1 (exp (ω * (S x - m)))
          ≤ (ω * (S x - m)) ^ 2 / 2 * D :=
        mul_le_mul_of_nonneg_left (hmax _ (hyM x)) (by positivity)
      have e : (ω * (S x - m)) ^ 2 / 2 * D = D * ω ^ 2 / 2 * (S x - m) ^ 2 := by ring
      linarith
  -- `Λ ≤ E e^y - 1 ≤ (D ω²/2) V`
  have hLle : L ≤ D * ω ^ 2 / 2 * ∫ x, (S x - m) ^ 2 ∂μ := by
    have hZpos : 0 < ∫ x, exp (ω * (S x - m)) ∂μ := by
      have hl : Integrable (fun x => 1 + ω * (S x - m)) μ :=
        (integrable_const 1).add (hSc.const_mul ω)
      have h := integral_mono hl hEy fun x => by
        linarith [Real.add_one_le_exp (ω * (S x - m))]
      rw [integral_add (integrable_const 1) (hSc.const_mul ω), integral_const, hone, one_smul,
        hy0] at h
      linarith
    have h1 : L ≤ ∫ x, exp (ω * (S x - m)) ∂μ - 1 := Real.log_le_sub_one_of_pos hZpos
    have hi0 : Integrable (fun x => exp (ω * (S x - m)) - 1) μ := hEy.sub (integrable_const 1)
    have hi1 : Integrable (fun x => exp (ω * (S x - m)) - 1 - ω * (S x - m)) μ :=
      hi0.sub (hSc.const_mul ω)
    have h2 := integral_mono hi1 (hV.const_mul (D * ω ^ 2 / 2)) hq
    rw [integral_sub hi0 (hSc.const_mul ω),
      integral_sub hEy (integrable_const 1), integral_const, hone, one_smul, hy0,
      integral_const_mul] at h2
    linarith
  -- assemble
  have habsy : Integrable (fun x => |ω * (S x - m)|) μ := (hSc.const_mul ω).abs
  have hrhs : Integrable (fun x => D * (|ω * (S x - m)| + L)) μ :=
    (habsy.add (integrable_const L)).const_mul D
  have habs : Integrable (fun x => |exp (ω * (S x - m) - L) - 1|) μ :=
    hrhs.mono' (continuous_abs.measurable.comp (hgm.sub measurable_const)).aestronglyMeasurable
      (ae_of_all _ fun x => by
      rw [Real.norm_eq_abs, abs_abs]
      exact hpt x)
  have hint : ∫ x, D * (|ω * (S x - m)| + L) ∂μ = D * (ω * ∫ x, |S x - m| ∂μ + L) := by
    rw [integral_const_mul, integral_add habsy (integrable_const L), integral_const, hone,
      one_smul]
    congr 2
    rw [← integral_const_mul]
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    show |ω * (S x - m)| = ω * |S x - m|
    rw [abs_mul, abs_of_nonneg hω]
  calc tv μ (tiltLaw μ fun x => ω * S x) ≤ 1 / 2 * ∫ x, |exp (ω * (S x - m) - L) - 1| ∂μ := htv
    _ ≤ 1 / 2 * ∫ x, D * (|ω * (S x - m)| + L) ∂μ :=
        mul_le_mul_of_nonneg_left (integral_mono habs hrhs hpt) (by norm_num)
    _ = 1 / 2 * (D * (ω * ∫ x, |S x - m| ∂μ + L)) := by rw [hint]
    _ ≤ 1 / 2 * (D * (ω * ∫ x, |S x - m| ∂μ + D * ω ^ 2 / 2 * ∫ x, (S x - m) ^ 2 ∂μ)) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (by linarith) (by linarith))
          (by norm_num)
    _ = _ := by ring

end StatFoundations
