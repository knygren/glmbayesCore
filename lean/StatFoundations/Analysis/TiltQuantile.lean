module

public import Mathlib.Analysis.Convex.Continuous
public import Mathlib.Analysis.Convex.Slope
public import Mathlib.Analysis.Calculus.Deriv.Slope
public import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
public import Mathlib.MeasureTheory.Group.LIntegral
public import Mathlib.MeasureTheory.Measure.Interval
public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
public import StatFoundations.Analysis.ConvexGrowth

/-!
# Quantiles of one-dimensional exponential tilts (Core 29, Lemma A.3)

Let `g_s ∝ e^{sw - U(w)}` on `ℝ`, with `U - (κ/2)w²` convex and `κ > 0`, and
let `w_u(s)` be its `u`-quantile, `0 < u < 1`. Core 29's **Lemma A.3**
states `0 ≤ ∂_s w_u ≤ 1/κ`. Here:

* `tiltQuantile_mono_lipschitz`: for `s ≤ s'`,
  `w_u(s) ≤ w_u(s') ≤ w_u(s) + (s' - s)/κ`. This is the form the coupling
  of Theorem 3.1(1) uses (it gives `w_u(s') - w_u(s) = D (s' - s)` with
  `0 ≤ D ≤ 1/κ`), and it needs no differentiability;
* `tiltQuantile_deriv`: hence, wherever `s ↦ w_u(s)` has a derivative `D`,
  `0 ≤ D ≤ 1/κ`, which is Core 29's statement.

**Proof.** Core 29 differentiates the distribution function in `s`. We use
the equivalent stochastic-order form, which avoids differentiating under the
integral. If two densities `f, h` satisfy `f(t)h(t') ≤ h(t)f(t')` for
`t ≤ x < t'`, then `F_f(x) ≥ F_h(x)` (`cdf_le_of_tp2`), so the quantiles
are ordered (`densQuantile_le_add`). For the tilts:

* `g_{s'}(t) g_s(t') ≤ g_s(t) g_{s'}(t')` for `t ≤ t'`, since the ratio
  `g_{s'}/g_s ∝ e^{(s' - s)w}` is increasing (`tilt_tp2_mono`): the quantile
  is non-decreasing in `s`;
* with `δ = (s' - s)/κ`, the density `h(w) = g_{s'}(w + δ)` of `W' - δ`
  satisfies `g_s(t) h(t') ≤ h(t) g_s(t')` (`tilt_tp2_shift`), because
  `log(h/g_s)` is `-(V(w + δ) - V(w))` plus a constant, with `V = U - κw²/2`
  convex, and the increments of a convex function are non-decreasing
  (`ConvexOn.incr_mono`): so `W' - δ` is stochastically below `W`.

On the way: `g_s` has a finite, positive integral (`lintegral_tilt_lt_top`,
`lintegral_tilt_ne_zero`).

**Quantile.** `densQuantile f u = inf{x : ∫_{(-∞,x]} f ≥ u ∫ f}`, the lower
quantile of the normalized density `f / ∫ f`.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory Set Filter
open scoped ENNReal Topology

namespace StatFoundations

/-! ### Quantiles and stochastic order -/

/-- The lower `u`-quantile of the law with (unnormalized) density `f` on `ℝ`:
`inf{x : ∫_{(-∞,x]} f ≥ u ∫ f}`. -/
noncomputable def densQuantile (f : ℝ → ℝ≥0∞) (u : ℝ) : ℝ :=
  sInf {x | ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic x, f t}

theorem lintegral_Iic_tendsto_atTop {f : ℝ → ℝ≥0∞} :
    Tendsto (fun x => ∫⁻ t in Iic x, f t) atTop (𝓝 (∫⁻ t, f t)) := by
  have h := tendsto_measure_Iic_atTop (volume.withDensity f)
  rw [withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ] at h
  exact h.congr fun x => withDensity_apply _ measurableSet_Iic

theorem lintegral_Iic_tendsto_atBot {f : ℝ → ℝ≥0∞} (hfin : ∫⁻ t, f t ≠ ⊤) :
    Tendsto (fun x => ∫⁻ t in Iic x, f t) atBot (𝓝 0) := by
  have h := tendsto_measure_iInter_atBot (μ := volume.withDensity f) (s := Iic)
    (fun _ => measurableSet_Iic.nullMeasurableSet) (fun _ _ h => Iic_subset_Iic.2 h)
    ⟨0, by
      show volume.withDensity f (Iic (0 : ℝ)) ≠ ⊤
      rw [withDensity_apply _ measurableSet_Iic]
      exact ne_top_of_le_ne_top hfin (setLIntegral_le_lintegral _ _)⟩
  have hI : (⋂ x : ℝ, Iic x) = ∅ := by
    ext t
    simp only [mem_iInter, mem_Iic, mem_empty_iff_false, iff_false, not_forall, not_le]
    exact ⟨t - 1, by linarith⟩
  rw [hI, measure_empty] at h
  exact h.congr fun x => withDensity_apply _ measurableSet_Iic

/-- **Two-point condition, integrated.** If `f(t)g(t') ≤ g(t)f(t')` whenever
`t ≤ x < t'`, then `(∫_{≤x} f)(∫_{>x} g) ≤ (∫_{≤x} g)(∫_{>x} f)`. -/
theorem lintegral_Iic_mul_Ioi_le {f g : ℝ → ℝ≥0∞} (hf : Measurable f) (hg : Measurable g)
    (x : ℝ) (h : ∀ t ≤ x, ∀ t', x < t' → f t * g t' ≤ g t * f t') :
    (∫⁻ t in Iic x, f t) * ∫⁻ t in Ioi x, g t ≤ (∫⁻ t in Iic x, g t) * ∫⁻ t in Ioi x, f t := by
  rw [← lintegral_mul_const _ hf, ← lintegral_mul_const _ hg]
  refine setLIntegral_mono' measurableSet_Iic fun t ht => ?_
  rw [← lintegral_const_mul _ hg, ← lintegral_const_mul _ hf]
  exact setLIntegral_mono' measurableSet_Ioi fun t' ht' => h t ht t' ht'

/-- **Stochastic order from the two-point condition.** Under the condition of
`lintegral_Iic_mul_Ioi_le`, the distribution function of `f` lies above that
of `h`: `F_f(x) ∫h ≥ ...`, in the product form
`(∫_{≤x} f)(∫ h) ≤ (∫_{≤x} h)(∫ f)`. -/
theorem cdf_le_of_tp2 {f h : ℝ → ℝ≥0∞} (hf : Measurable f) (hh : Measurable h) (x : ℝ)
    (htp : ∀ t ≤ x, ∀ t', x < t' → f t * h t' ≤ h t * f t') :
    (∫⁻ t in Iic x, f t) * ∫⁻ t, h t ≤ (∫⁻ t in Iic x, h t) * ∫⁻ t, f t := by
  have eh : ∫⁻ t, h t = (∫⁻ t in Iic x, h t) + ∫⁻ t in Ioi x, h t := by
    rw [← compl_Iic, lintegral_add_compl _ measurableSet_Iic]
  have ef : ∫⁻ t, f t = (∫⁻ t in Iic x, f t) + ∫⁻ t in Ioi x, f t := by
    rw [← compl_Iic, lintegral_add_compl _ measurableSet_Iic]
  rw [eh, ef, mul_add, mul_add]
  exact add_le_add (le_of_eq (mul_comm _ _)) (lintegral_Iic_mul_Ioi_le hf hh x htp)

/-- **Quantiles under stochastic order.** If `F_f(x) ≤ F_g(x + δ)` for every
`x` (in product form), then `q_g(u) ≤ q_f(u) + δ`. -/
theorem densQuantile_le_add {f g : ℝ → ℝ≥0∞}
    (hf0 : ∫⁻ t, f t ≠ 0) (hfT : ∫⁻ t, f t ≠ ⊤) (hg0 : ∫⁻ t, g t ≠ 0) (hgT : ∫⁻ t, g t ≠ ⊤)
    {δ : ℝ}
    (hfg : ∀ x, (∫⁻ t in Iic x, f t) * ∫⁻ t, g t ≤ (∫⁻ t in Iic (x + δ), g t) * ∫⁻ t, f t)
    {u : ℝ} (hu0 : 0 < u) (hu1 : u < 1) :
    densQuantile g u ≤ densQuantile f u + δ := by
  have hu1' : ENNReal.ofReal u < 1 := ENNReal.ofReal_lt_one.2 hu1
  have hu0' : ENNReal.ofReal u ≠ 0 := (ENNReal.ofReal_pos.2 hu0).ne'
  -- the set defining `q_f` is nonempty
  have hne : {x | ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic x, f t}.Nonempty := by
    have hlt : ENNReal.ofReal u * ∫⁻ t, f t < ∫⁻ t, f t := by
      simpa using (ENNReal.mul_lt_mul_iff_left hf0 hfT).2 hu1'
    obtain ⟨x, hx⟩ := ((tendsto_order.1 (lintegral_Iic_tendsto_atTop (f := f))).1 _ hlt).exists
    exact ⟨x, hx.le⟩
  -- the set defining `q_g` is bounded below
  have hbdd : BddBelow {x | ENNReal.ofReal u * ∫⁻ t, g t ≤ ∫⁻ t in Iic x, g t} := by
    have hpos : 0 < ENNReal.ofReal u * ∫⁻ t, g t := ENNReal.mul_pos hu0' hg0
    obtain ⟨x0, hx0⟩ := ((tendsto_order.1 (lintegral_Iic_tendsto_atBot hgT)).2 _ hpos).exists
    refine ⟨x0, fun x (hx : ENNReal.ofReal u * ∫⁻ t, g t ≤ ∫⁻ t in Iic x, g t) => ?_⟩
    by_contra hlt
    have hmono : ∫⁻ t in Iic x, g t ≤ ∫⁻ t in Iic x0, g t :=
      lintegral_mono_set (Iic_subset_Iic.2 (not_le.1 hlt).le)
    exact absurd (hx.trans hmono) (not_le.2 hx0)
  -- a point of the `f`-set, moved by `δ`, lies in the `g`-set
  have hsub : ∀ x, ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic x, f t →
      ENNReal.ofReal u * ∫⁻ t, g t ≤ ∫⁻ t in Iic (x + δ), g t := by
    intro x hx
    have h1 : ENNReal.ofReal u * (∫⁻ t, g t) * ∫⁻ t, f t
        ≤ (∫⁻ t in Iic (x + δ), g t) * ∫⁻ t, f t := by
      calc ENNReal.ofReal u * (∫⁻ t, g t) * ∫⁻ t, f t
          = ENNReal.ofReal u * (∫⁻ t, f t) * ∫⁻ t, g t := by ring
        _ ≤ (∫⁻ t in Iic x, f t) * ∫⁻ t, g t := by gcongr
        _ ≤ _ := hfg x
    exact (ENNReal.mul_le_mul_iff_left hf0 hfT).1 h1
  have hq : ∀ x ∈ {x | ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic x, f t},
      densQuantile g u - δ ≤ x := by
    intro x hx
    have h2 := csInf_le hbdd (hsub x hx)
    unfold densQuantile
    linarith
  have h3 := le_csInf hne hq
  unfold densQuantile at h3 ⊢
  linarith

/-! ### Translations -/

theorem setLIntegral_Iic_comp_add (g : ℝ → ℝ≥0∞) (x δ : ℝ) :
    ∫⁻ t in Iic x, g (t + δ) = ∫⁻ t in Iic (x + δ), g t := by
  rw [← lintegral_indicator measurableSet_Iic, ← lintegral_indicator measurableSet_Iic,
    ← lintegral_add_right_eq_self ((Iic (x + δ)).indicator g) δ]
  congr 1
  ext t
  simp only [indicator_apply, mem_Iic, add_le_add_iff_right]

/-! ### Convex increments -/

/-- **Increments of a convex function are non-decreasing**:
`V(t + δ) - V(t) ≤ V(t' + δ) - V(t')` for `t ≤ t'`, `δ ≥ 0`. -/
theorem ConvexOn.incr_mono {V : ℝ → ℝ} (hV : ConvexOn ℝ univ V) {t t' δ : ℝ} (htt : t ≤ t')
    (hδ : 0 ≤ δ) : V (t + δ) - V t ≤ V (t' + δ) - V t' := by
  rcases hδ.eq_or_lt with rfl | hδ
  · simp
  have hd : 0 < t' + δ - t := by linarith
  have h1 := hV.secant_mono (a := t) (x := t + δ) (y := t' + δ) (mem_univ _) (mem_univ _)
    (mem_univ _) (ne_of_gt (by linarith)) (ne_of_gt (by linarith)) (by linarith)
  have h2 := hV.secant_mono (a := t' + δ) (x := t) (y := t') (mem_univ _) (mem_univ _)
    (mem_univ _) (ne_of_lt (by linarith)) (ne_of_lt (by linarith)) htt
  rw [add_sub_cancel_left, div_le_div_iff₀ hδ hd] at h1
  have e1 : t - (t' + δ) = -(t' + δ - t) := by ring
  have e2 : t' - (t' + δ) = -δ := by ring
  rw [e1, e2, div_neg, div_neg, neg_le_neg_iff, div_le_div_iff₀ hδ hd] at h2
  nlinarith [h1, h2, hd]

/-- A convex function on `ℝ` has a lower bound `m - L|w|`. -/
theorem ConvexOn.exists_ge_sub_abs {V : ℝ → ℝ} (hV : ConvexOn ℝ univ V) :
    ∃ m L : ℝ, 0 ≤ L ∧ ∀ w, m - L * |w| ≤ V w := by
  have h := hV.comp_linearMap (LinearMap.proj () : (Unit → ℝ) →ₗ[ℝ] ℝ)
  rw [preimage_univ] at h
  obtain ⟨m, L, hL, hml⟩ := ConvexOn.exists_ge_sub_norm (U := fun x : Unit → ℝ => V (x ())) h
  refine ⟨m, L, hL, fun w => ?_⟩
  have h1 : m - L * ‖(fun _ : Unit => w)‖ ≤ V w := hml fun _ => w
  have h2 : ‖(fun _ : Unit => w)‖ ≤ |w| :=
    (pi_norm_const_le w).trans (Real.norm_eq_abs w).le
  nlinarith [mul_le_mul_of_nonneg_left h2 hL]

/-! ### The tilts `g_s ∝ e^{sw - U(w)}` -/

/-- The tilted density `e^{sw - U(w)}`. -/
noncomputable def tiltDens (U : ℝ → ℝ) (s w : ℝ) : ℝ≥0∞ :=
  ENNReal.ofReal (Real.exp (s * w - U w))

/-- `w_u(s)`, the `u`-quantile of `g_s ∝ e^{sw - U(w)}`. -/
noncomputable def tiltQuantile (U : ℝ → ℝ) (s u : ℝ) : ℝ :=
  densQuantile (tiltDens U s) u

variable {U : ℝ → ℝ} {κ : ℝ}

theorem continuous_of_convexOn_sub_sq (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2) :
    Continuous U := by
  have h : Continuous fun w => U w - κ / 2 * w ^ 2 :=
    continuousOn_univ.1 (hU.continuousOn isOpen_univ)
  have h2 : Continuous fun w : ℝ => κ / 2 * w ^ 2 := by fun_prop
  exact (h.add h2).congr fun w => sub_add_cancel (U w) _

theorem measurable_tiltDens (hU : Continuous U) (s : ℝ) : Measurable (tiltDens U s) := by
  have hm : Measurable U := hU.measurable
  show Measurable fun w => ENNReal.ofReal (Real.exp (s * w - U w))
  fun_prop

/-- `∫ e^{sw - U(w)} < ∞`. -/
theorem lintegral_tilt_lt_top (hκ : 0 < κ) (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2)
    (s : ℝ) : ∫⁻ w, tiltDens U s w < ⊤ := by
  obtain ⟨m, L, hL, hml⟩ := ConvexOn.exists_ge_sub_abs hU
  have hb : ∀ w, s * w - U w ≤ (-m + (|s| + L) ^ 2 / κ) + -(κ / 4) * w ^ 2 := fun w => by
    have h1 : m - L * |w| ≤ U w - κ / 2 * w ^ 2 := hml w
    have h2 : s * w ≤ |s| * |w| := by rw [← abs_mul]; exact le_abs_self _
    have hk : κ * ((|s| + L) ^ 2 / κ) = (|s| + L) ^ 2 := mul_div_cancel₀ _ hκ.ne'
    have h4 : 0 ≤ κ ^ 2 / 4 * w ^ 2 - κ * (|s| + L) * |w| + (|s| + L) ^ 2 := by
      have h5 := sq_nonneg (κ / 2 * |w| - (|s| + L))
      have e : (κ / 2 * |w| - (|s| + L)) ^ 2
          = κ ^ 2 / 4 * |w| ^ 2 - κ * (|s| + L) * |w| + (|s| + L) ^ 2 := by ring
      rw [e, sq_abs] at h5
      exact h5
    have h6 : (|s| + L) * |w| ≤ (|s| + L) ^ 2 / κ + κ / 4 * w ^ 2 := by
      refine le_of_mul_le_mul_left ?_ hκ
      rw [mul_add, hk]
      nlinarith [h4]
    nlinarith [h1, h2, h6]
  have hint : Integrable fun w : ℝ =>
      Real.exp (-m + (|s| + L) ^ 2 / κ) * Real.exp (-(κ / 4) * w ^ 2) :=
    (integrable_exp_neg_mul_sq (by positivity)).const_mul _
  refine lt_of_le_of_lt (lintegral_mono fun w => ENNReal.ofReal_le_ofReal ?_) hint.lintegral_lt_top
  rw [← Real.exp_add]
  exact Real.exp_le_exp.2 (hb w)

/-- `∫ e^{sw - U(w)} > 0`. -/
theorem lintegral_tilt_ne_zero (hU : Continuous U) (s : ℝ) : ∫⁻ w, tiltDens U s w ≠ 0 := by
  rw [← pos_iff_ne_zero, lintegral_pos_iff_support (measurable_tiltDens hU s)]
  have hs : Function.support (tiltDens U s) = univ :=
    eq_univ_of_forall fun w => (ENNReal.ofReal_pos.2 (Real.exp_pos _)).ne'
  rw [hs]
  exact isOpen_univ.measure_pos _ univ_nonempty

/-- **The tilts are ordered in `s`:** `g_{s'}(t) g_s(t') ≤ g_s(t) g_{s'}(t')`
for `s ≤ s'`, `t ≤ t'`. -/
theorem tilt_tp2_mono {s s' : ℝ} (hss : s ≤ s') {t t' : ℝ} (htt : t ≤ t') :
    tiltDens U s' t * tiltDens U s t' ≤ tiltDens U s t * tiltDens U s' t' := by
  unfold tiltDens
  rw [← ENNReal.ofReal_mul (Real.exp_pos _).le, ← ENNReal.ofReal_mul (Real.exp_pos _).le,
    ← Real.exp_add, ← Real.exp_add]
  refine ENNReal.ofReal_le_ofReal (Real.exp_le_exp.2 ?_)
  nlinarith [mul_nonneg (sub_nonneg.2 hss) (sub_nonneg.2 htt)]

/-- **The shifted tilt lies below:** with `δ = (s' - s)/κ` and
`h(w) = g_{s'}(w + δ)`, `g_s(t) h(t') ≤ h(t) g_s(t')` for `t ≤ t'`. -/
theorem tilt_tp2_shift (hκ : 0 < κ) (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2)
    {s s' : ℝ} (hss : s ≤ s') {t t' : ℝ} (htt : t ≤ t') :
    tiltDens U s t * tiltDens U s' (t' + (s' - s) / κ)
      ≤ tiltDens U s' (t + (s' - s) / κ) * tiltDens U s t' := by
  have hδ0 : 0 ≤ (s' - s) / κ := div_nonneg (sub_nonneg.2 hss) hκ.le
  have hinc : (U (t + (s' - s) / κ) - κ / 2 * (t + (s' - s) / κ) ^ 2) - (U t - κ / 2 * t ^ 2)
      ≤ (U (t' + (s' - s) / κ) - κ / 2 * (t' + (s' - s) / κ) ^ 2)
        - (U t' - κ / 2 * t' ^ 2) :=
    ConvexOn.incr_mono hU htt hδ0
  have hδ : κ * ((s' - s) / κ) = s' - s := mul_div_cancel₀ _ hκ.ne'
  have h3 : κ * ((s' - s) / κ) * (t' - t) = (s' - s) * (t' - t) := by rw [hδ]
  unfold tiltDens
  rw [← ENNReal.ofReal_mul (Real.exp_pos _).le, ← ENNReal.ofReal_mul (Real.exp_pos _).le,
    ← Real.exp_add, ← Real.exp_add]
  refine ENNReal.ofReal_le_ofReal (Real.exp_le_exp.2 ?_)
  nlinarith [hinc, h3]

/-- **Core 29, Lemma A.3 (quantile Lipschitz bound), increment form.** For
`U - (κ/2)w²` convex, `κ > 0`, `0 < u < 1` and `s ≤ s'`:
`w_u(s) ≤ w_u(s') ≤ w_u(s) + (s' - s)/κ`. -/
theorem tiltQuantile_mono_lipschitz (hκ : 0 < κ)
    (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2) {u : ℝ} (hu0 : 0 < u) (hu1 : u < 1)
    {s s' : ℝ} (hss : s ≤ s') :
    tiltQuantile U s u ≤ tiltQuantile U s' u ∧
      tiltQuantile U s' u ≤ tiltQuantile U s u + (s' - s) / κ := by
  have hUc := continuous_of_convexOn_sub_sq hU
  have hm : ∀ r, Measurable (tiltDens U r) := measurable_tiltDens hUc
  have hT : ∀ r, ∫⁻ w, tiltDens U r w ≠ ⊤ := fun r => (lintegral_tilt_lt_top hκ hU r).ne
  have h0 : ∀ r, ∫⁻ w, tiltDens U r w ≠ 0 := lintegral_tilt_ne_zero hUc
  constructor
  · -- `W_s` is stochastically below `W_{s'}`
    have hcdf : ∀ x, (∫⁻ t in Iic x, tiltDens U s' t) * ∫⁻ t, tiltDens U s t
        ≤ (∫⁻ t in Iic (x + 0), tiltDens U s t) * ∫⁻ t, tiltDens U s' t := fun x => by
      rw [add_zero]
      exact cdf_le_of_tp2 (hm s') (hm s) x fun t ht t' ht' =>
        tilt_tp2_mono hss (ht.trans ht'.le)
    have h := densQuantile_le_add (h0 s') (hT s') (h0 s) (hT s) hcdf hu0 hu1
    rw [add_zero] at h
    exact h
  · -- `W_{s'} - δ` is stochastically below `W_s`
    have hhm : Measurable fun w => tiltDens U s' (w + (s' - s) / κ) :=
      (hm s').comp (measurable_id.add_const _)
    have hcdf : ∀ x, (∫⁻ t in Iic x, tiltDens U s t) * ∫⁻ t, tiltDens U s' t
        ≤ (∫⁻ t in Iic (x + (s' - s) / κ), tiltDens U s' t) * ∫⁻ t, tiltDens U s t :=
      fun x => by
        rw [← setLIntegral_Iic_comp_add,
          ← lintegral_add_right_eq_self (tiltDens U s') ((s' - s) / κ)]
        exact cdf_le_of_tp2 (hm s) hhm x fun t ht t' ht' =>
          tilt_tp2_shift hκ hU hss (ht.trans ht'.le)
    exact densQuantile_le_add (h0 s) (hT s) (h0 s') (hT s') hcdf hu0 hu1

/-- **Core 29, Lemma A.3, derivative form.** Wherever `s ↦ w_u(s)` has a
derivative `D`, `0 ≤ D ≤ 1/κ`. -/
theorem tiltQuantile_deriv (hκ : 0 < κ) (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2)
    {u : ℝ} (hu0 : 0 < u) (hu1 : u < 1) {s D : ℝ}
    (hd : HasDerivAt (fun r => tiltQuantile U r u) D s) : 0 ≤ D ∧ D ≤ 1 / κ := by
  -- the difference quotients lie in `[0, 1/κ]`
  have hq : ∀ a b : ℝ, a < b →
      0 ≤ (tiltQuantile U b u - tiltQuantile U a u) / (b - a) ∧
        (tiltQuantile U b u - tiltQuantile U a u) / (b - a) ≤ 1 / κ := by
    intro a b hab
    obtain ⟨h1, h2⟩ := tiltQuantile_mono_lipschitz hκ hU hu0 hu1 hab.le
    have hba : 0 < b - a := sub_pos.2 hab
    refine ⟨div_nonneg (sub_nonneg.2 h1) hba.le, ?_⟩
    rw [div_le_iff₀ hba]
    have e : (b - a) / κ = 1 / κ * (b - a) := by ring
    linarith
  have hb : ∀ r, r ≠ s → 0 ≤ slope (fun r => tiltQuantile U r u) s r ∧
      slope (fun r => tiltQuantile U r u) s r ≤ 1 / κ := by
    intro r hr
    rw [slope_def_field]
    show 0 ≤ (tiltQuantile U r u - tiltQuantile U s u) / (r - s) ∧
      (tiltQuantile U r u - tiltQuantile U s u) / (r - s) ≤ 1 / κ
    rcases lt_or_gt_of_ne hr with h | h
    · have e : (tiltQuantile U r u - tiltQuantile U s u) / (r - s)
          = (tiltQuantile U s u - tiltQuantile U r u) / (s - r) := by
        rw [div_eq_div_iff (sub_ne_zero.2 hr) (sub_ne_zero.2 hr.symm)]
        ring
      rw [e]
      exact hq r s h
    · exact hq s r h
  rw [hasDerivAt_iff_tendsto_slope] at hd
  have hev : ∀ᶠ r in 𝓝[≠] s, 0 ≤ slope (fun r => tiltQuantile U r u) s r ∧
      slope (fun r => tiltQuantile U r u) s r ≤ 1 / κ :=
    eventually_nhdsWithin_of_forall fun r hr => hb r hr
  exact ⟨ge_of_tendsto hd (hev.mono fun _ h => h.1), le_of_tendsto hd (hev.mono fun _ h => h.2)⟩

end StatFoundations
