module

public import StatFoundations.Analysis.QuantileLaw

/-!
# The moment generating function of a strongly log-concave law on `ℝ`

For `W ~ g_s ∝ e^{sw - U(w)}` with `U - κw²/2` convex, `κ > 0`:

`log E e^{W - EW} ≤ 1/(2κ)` (`tilt_mgf_le`).

This is the one-dimensional step of Core 29's **Lemma A.4(i)**
(`KL(μ_θ ‖ μ_θ') ≤ ½‖θ - θ'‖²_{K⁻¹}`): the KL divergence between two tilts is
`log E e^{aᵀ(β - Eβ)}` with `a = θ' - θ`, and `aᵀβ` is
`(aᵀK⁻¹a)⁻¹`-strongly log-concave (Lemma A.1).

**Proof, without differentiating under the integral.** All expectations are
taken through the quantile representation `W = w_U(s)`, `U ~ Unif(0,1)`
(`lintegral_tiltQuantile`). With `T(s) = ∫ e^{sw - U(w)}` and
`m(s) = E_s W`:

* `m` is non-decreasing and `1/κ`-Lipschitz (`tiltMean_le`, from
  Lemma A.3, pointwise in `u`);
* `log T(s + h) - log T(s) ≤ h m(s + h)` for `h ≥ 0` (`log_tiltZ_step`), from
  `T(s)/T(s+h) = E_{s+h} e^{-hW} ≥ e^{-h m(s+h)}` (`e^x ≥ 1 + x`);
* telescoping over `n` steps of length `1/n`,
  `log T(s+1) - log T(s) - m(s) ≤ (n+1)/(2nκ)`; let `n → ∞`.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory Set Filter
open scoped ENNReal Topology

namespace StatFoundations

variable {U : ℝ → ℝ} {κ : ℝ}

/-- `e^{hw} g_s(w) = g_{s+h}(w)`. -/
lemma ofReal_exp_mul_tiltDens (h s w : ℝ) :
    ENNReal.ofReal (Real.exp (h * w)) * tiltDens U s w = tiltDens U (s + h) w := by
  unfold tiltDens
  rw [← ENNReal.ofReal_mul (Real.exp_pos _).le, ← Real.exp_add]
  congr 2
  ring

/-- **Expectations under `g_s` through the quantile**:
`∫₀¹ g(w_u(s)) du = (∫ g · g_s) / ∫ g_s`. -/
theorem lintegral_tiltQuantile (hκ : 0 < κ)
    (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2) (s : ℝ) {g : ℝ → ℝ≥0∞}
    (hg : Measurable g) :
    ∫⁻ u in Ioo (0 : ℝ) 1, g (tiltQuantile U s u)
      = (∫⁻ w, tiltDens U s w)⁻¹ * ∫⁻ w, g w * tiltDens U s w := by
  have hUc := continuous_of_convexOn_sub_sq hU
  have hm : Measurable (tiltQuantile U s) :=
    measurable_densQuantile (measurable_tiltDens hUc s) (tiltDens_ne_zero s)
      (lintegral_tilt_lt_top hκ hU s).ne
  rw [← lintegral_map hg hm, map_tiltQuantile hκ hU s, lintegral_smul_measure, smul_eq_mul,
    lintegral_withDensity_eq_lintegral_mul _ (measurable_tiltDens hUc s) hg]
  congr 1
  exact lintegral_congr fun w => mul_comm _ _

/-- The normalizing constant `T(s) = ∫ e^{sw - U(w)}`, as a real number. -/
noncomputable def tiltZ (U : ℝ → ℝ) (s : ℝ) : ℝ := (∫⁻ w, tiltDens U s w).toReal

/-- The mean `m(s) = E_s W = ∫₀¹ w_u(s) du`. -/
noncomputable def tiltMean (U : ℝ → ℝ) (s : ℝ) : ℝ := ∫ u in Ioo (0 : ℝ) 1, tiltQuantile U s u

theorem tiltZ_pos (hκ : 0 < κ) (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2) (s : ℝ) :
    0 < tiltZ U s :=
  ENNReal.toReal_pos (lintegral_tilt_ne_zero (continuous_of_convexOn_sub_sq hU) s)
    (lintegral_tilt_lt_top hκ hU s).ne

theorem measurable_tiltQuantile_s (hκ : 0 < κ)
    (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2) (s : ℝ) :
    Measurable (tiltQuantile U s) :=
  measurable_densQuantile (measurable_tiltDens (continuous_of_convexOn_sub_sq hU) s)
    (tiltDens_ne_zero s) (lintegral_tilt_lt_top hκ hU s).ne

/-- `∫₀¹ e^{h w_u(s)} du = T(s + h) / T(s)`, in `ℝ≥0∞`. -/
theorem lintegral_exp_tiltQuantile (hκ : 0 < κ)
    (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2) (s h : ℝ) :
    ∫⁻ u in Ioo (0 : ℝ) 1, ENNReal.ofReal (Real.exp (h * tiltQuantile U s u))
      = (∫⁻ w, tiltDens U s w)⁻¹ * ∫⁻ w, tiltDens U (s + h) w := by
  have hg : Measurable fun w : ℝ => ENNReal.ofReal (Real.exp (h * w)) := by fun_prop
  rw [lintegral_tiltQuantile hκ hU s hg]
  simp only [ofReal_exp_mul_tiltDens]

theorem integrable_exp_tiltQuantile (hκ : 0 < κ)
    (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2) (s h : ℝ) :
    IntegrableOn (fun u => Real.exp (h * tiltQuantile U s u)) (Ioo (0 : ℝ) 1) := by
  have hm := measurable_tiltQuantile_s hκ hU s
  refine ⟨(by fun_prop : Measurable fun u => Real.exp (h * tiltQuantile U s u)).aestronglyMeasurable,
    (hasFiniteIntegral_iff_ofReal (ae_of_all _ fun u => (Real.exp_pos _).le)).2 ?_⟩
  rw [lintegral_exp_tiltQuantile hκ hU s h]
  exact ENNReal.mul_lt_top (ENNReal.inv_lt_top.2 (pos_iff_ne_zero.2
    (lintegral_tilt_ne_zero (continuous_of_convexOn_sub_sq hU) s))) (lintegral_tilt_lt_top hκ hU _)

/-- `∫₀¹ e^{h w_u(s)} du = T(s + h) / T(s)`. -/
theorem integral_exp_tiltQuantile (hκ : 0 < κ)
    (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2) (s h : ℝ) :
    ∫ u in Ioo (0 : ℝ) 1, Real.exp (h * tiltQuantile U s u) = tiltZ U (s + h) / tiltZ U s := by
  have hm := measurable_tiltQuantile_s hκ hU s
  rw [integral_eq_lintegral_of_nonneg_ae (ae_of_all _ fun u => (Real.exp_pos _).le)
    (by fun_prop : Measurable fun u => Real.exp (h * tiltQuantile U s u)).aestronglyMeasurable,
    lintegral_exp_tiltQuantile hκ hU s h, ENNReal.toReal_mul, ENNReal.toReal_inv, tiltZ, tiltZ,
    div_eq_inv_mul]

lemma abs_le_exp_add_exp_neg (x : ℝ) : |x| ≤ Real.exp x + Real.exp (-x) := by
  rcases le_total 0 x with h | h
  · rw [abs_of_nonneg h]
    linarith [Real.add_one_le_exp x, Real.exp_pos (-x)]
  · rw [abs_of_nonpos h]
    linarith [Real.add_one_le_exp (-x), Real.exp_pos x]

theorem integrable_tiltQuantile (hκ : 0 < κ)
    (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2) (s : ℝ) :
    IntegrableOn (tiltQuantile U s) (Ioo (0 : ℝ) 1) := by
  have hm := measurable_tiltQuantile_s hκ hU s
  have h1 := integrable_exp_tiltQuantile hκ hU s 1
  have h2 := integrable_exp_tiltQuantile hκ hU s (-1)
  refine Integrable.mono' (h1.add h2) hm.aestronglyMeasurable (ae_of_all _ fun u => ?_)
  simp only [Pi.add_apply, one_mul, neg_one_mul, Real.norm_eq_abs]
  exact abs_le_exp_add_exp_neg _

/-- **The mean is `1/κ`-Lipschitz** (Lemma A.3, integrated over `u`). -/
theorem tiltMean_le (hκ : 0 < κ) (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2)
    {s s' : ℝ} (hss : s ≤ s') : tiltMean U s' ≤ tiltMean U s + (s' - s) / κ := by
  have hc : ∫ _ in Ioo (0 : ℝ) 1, (s' - s) / κ = (s' - s) / κ := by
    rw [setIntegral_const]
    simp
  have hint : IntegrableOn (fun u => tiltQuantile U s u + (s' - s) / κ) (Ioo (0 : ℝ) 1) :=
    (integrable_tiltQuantile hκ hU s).add (integrableOn_const (by simp [Real.volume_Ioo]))
  have h := setIntegral_mono_on (integrable_tiltQuantile hκ hU s') hint measurableSet_Ioo
    fun u hu => (tiltQuantile_mono_lipschitz hκ hU hu.1 hu.2 hss).2
  rw [integral_add (integrable_tiltQuantile hκ hU s)
    (integrableOn_const (by simp [Real.volume_Ioo])), hc] at h
  exact h

/-- **One step**: `log T(s + h) - log T(s) ≤ h m(s + h)`. -/
theorem log_tiltZ_step (hκ : 0 < κ) (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2)
    (s h : ℝ) : Real.log (tiltZ U (s + h)) - Real.log (tiltZ U s) ≤ h * tiltMean U (s + h) := by
  set r := s + h with hr
  have hq := integrable_tiltQuantile hκ hU r
  have he := integrable_exp_tiltQuantile hκ hU r (-h)
  -- `E_r e^{-hW} = T(s)/T(r)`
  have hval : ∫ u in Ioo (0 : ℝ) 1, Real.exp (-h * tiltQuantile U r u) = tiltZ U s / tiltZ U r := by
    rw [integral_exp_tiltQuantile hκ hU r (-h), hr, add_neg_cancel_right]
  -- Jensen through `e^x ≥ 1 + x`
  have hJ : Real.exp (-h * tiltMean U r)
      ≤ ∫ u in Ioo (0 : ℝ) 1, Real.exp (-h * tiltQuantile U r u) := by
    set m := tiltMean U r with hm
    have hpt : ∀ u, Real.exp (-h * m) * (1 + h * m) + (-h * Real.exp (-h * m)) * tiltQuantile U r u
        ≤ Real.exp (-h * tiltQuantile U r u) := fun u => by
      have h1 := Real.add_one_le_exp (-h * (tiltQuantile U r u - m))
      have h2 : Real.exp (-h * tiltQuantile U r u)
          = Real.exp (-h * m) * Real.exp (-h * (tiltQuantile U r u - m)) := by
        rw [← Real.exp_add]; congr 1; ring
      rw [h2]
      nlinarith [mul_le_mul_of_nonneg_left h1 (Real.exp_pos (-h * m)).le]
    have hlin : IntegrableOn (fun u => Real.exp (-h * m) * (1 + h * m)
        + (-h * Real.exp (-h * m)) * tiltQuantile U r u) (Ioo (0 : ℝ) 1) :=
      (integrableOn_const (by simp [Real.volume_Ioo])).add (hq.const_mul _)
    have hmono := setIntegral_mono_on hlin he measurableSet_Ioo fun u _ => hpt u
    have hc : ∫ _ in Ioo (0 : ℝ) 1, Real.exp (-h * m) * (1 + h * m)
        = Real.exp (-h * m) * (1 + h * m) := by
      rw [setIntegral_const]
      simp
    rw [integral_add (integrableOn_const (by simp [Real.volume_Ioo])) (hq.const_mul _), hc,
      integral_const_mul,
      show ∫ u in Ioo (0 : ℝ) 1, tiltQuantile U r u = m from rfl] at hmono
    calc Real.exp (-h * m) = Real.exp (-h * m) * (1 + h * m) + -h * Real.exp (-h * m) * m := by ring
      _ ≤ _ := hmono
  rw [hval] at hJ
  have hpos := div_pos (tiltZ_pos hκ hU s) (tiltZ_pos hκ hU r)
  have h3 := (Real.le_log_iff_exp_le hpos).2 hJ
  rw [Real.log_div (tiltZ_pos hκ hU s).ne' (tiltZ_pos hκ hU r).ne'] at h3
  linarith

lemma sum_range_succ_cast (n : ℕ) : ∑ k ∈ Finset.range n, ((k : ℝ) + 1) = n * (n + 1) / 2 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, ih]
    push_cast
    ring

/-- **The telescoped bound**: for `n ≥ 1`,
`log T(s+1) - log T(s) - m(s) ≤ (n+1)/(2nκ)`. -/
theorem log_tiltZ_telescope (hκ : 0 < κ) (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2)
    (s : ℝ) {n : ℕ} (hn : 0 < n) :
    Real.log (tiltZ U (s + 1)) - Real.log (tiltZ U s) - tiltMean U s
      ≤ ((n : ℝ) + 1) / (2 * n * κ) := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  have hn0 : (n : ℝ) ≠ 0 := hn'.ne'
  have hκ0 : κ ≠ 0 := hκ.ne'
  set F : ℕ → ℝ := fun k : ℕ => Real.log (tiltZ U (s + (k : ℝ) / n)) with hF
  have htel : Real.log (tiltZ U (s + 1)) - Real.log (tiltZ U s)
      = ∑ k ∈ Finset.range n, (F (k + 1) - F k) := by
    rw [Finset.sum_range_sub, hF]
    simp only [Nat.cast_zero, zero_div, add_zero, div_self hn'.ne']
  have hstep : ∀ k : ℕ, F (k + 1) - F k
      ≤ 1 / n * (tiltMean U s + (((k : ℝ) + 1) / n) / κ) := by
    intro k
    have e : s + ((k + 1 : ℕ) : ℝ) / n = (s + (k : ℝ) / n) + 1 / n := by
      push_cast; ring
    have h1 := log_tiltZ_step hκ hU (s + (k : ℝ) / n) (1 / n)
    have h2 := tiltMean_le hκ hU (s := s) (s' := s + (k : ℝ) / n + 1 / n)
      (by have : (0 : ℝ) ≤ (k : ℝ) / n + 1 / n := by positivity
          linarith)
    have e2 : (s + (k : ℝ) / n + 1 / n - s) = ((k : ℝ) + 1) / n := by ring
    rw [e2] at h2
    simp only [hF, e]
    calc Real.log (tiltZ U (s + ↑k / ↑n + 1 / ↑n)) - Real.log (tiltZ U (s + ↑k / ↑n))
        ≤ 1 / n * tiltMean U (s + ↑k / ↑n + 1 / ↑n) := h1
      _ ≤ _ := by gcongr
  have hsum : ∑ k ∈ Finset.range n, 1 / (n : ℝ) * (tiltMean U s + (((k : ℝ) + 1) / n) / κ)
      = tiltMean U s + ((n : ℝ) + 1) / (2 * n * κ) := by
    have e : ∀ k : ℕ, 1 / (n : ℝ) * (tiltMean U s + (((k : ℝ) + 1) / n) / κ)
        = tiltMean U s / n + ((k : ℝ) + 1) * (1 / ((n : ℝ) ^ 2 * κ)) := fun k => by
      ring
    simp only [e]
    rw [Finset.sum_add_distrib, ← Finset.sum_mul, sum_range_succ_cast, Finset.sum_const,
      Finset.card_range, nsmul_eq_mul]
    field_simp
  have := (Finset.sum_le_sum fun k (_ : k ∈ Finset.range n) => hstep k)
  rw [← htel, hsum] at this
  linarith

/-- **The sub-Gaussian bound.** For `g_s ∝ e^{sw - U(w)}` with `U - κw²/2` convex,
`κ > 0`: `log E_s e^{W - E_s W} ≤ 1/(2κ)`, in the quantile representation
`log ∫₀¹ e^{w_u(s)} du - ∫₀¹ w_u(s) du ≤ 1/(2κ)`. -/
theorem tilt_mgf_le (hκ : 0 < κ) (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2)
    (s : ℝ) :
    Real.log (∫ u in Ioo (0 : ℝ) 1, Real.exp (tiltQuantile U s u))
      - ∫ u in Ioo (0 : ℝ) 1, tiltQuantile U s u ≤ 1 / (2 * κ) := by
  have e : ∫ u in Ioo (0 : ℝ) 1, Real.exp (tiltQuantile U s u) = tiltZ U (s + 1) / tiltZ U s := by
    rw [← integral_exp_tiltQuantile hκ hU s 1]
    simp only [one_mul]
  rw [e, Real.log_div (tiltZ_pos hκ hU _).ne' (tiltZ_pos hκ hU s).ne']
  change Real.log (tiltZ U (s + 1)) - Real.log (tiltZ U s) - tiltMean U s ≤ 1 / (2 * κ)
  have hb : ∀ n : ℕ, Real.log (tiltZ U (s + 1)) - Real.log (tiltZ U s) - tiltMean U s
      ≤ 1 / (2 * κ) + 1 / (2 * κ) * (1 / ((n : ℝ) + 1)) := fun n => by
    have h := log_tiltZ_telescope hκ hU s (n := n + 1) (Nat.succ_pos n)
    have hn1 : (n : ℝ) + 1 ≠ 0 := by positivity
    have hκ0 : κ ≠ 0 := hκ.ne'
    have e2 : (((n + 1 : ℕ) : ℝ) + 1) / (2 * ((n + 1 : ℕ) : ℝ) * κ)
        = 1 / (2 * κ) + 1 / (2 * κ) * (1 / ((n : ℝ) + 1)) := by
      push_cast
      field_simp
    rw [e2] at h
    exact h
  have ht := ((tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ)).const_mul (1 / (2 * κ))).const_add
    (1 / (2 * κ))
  rw [mul_zero, add_zero] at ht
  exact ge_of_tendsto' ht hb

end StatFoundations
