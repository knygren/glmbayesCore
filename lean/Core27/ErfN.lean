import Core27.Defs

/-!
# Core 27, Layer 1: the generalized error function and Remark 2

Plan items 1.1–1.3 (`PLAN.md`):

* basic properties of `erfN`: nonnegative integrand, continuity,
  `erfN n 0 = 0`, monotone;
* the denominator in closed form, `∫₀^∞ e^{-u²}u^{n-1}du = Γ(n/2)/2`, from
  Mathlib's `integral_rpow_mul_exp_neg_rpow`;
* **Remark 2**: `erfₙ(x₁) - erfₙ(x₂) ≤ (x₁ - x₂) cₙ` and `erfₙ(x) ≤ x cₙ`.

No measure theory beyond one-dimensional integrals, and no assumptions
(`ASSUMPTIONS.md` F-list) are used.
-/

open Real MeasureTheory Set

namespace Core27

lemma one_le_natCast {n : ℕ} (hn : 1 ≤ n) : (1 : ℝ) ≤ n := by exact_mod_cast hn

lemma erfIntegrand_nonneg (n : ℕ) {u : ℝ} (hu : 0 ≤ u) : 0 ≤ erfIntegrand n u := by
  unfold erfIntegrand
  exact mul_nonneg (Real.rpow_nonneg hu _) (Real.exp_pos _).le

lemma erfIntegrand_continuous {n : ℕ} (hn : 1 ≤ n) : Continuous (erfIntegrand n) := by
  have hq : (0 : ℝ) ≤ (n : ℝ) - 1 := by linarith [one_le_natCast hn]
  have h1 : Continuous fun u : ℝ => u ^ ((n : ℝ) - 1) := Real.continuous_rpow_const hq
  have h2 : Continuous fun u : ℝ => u ^ (2 : ℝ) := Real.continuous_rpow_const (by norm_num)
  unfold erfIntegrand
  exact h1.mul (Real.continuous_exp.comp h2.neg)

/-- The denominator of Definition 1 in closed form: `Γ(n/2)/2`. -/
theorem erfDen_eq {n : ℕ} (hn : 1 ≤ n) : erfDen n = (1 / 2) * Real.Gamma ((n : ℝ) / 2) := by
  have hq : (-1 : ℝ) < (n : ℝ) - 1 := by linarith [one_le_natCast hn]
  have h := integral_rpow_mul_exp_neg_rpow (p := (2 : ℝ)) (q := (n : ℝ) - 1) two_pos hq
  unfold erfDen erfIntegrand
  rw [h, show ((n : ℝ) - 1 + 1) / 2 = (n : ℝ) / 2 by ring]

theorem erfDen_pos {n : ℕ} (hn : 1 ≤ n) : 0 < erfDen n := by
  rw [erfDen_eq hn]
  have : (0 : ℝ) < (n : ℝ) / 2 := div_pos (by linarith [one_le_natCast hn]) two_pos
  exact mul_pos (by norm_num) (Real.Gamma_pos_of_pos this)

@[simp] theorem erfN_zero (n : ℕ) : erfN n 0 = 0 := by
  simp [erfN]

/-- `erfN n` is nondecreasing on `[0, ∞)`. -/
theorem erfN_mono {n : ℕ} (hn : 1 ≤ n) {x y : ℝ} (hx : 0 ≤ x) (hxy : x ≤ y) :
    erfN n x ≤ erfN n y := by
  have hc := erfIntegrand_continuous hn
  have hsub : (∫ u in (0 : ℝ)..y, erfIntegrand n u) - (∫ u in (0 : ℝ)..x, erfIntegrand n u)
      = ∫ u in x..y, erfIntegrand n u :=
    intervalIntegral.integral_interval_sub_left (hc.intervalIntegrable 0 y)
      (hc.intervalIntegrable 0 x)
  have hnn : 0 ≤ ∫ u in x..y, erfIntegrand n u :=
    intervalIntegral.integral_nonneg hxy (fun u hu => erfIntegrand_nonneg n (hx.trans hu.1))
  unfold erfN
  exact div_le_div_of_nonneg_right (by linarith) (erfDen_pos hn).le

/-- A scalar inequality behind Remark 2: for `k, t ≥ 0`,
`t^k e^{-t} ≤ k^k e^{-k}`. For `t, k > 0` this is `log y ≤ y - 1` with
`y = t/k`. -/
lemma rpow_mul_exp_neg_le {k t : ℝ} (hk : 0 ≤ k) (ht : 0 ≤ t) :
    t ^ k * exp (-t) ≤ k ^ k * exp (-k) := by
  rcases hk.eq_or_lt with rfl | hk
  · simp only [Real.rpow_zero, one_mul, neg_zero, Real.exp_zero]
    exact Real.exp_le_one_iff.mpr (by linarith)
  rcases ht.eq_or_lt with rfl | ht
  · rw [Real.zero_rpow hk.ne', zero_mul]
    positivity
  have hL : 0 < t ^ k * exp (-t) := by positivity
  have hR : 0 < k ^ k * exp (-k) := by positivity
  have hk0 : k ≠ 0 := hk.ne'
  rw [← Real.log_le_log_iff hL hR,
    Real.log_mul (x := t ^ k) (y := exp (-t)) (by positivity) (by positivity),
    Real.log_mul (x := k ^ k) (y := exp (-k)) (by positivity) (by positivity),
    Real.log_rpow ht, Real.log_rpow hk, Real.log_exp, Real.log_exp]
  have h := Real.log_le_sub_one_of_pos (div_pos ht hk)
  rw [Real.log_div ht.ne' hk.ne'] at h
  have h' : k * (log t - log k) ≤ k * (t / k - 1) := mul_le_mul_of_nonneg_left h hk.le
  have e : k * (t / k - 1) = t - k := by field_simp
  linarith

/-- The integrand of Definition 1 is at most `erfMax n` on `[0, ∞)`
(Remark 2: the maximum is at `u* = √((n-1)/2)`). -/
lemma erfIntegrand_le {n : ℕ} (hn : 1 ≤ n) {u : ℝ} (hu : 0 ≤ u) :
    erfIntegrand n u ≤ erfMax n := by
  have hk : (0 : ℝ) ≤ ((n : ℝ) - 1) / 2 := by linarith [one_le_natCast hn]
  have ht : (0 : ℝ) ≤ u ^ (2 : ℝ) := Real.rpow_nonneg hu _
  have key := rpow_mul_exp_neg_le hk ht
  have hrw : u ^ ((n : ℝ) - 1) = (u ^ (2 : ℝ)) ^ (((n : ℝ) - 1) / 2) := by
    rw [← Real.rpow_mul hu]
    congr 1
    ring
  unfold erfIntegrand erfMax
  rw [hrw]
  exact key

/-- **Remark 2** (Lipschitz form): for `x₁ ≥ x₂ ≥ 0`,
`erfₙ(x₁) - erfₙ(x₂) ≤ (x₁ - x₂) cₙ`, with
`cₙ = e^{-(n-1)/2}[√((n-1)/2)]^{n-1} / ∫₀^∞ e^{-u²}u^{n-1}du`.
Here `n` is the index of the error function. -/
theorem remark2 {n : ℕ} (hn : 1 ≤ n) {x₁ x₂ : ℝ} (h0 : 0 ≤ x₂) (h12 : x₂ ≤ x₁) :
    erfN n x₁ - erfN n x₂ ≤ (x₁ - x₂) * erfConst n := by
  have hc := erfIntegrand_continuous hn
  have hden := erfDen_pos hn
  have hsub : (∫ u in (0 : ℝ)..x₁, erfIntegrand n u) - (∫ u in (0 : ℝ)..x₂, erfIntegrand n u)
      = ∫ u in x₂..x₁, erfIntegrand n u :=
    intervalIntegral.integral_interval_sub_left (hc.intervalIntegrable 0 x₁)
      (hc.intervalIntegrable 0 x₂)
  have hbound : (∫ u in x₂..x₁, erfIntegrand n u) ≤ ∫ _ in x₂..x₁, erfMax n :=
    intervalIntegral.integral_mono_on h12 (hc.intervalIntegrable x₂ x₁) intervalIntegrable_const
      (fun u hu => erfIntegrand_le hn (h0.trans hu.1))
  rw [intervalIntegral.integral_const, smul_eq_mul] at hbound
  unfold erfN erfConst
  rw [← sub_div, hsub, div_le_iff₀ hden]
  calc (∫ u in x₂..x₁, erfIntegrand n u) ≤ (x₁ - x₂) * erfMax n := hbound
    _ = (x₁ - x₂) * (erfMax n / erfDen n) * erfDen n := by
      rw [mul_assoc, div_mul_cancel₀ _ hden.ne']

/-- **Remark 2** (bound form): `erfₙ(x) ≤ x cₙ` for `x ≥ 0`. -/
theorem remark2_bound {n : ℕ} (hn : 1 ≤ n) {x : ℝ} (hx : 0 ≤ x) :
    erfN n x ≤ x * erfConst n := by
  simpa using remark2 hn (le_refl 0) hx

/-- The constant `cₙ` in the Γ form the code uses
(`2 e^{-m/2} (m/2)^{m/2} / Γ((m+1)/2)` with `m = n - 1`, plan item 1.3). -/
theorem erfConst_eq {n : ℕ} (hn : 1 ≤ n) :
    erfConst n = 2 * erfMax n / Real.Gamma ((n : ℝ) / 2) := by
  unfold erfConst
  rw [erfDen_eq hn]
  ring

end Core27
