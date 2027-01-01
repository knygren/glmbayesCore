module

public import TwoBlockGibbs.GaussianTarget.Remark2

/-!
# Core 27, Layer 1: envelopes

Plan items 1.4, 1.6 and 1.7 (`PLAN.md`):

* **Remarks 4 and 18, with Remark 2 at index 1**: `erf₁(z) ≤ (2/√π) z`, and
  the mean-term envelope `erf₁(½ λ^l √D₀ / √2) ≤ λ^l √(D₀/(2π))`.
  Core 27's displays write the constant with the dimension `n`; the error
  function here is `erf₁`, so Remark 2 applies with index 1
  (`ASSUMPTIONS.md` §4).
* **Remark 5**: `dᵢ ≤ (√r - 1/√r) √(m/2) c_m`, with `m = n + 1 - i`.
* **Remark 17**: the identity for `√r - 1/√r` and the bound by
  `a^{2l} / (√(1-a²) √(1-b²))`.

Item 1.5 (`c₁` is optimal) is not yet included.
-/

@[expose] public section

open Real

open StatFoundations

namespace TwoBlockGibbs.GaussianTarget

/-! ### Remarks 4 and 18 (index 1) -/

theorem erfMax_one : erfMax 1 = 1 := by
  norm_num [erfMax]

/-- `c₁ = 2/√π`. -/
theorem erfConst_one : erfConst 1 = 2 / √π := by
  rw [erfConst_eq le_rfl, erfMax_one,
    show ((1 : ℕ) : ℝ) / 2 = 1 / 2 by norm_num, Real.Gamma_one_half_eq]
  ring

/-- **Remark 4**, with Remark 2 at index 1: `erf₁(z) ≤ (2/√π) z` for `z ≥ 0`. -/
theorem remark4 {z : ℝ} (hz : 0 ≤ z) : erfN 1 z ≤ 2 / √π * z := by
  have h := remark2_bound (n := 1) le_rfl hz
  rwa [erfConst_one, mul_comm] at h

/-- **Remark 18**, with Remark 2 at index 1: the mean term of Theorem 3 is at
most `λ^l √(D₀/(2π))`. This is the form `two_block_tv_bound()` uses for
`method = "corollary1"`. -/
theorem remark18 {lam D₀ : ℝ} (hlam : 0 ≤ lam) (l : ℕ) :
    erfN 1 (1 / 2 * lam ^ l * √D₀ / √2) ≤ lam ^ l * √(D₀ / (2 * π)) := by
  have hz : 0 ≤ 1 / 2 * lam ^ l * √D₀ / √2 := by positivity
  have h := remark4 hz
  have h2 : (0 : ℝ) < √2 := by positivity
  have hpi : (0 : ℝ) < √π := by positivity
  have h2' : √2 ≠ 0 := h2.ne'
  have hpi' : √π ≠ 0 := hpi.ne'
  have e : 2 / √π * (1 / 2 * lam ^ l * √D₀ / √2) = lam ^ l * √(D₀ / (2 * π)) := by
    rw [Real.sqrt_div' D₀ (by positivity : (0 : ℝ) ≤ 2 * π),
      Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 2) π]
    field_simp
  linarith

/-! ### Remark 5 -/

/-- **Remark 5**: for `m ≥ 1` and `r > 1`,
`dTerm m r ≤ (√r - 1/√r) · √(m/2) · c_m`. Here `m = n + 1 - i` is both the
dimension in Lemma 2's term and the index of its error function, so
Remark 2 applies with index `m`. -/
theorem remark5 {m : ℕ} (hm : 1 ≤ m) {r : ℝ} (hr : 1 < r) :
    dTerm m r ≤ (√r - 1 / √r) * √((m : ℝ) / 2) * erfConst m := by
  have hr0 : 0 < r := by linarith
  have hr1 : 0 < r - 1 := by linarith
  have hr0' : r ≠ 0 := hr0.ne'
  have hr1' : r - 1 ≠ 0 := hr1.ne'
  have hM : (0 : ℝ) ≤ (m : ℝ) / 2 := by positivity
  have hlog1 := Real.log_le_sub_one_of_pos hr0
  have hlog2 := Real.one_sub_inv_le_log_of_pos hr0
  -- Upper argument: r/(r-1) · (m ln r / 2) ≤ r · m/2, from ln r ≤ r - 1.
  have hup : r / (r - 1) * ((m : ℝ) * log r / 2) ≤ r * ((m : ℝ) / 2) := by
    rw [div_mul_eq_mul_div, div_le_iff₀ hr1]
    have := mul_le_mul_of_nonneg_left hlog1 (by positivity : (0 : ℝ) ≤ r * ((m : ℝ) / 2))
    linarith
  -- Lower argument: m/2 / r ≤ 1/(r-1) · (m ln r / 2), from 1 - 1/r ≤ ln r.
  have key : r - 1 ≤ r * log r := by
    have := mul_le_mul_of_nonneg_left hlog2 hr0.le
    rw [mul_sub, mul_one, mul_inv_cancel₀ hr0'] at this
    linarith
  have hlow : (m : ℝ) / 2 / r ≤ 1 / (r - 1) * ((m : ℝ) * log r / 2) := by
    have e1 : (m : ℝ) / 2 / r = (m : ℝ) / 2 * (r - 1) / (r * (r - 1)) := by
      field_simp
    have e2 : 1 / (r - 1) * ((m : ℝ) * log r / 2) = (m : ℝ) / 2 * (r * log r) / (r * (r - 1)) := by
      field_simp
    rw [e1, e2]
    exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left key hM) (mul_pos hr0 hr1).le
  -- The two arguments of Remark 2, ordered.
  have hord : (m : ℝ) / 2 / r ≤ r * ((m : ℝ) / 2) := by
    rw [div_le_iff₀ hr0]
    nlinarith [mul_nonneg hM (by nlinarith : (0 : ℝ) ≤ r * r - 1)]
  have hhi := erfN_mono hm (Real.sqrt_nonneg _) (Real.sqrt_le_sqrt hup)
  have hlo := erfN_mono hm (Real.sqrt_nonneg _) (Real.sqrt_le_sqrt hlow)
  have hlip := remark2 hm (Real.sqrt_nonneg _) (Real.sqrt_le_sqrt hord)
  have hsq : √(r * ((m : ℝ) / 2)) - √((m : ℝ) / 2 / r) = (√r - 1 / √r) * √((m : ℝ) / 2) := by
    rw [Real.sqrt_mul hr0.le, Real.sqrt_div' _ hr0.le]
    ring
  unfold dTerm
  simp only [hr, ↓reduceIte]
  calc erfN m (√(r / (r - 1) * ((m : ℝ) * log r / 2)))
        - erfN m (√(1 / (r - 1) * ((m : ℝ) * log r / 2)))
      ≤ erfN m (√(r * ((m : ℝ) / 2))) - erfN m (√((m : ℝ) / 2 / r)) := by linarith
    _ ≤ (√(r * ((m : ℝ) / 2)) - √((m : ℝ) / 2 / r)) * erfConst m := hlip
    _ = (√r - 1 / √r) * √((m : ℝ) / 2) * erfConst m := by rw [hsq]

/-! ### Remark 17 -/

/-- If `0 ≤ a ≤ c`, `0 < d ≤ b`, then `a/b ≤ c/d`. -/
lemma frac_le_frac {a b c d : ℝ} (hac : a ≤ c) (hc : 0 ≤ c) (hd : 0 < d) (hdb : d ≤ b) :
    a / b ≤ c / d := by
  have hb : 0 < b := lt_of_lt_of_le hd hdb
  rw [div_le_iff₀ hb]
  have h1 : 1 ≤ b / d := (one_le_div hd).mpr hdb
  calc a ≤ c := hac
    _ = c * 1 := (mul_one c).symm
    _ ≤ c * (b / d) := mul_le_mul_of_nonneg_left h1 hc
    _ = c / d * b := by ring

/-- **Remark 17** (identity): with `a' = aᵢ^{2l}`, `b' = aᵢ₋₁^{2l}` and
`r = (1 - b')/(1 - a')` (Remark 11),
`√r - 1/√r = (a' - b') / (√(1 - a') √(1 - b'))`. -/
theorem remark17_identity {a' b' : ℝ} (hba : b' ≤ a') (ha : a' < 1) :
    √((1 - b') / (1 - a')) - 1 / √((1 - b') / (1 - a'))
      = (a' - b') / (√(1 - a') * √(1 - b')) := by
  have hA : 0 < 1 - a' := by linarith
  have hB : 0 < 1 - b' := by linarith
  have sA : √(1 - a') ≠ 0 := (Real.sqrt_pos.mpr hA).ne'
  have sB : √(1 - b') ≠ 0 := (Real.sqrt_pos.mpr hB).ne'
  have eA := Real.mul_self_sqrt hA.le
  have eB := Real.mul_self_sqrt hB.le
  have hnum : a' - b' = √(1 - b') * √(1 - b') - √(1 - a') * √(1 - a') := by
    rw [eA, eB]; ring
  rw [Real.sqrt_div' _ hA.le, hnum]
  field_simp

/-- **Remark 17** (bound): for `0 ≤ b ≤ a < 1` and `l ≥ 1`,
`(a^{2l} - b^{2l}) / (√(1 - a^{2l}) √(1 - b^{2l})) ≤ a^{2l} / (√(1 - a²) √(1 - b²))`.
With `a = aᵢ`, `b = aᵢ₋₁`, this bounds `√r - 1/√r` in Corollary 1 by a
quantity that decays like `aᵢ^{2l}`. -/
theorem remark17 {a b : ℝ} {l : ℕ} (hb0 : 0 ≤ b) (hba : b ≤ a) (ha1 : a < 1) (hl : 1 ≤ l) :
    (a ^ (2 * l) - b ^ (2 * l)) / (√(1 - a ^ (2 * l)) * √(1 - b ^ (2 * l)))
      ≤ a ^ (2 * l) / (√(1 - a ^ 2) * √(1 - b ^ 2)) := by
  have ha0 : 0 ≤ a := hb0.trans hba
  have hb1 : b < 1 := lt_of_le_of_lt hba ha1
  have hpa : a ^ (2 * l) ≤ a ^ 2 := pow_le_pow_of_le_one ha0 ha1.le (by omega)
  have hpb : b ^ (2 * l) ≤ b ^ 2 := pow_le_pow_of_le_one hb0 hb1.le (by omega)
  have ha2 : a ^ 2 < 1 := by nlinarith
  have hb2 : b ^ 2 < 1 := by nlinarith
  apply frac_le_frac
  · linarith [pow_nonneg hb0 (2 * l)]
  · exact pow_nonneg ha0 _
  · exact mul_pos (Real.sqrt_pos.mpr (by linarith)) (Real.sqrt_pos.mpr (by linarith))
  · exact mul_le_mul (Real.sqrt_le_sqrt (by linarith)) (Real.sqrt_le_sqrt (by linarith))
      (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)

end TwoBlockGibbs.GaussianTarget
