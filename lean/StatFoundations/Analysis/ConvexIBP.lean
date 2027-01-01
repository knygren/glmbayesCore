module

public import StatFoundations.Analysis.SLCTransform
public import Mathlib.Analysis.Convex.Deriv
public import Mathlib.Analysis.Convex.Mul
public import Mathlib.Analysis.Convex.Continuous
public import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.IntegrationByParts
public import Mathlib.MeasureTheory.Integral.Bochner.Basic

/-!
# One-dimensional integration by parts for strongly log-concave densities

The one-dimensional step of Core 29, Lemma A.2. Let `V : ℝ → ℝ` be convex
with `V - κt²/2` convex (`κ > 0`), and let `D = V'₊` be its right
derivative (it exists everywhere and is non-decreasing; Mathlib,
`ConvexOn.hasDerivWithinAt_rightDeriv_of_mem_interior`).

* `rightDeriv_strong`: `t ↦ D t - κt` is non-decreasing;
* `exists_center`: there is `m` with `κ(t - m)² ≤ (t - m) D(t)` for all `t`
  (`m` is where `D` changes sign: the mode of `e^{-V}`);
* `ibp_core`: for `a ≤ m ≤ b`,
  `∫_a^b (t - m) e^{-V} D ≤ ∫_a^b e^{-V}` (integration by parts with right
  derivatives; the boundary terms are `≤ 0`);
* `moment_bound_1d`: `κ ∫ (t - m)² e^{-V} ≤ ∫ e^{-V}`, that is,
  `E(W - m)² ≤ 1/κ` for `W ∝ e^{-V}` (Lemma A.2(ii) with `d = 1`);
* `LogConcaveFun.convexOn_neg_log`, `SLC1.exists_potential`: a positive
  `SLC1 κ` density is `e^{-V}` with `V` as above.

No differentiability of `V` is assumed. Nothing is assumed.
-/

@[expose] public section

open Set MeasureTheory
open scoped ENNReal

namespace StatFoundations

/-- For `V` with `V - κt²/2` convex, `t ↦ V'₊(t) - κt` is non-decreasing. -/
theorem rightDeriv_strong {V : ℝ → ℝ} {κ : ℝ} (hV : ConvexOn ℝ univ V)
    (hW : ConvexOn ℝ univ fun t => V t - κ / 2 * t ^ 2) (s t : ℝ) (hst : s ≤ t) :
    derivWithin V (Ioi s) s - κ * s ≤ derivWithin V (Ioi t) t - κ * t := by
  have hW' : ∀ t : ℝ, derivWithin (fun t => V t - κ / 2 * t ^ 2) (Ioi t) t
      = derivWithin V (Ioi t) t - κ * t := by
    intro t
    have h1 := hV.hasDerivWithinAt_rightDeriv_of_mem_interior (x := t) (by simp)
    have h2 : HasDerivWithinAt (fun t : ℝ => κ / 2 * t ^ 2) (κ * t) (Ioi t) t := by
      have := ((hasDerivAt_pow 2 t).const_mul (κ / 2)).hasDerivWithinAt (s := Ioi t)
      exact this.congr_deriv (by
        simp only [Nat.cast_ofNat, show (2 : ℕ) - 1 = 1 from rfl, pow_one]
        ring)
    exact (h1.sub h2).derivWithin (uniqueDiffWithinAt_Ioi t)
  have := hW.monotoneOn_rightDeriv (by simp : s ∈ interior univ) (by simp : t ∈ interior univ) hst
  beta_reduce at this
  rwa [hW' s, hW' t] at this

/-- **The centre:** if `t ↦ D t - κt` is non-decreasing (`κ > 0`), there is
`m` with `κ(t - m)² ≤ (t - m) D(t)` for every `t`. -/
theorem exists_center {D : ℝ → ℝ} {κ : ℝ} (hκ : 0 < κ)
    (hD : ∀ s t, s ≤ t → D s - κ * s ≤ D t - κ * t) :
    ∃ m, ∀ t, κ * (t - m) ^ 2 ≤ (t - m) * D t := by
  set S := {t : ℝ | D t < 0} with hS
  have hA : 0 ≤ |D 0| := abs_nonneg _
  have hne : S.Nonempty := by
    refine ⟨-(|D 0| + 1) / κ, ?_⟩
    have h0 : -(|D 0| + 1) / κ ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by linarith) hκ.le
    have h1 := hD _ 0 h0
    have hk : κ * (-(|D 0| + 1) / κ) = -(|D 0| + 1) := by field_simp
    show D _ < 0
    linarith [le_abs_self (D 0)]
  have hbdd : BddAbove S := by
    refine ⟨(|D 0| + 1) / κ, fun t ht => ?_⟩
    by_contra h
    rw [not_le] at h
    have ht1 : 0 < (|D 0| + 1) / κ := by positivity
    have h1 := hD 0 t (by linarith)
    have hk : κ * ((|D 0| + 1) / κ) = |D 0| + 1 := by field_simp
    have hκt : κ * ((|D 0| + 1) / κ) < κ * t := mul_lt_mul_of_pos_left h hκ
    have ht' : D t < 0 := ht
    linarith [neg_abs_le (D 0)]
  set m := sSup S with hm
  -- above the centre
  have hA' : ∀ t, m < t → κ * (t - m) ≤ D t := by
    intro t ht
    have hnot : ∀ s, m < s → 0 ≤ D s := fun s hs => not_lt.1 (notMem_of_csSup_lt hs hbdd)
    have h : t - D t / κ ≤ m := by
      apply le_of_forall_gt_imp_ge_of_dense
      intro s hs
      rcases le_or_gt t s with hts | hts
      · have : 0 ≤ D t / κ := div_nonneg (hnot t ht) hκ.le
        linarith
      · have h1 := hD s t hts.le
        have h2 := hnot s hs
        have h3 : t - s ≤ D t / κ := by
          rw [le_div_iff₀ hκ]
          linarith
        linarith
    have h' : t - m ≤ D t / κ := by linarith
    rw [le_div_iff₀ hκ] at h'
    linarith
  -- below the centre
  have hB : ∀ t, t < m → D t ≤ κ * (t - m) := by
    intro t ht
    have hlt : ∀ s ∈ S, t < s → D t ≤ κ * (t - s) := by
      intro s hs hts
      have h1 := hD t s hts.le
      have h2 : D s < 0 := hs
      linarith
    obtain ⟨s0, hs0, hts0⟩ := exists_lt_of_lt_csSup hne ht
    have hDt : D t < 0 := by
      have := hlt s0 hs0 hts0
      have : κ * (t - s0) < 0 := mul_neg_of_pos_of_neg hκ (by linarith)
      linarith
    have h : m ≤ t - D t / κ := by
      apply le_of_forall_lt_imp_le_of_dense
      intro s' hs'
      obtain ⟨s, hsS, hs's⟩ := exists_lt_of_lt_csSup hne hs'
      have hpos : 0 < -D t / κ := div_pos (by linarith) hκ
      rcases le_or_gt s t with hst | hst
      · have : -D t / κ = -(D t / κ) := neg_div κ (D t)
        linarith
      · have h1 := hlt s hsS hst
        have h2 : s - t ≤ -D t / κ := by
          rw [le_div_iff₀ hκ]
          linarith
        have : -D t / κ = -(D t / κ) := neg_div κ (D t)
        linarith
    have h' : D t / κ ≤ t - m := by linarith
    rw [div_le_iff₀ hκ] at h'
    linarith
  refine ⟨m, fun t => ?_⟩
  rcases lt_trichotomy t m with htm | rfl | htm
  · have := hB t htm
    nlinarith
  · simp
  · have := hA' t htm
    nlinarith

/-- **Integration by parts on `[a, b]`** with the right derivative `D` of
`V`: for `a ≤ m ≤ b`, `∫_a^b (t - m) e^{-V(t)} D(t) dt ≤ ∫_a^b e^{-V}`. -/
theorem ibp_core {V D : ℝ → ℝ} (hVc : Continuous V)
    (hDd : ∀ t, HasDerivWithinAt V (D t) (Ioi t) t) (hDm : Monotone D) {a b m : ℝ}
    (ham : a ≤ m) (hmb : m ≤ b) :
    ∫ x in a..b, (x - m) * Real.exp (-V x) * D x ≤ ∫ x in a..b, Real.exp (-V x) := by
  have hec : Continuous fun x => Real.exp (-V x) := by fun_prop
  have hIBP := intervalIntegral.integral_mul_deriv_eq_deriv_mul_of_hasDeriv_right
    (u := fun x => x - m) (v := fun x => Real.exp (-V x)) (u' := fun _ => (1 : ℝ))
    (v' := fun x => Real.exp (-V x) * -D x) (a := a) (b := b)
    (by fun_prop : Continuous fun x : ℝ => x - m).continuousOn hec.continuousOn
    (fun x _ => ((hasDerivAt_id x).sub_const m).hasDerivWithinAt)
    (fun x _ => (hDd x).neg.exp)
    intervalIntegrable_const
    ((hDm.intervalIntegrable.neg).continuousOn_mul hec.continuousOn)
  have hneg : ∫ x in a..b, (x - m) * Real.exp (-V x) * D x
      = -∫ x in a..b, (x - m) * (Real.exp (-V x) * -D x) := by
    rw [← intervalIntegral.integral_neg]
    congr 1
    funext x
    ring
  have h1 : ∫ x in a..b, (1 : ℝ) * Real.exp (-V x) = ∫ x in a..b, Real.exp (-V x) := by
    simp only [one_mul]
  rw [hneg, hIBP, h1]
  nlinarith [Real.exp_pos (-V a), Real.exp_pos (-V b)]

/-- **Lemma A.2(ii) in dimension one.** If `V` is convex and `V - κt²/2`
is convex, `κ > 0`, then for the centre `m` (the mode),
`κ ∫ (t - m)² e^{-V} ≤ ∫ e^{-V}`. -/
theorem moment_bound_1d {V : ℝ → ℝ} {κ : ℝ} (hκ : 0 < κ) (hV : ConvexOn ℝ univ V)
    (hW : ConvexOn ℝ univ fun t => V t - κ / 2 * t ^ 2) :
    ∃ m : ℝ, ENNReal.ofReal κ *
        ∫⁻ t, ENNReal.ofReal ((t - m) ^ 2) * ENNReal.ofReal (Real.exp (-V t))
      ≤ ∫⁻ t, ENNReal.ofReal (Real.exp (-V t)) := by
  have hVc : Continuous V := continuousOn_univ.1 (hV.continuousOn isOpen_univ)
  obtain ⟨D, hD⟩ : ∃ D : ℝ → ℝ, D = fun t => derivWithin V (Ioi t) t := ⟨_, rfl⟩
  have hDd : ∀ t, HasDerivWithinAt V (D t) (Ioi t) t := fun t => by
    rw [hD]
    exact hV.hasDerivWithinAt_rightDeriv_of_mem_interior (by simp)
  have hDk : ∀ s t, s ≤ t → D s - κ * s ≤ D t - κ * t := by
    intro s t hst
    rw [hD]
    exact rightDeriv_strong hV hW s t hst
  have hDm : Monotone D := fun s t hst => by
    have := hDk s t hst
    nlinarith [mul_le_mul_of_nonneg_left hst hκ.le]
  obtain ⟨m, hm⟩ := exists_center hκ hDk
  refine ⟨m, ?_⟩
  have hint : ∀ n : ℕ, ∫⁻ t in Ioc (m - n) (m + n),
      ENNReal.ofReal (κ * ((t - m) ^ 2 * Real.exp (-V t)))
      ≤ ∫⁻ t, ENNReal.ofReal (Real.exp (-V t)) := by
    intro n
    have hn : (0 : ℝ) ≤ n := n.cast_nonneg
    have hab : m - n ≤ m + n := by linarith
    have hreal := ibp_core hVc hDd hDm (a := m - n) (b := m + n) (m := m) (by linarith)
      (by linarith)
    have hf : Continuous fun x => κ * ((x - m) ^ 2 * Real.exp (-V x)) := by fun_prop
    have he : Continuous fun x => Real.exp (-V x) := by fun_prop
    have hg : IntervalIntegrable (fun x => (x - m) * Real.exp (-V x) * D x) volume
        (m - n) (m + n) :=
      hDm.intervalIntegrable.continuousOn_mul (by fun_prop : Continuous fun x =>
        (x - m) * Real.exp (-V x)).continuousOn
    have hmono : ∫ x in (m - n)..(m + n), κ * ((x - m) ^ 2 * Real.exp (-V x))
        ≤ ∫ x in (m - n)..(m + n), (x - m) * Real.exp (-V x) * D x := by
      refine intervalIntegral.integral_mono_on hab (hf.intervalIntegrable _ _) hg ?_
      intro x _
      have h1 := hm x
      have h2 := Real.exp_pos (-V x)
      nlinarith
    have hnn : ∀ x, 0 ≤ κ * ((x - m) ^ 2 * Real.exp (-V x)) := fun x =>
      mul_nonneg hκ.le (mul_nonneg (sq_nonneg _) (Real.exp_pos _).le)
    calc ∫⁻ t in Ioc (m - n) (m + n), ENNReal.ofReal (κ * ((t - m) ^ 2 * Real.exp (-V t)))
        = ENNReal.ofReal (∫ t in Ioc (m - n) (m + n), κ * ((t - m) ^ 2 * Real.exp (-V t))) :=
          (ofReal_integral_eq_lintegral_ofReal
            ((hf.integrableOn_Icc).mono_set Ioc_subset_Icc_self) (ae_of_all _ hnn)).symm
      _ = ENNReal.ofReal (∫ x in (m - n)..(m + n), κ * ((x - m) ^ 2 * Real.exp (-V x))) := by
          rw [intervalIntegral.integral_of_le hab]
      _ ≤ ENNReal.ofReal (∫ x in (m - n)..(m + n), Real.exp (-V x)) :=
          ENNReal.ofReal_le_ofReal (hmono.trans hreal)
      _ = ∫⁻ t in Ioc (m - n) (m + n), ENNReal.ofReal (Real.exp (-V t)) := by
          rw [intervalIntegral.integral_of_le hab]
          exact ofReal_integral_eq_lintegral_ofReal
            ((he.integrableOn_Icc).mono_set Ioc_subset_Icc_self)
            (ae_of_all _ fun x => (Real.exp_pos _).le)
      _ ≤ ∫⁻ t, ENNReal.ofReal (Real.exp (-V t)) := setLIntegral_le_lintegral _ _
  have hU : (⋃ n : ℕ, Ioc (m - n) (m + n)) = univ := by
    ext t
    simp only [mem_iUnion, mem_Ioc, mem_univ, iff_true]
    obtain ⟨n, hn⟩ := exists_nat_gt |t - m|
    obtain ⟨h1, h2⟩ := abs_lt.1 hn
    exact ⟨n, by linarith, by linarith⟩
  have hdir : Directed (· ⊆ ·) fun n : ℕ => Ioc (m - n) (m + n) := by
    refine Monotone.directed_le fun i j hij => Ioc_subset_Ioc ?_ ?_
    · have : (i : ℝ) ≤ j := Nat.cast_le.2 hij
      linarith
    · have : (i : ℝ) ≤ j := Nat.cast_le.2 hij
      linarith
  have hlhs : ENNReal.ofReal κ *
        ∫⁻ t, ENNReal.ofReal ((t - m) ^ 2) * ENNReal.ofReal (Real.exp (-V t))
      = ∫⁻ t, ENNReal.ofReal (κ * ((t - m) ^ 2 * Real.exp (-V t))) := by
    rw [← lintegral_const_mul' _ _ ENNReal.ofReal_ne_top]
    congr 1
    funext t
    rw [ENNReal.ofReal_mul hκ.le, ENNReal.ofReal_mul (sq_nonneg _)]
  rw [hlhs, ← setLIntegral_univ, ← hU, setLIntegral_iUnion_of_directed _ hdir]
  exact iSup_le hint

/-- **Log-concave functions have convex potentials:** if `g` is log-concave,
positive and finite, then `x ↦ -log g(x)` is convex. -/
theorem LogConcaveFun.convexOn_neg_log {E : Type*} [AddCommGroup E] [Module ℝ E]
    {g : E → ℝ≥0∞} (hg : LogConcaveFun g) (h0 : ∀ x, g x ≠ 0) (htop : ∀ x, g x ≠ ⊤) :
    ConvexOn ℝ univ fun x => -Real.log (g x).toReal := by
  have hpos : ∀ z, 0 < (g z).toReal := fun z => ENNReal.toReal_pos (h0 z) (htop z)
  refine ⟨convex_univ, fun x _ y _ a b ha hb hab => ?_⟩
  rcases ha.eq_or_lt with rfl | ha'
  · rw [zero_add] at hab
    subst hab
    simp
  rcases hb.eq_or_lt with rfl | hb'
  · rw [add_zero] at hab
    subst hab
    simp
  have hb1 : b = 1 - a := by linarith
  have h := hg x y a ha' (by linarith)
  rw [← hb1] at h
  have h' : (g x).toReal ^ a * (g y).toReal ^ b ≤ (g (a • x + b • y)).toReal := by
    have := ENNReal.toReal_mono (htop _) h
    rwa [ENNReal.toReal_mul, ← ENNReal.toReal_rpow, ← ENNReal.toReal_rpow] at this
  have hl := Real.log_le_log
    (mul_pos (Real.rpow_pos_of_pos (hpos x) a) (Real.rpow_pos_of_pos (hpos y) b)) h'
  rw [Real.log_mul (Real.rpow_pos_of_pos (hpos x) a).ne' (Real.rpow_pos_of_pos (hpos y) b).ne',
    Real.log_rpow (hpos x), Real.log_rpow (hpos y)] at hl
  simp only [smul_eq_mul]
  linarith

/-- **A positive `SLC1 κ` density is `e^{-V}`** with `V` convex and
`V - κt²/2` convex (`κ ≥ 0`). -/
theorem SLC1.exists_potential {κ : ℝ} (hκ : 0 ≤ κ) {f : ℝ → ℝ≥0∞} (h : SLC1 κ f)
    (h0 : ∀ w, f w ≠ 0) :
    ∃ V : ℝ → ℝ, ConvexOn ℝ univ V ∧ ConvexOn ℝ univ (fun t => V t - κ / 2 * t ^ 2) ∧
      ∀ w, f w = ENNReal.ofReal (Real.exp (-V w)) := by
  obtain ⟨g, hg, htop, hf⟩ := h
  have hg0 : ∀ w, g w ≠ 0 := fun w hw => h0 w (by rw [hf w, hw, zero_mul])
  have hpos : ∀ z, 0 < (g z).toReal := fun z => ENNReal.toReal_pos (hg0 z) (htop z)
  have hφ := hg.convexOn_neg_log hg0 htop
  refine ⟨fun t => -Real.log (g t).toReal + κ / 2 * t ^ 2, ?_, ?_, fun w => ?_⟩
  · refine (hφ.add ((even_two.convexOn_pow (𝕜 := ℝ)).smul (by positivity : 0 ≤ κ / 2))).congr
      fun t _ => ?_
    simp only [Pi.add_apply, smul_eq_mul]
  · refine hφ.congr fun t _ => ?_
    simp only
    ring
  · show f w = ENNReal.ofReal (Real.exp (-(-Real.log (g w).toReal + κ / 2 * w ^ 2)))
    rw [hf w, show -(-Real.log (g w).toReal + κ / 2 * w ^ 2)
        = Real.log (g w).toReal + -(κ / 2) * w ^ 2 by ring,
      Real.exp_add, Real.exp_log (hpos w), ENNReal.ofReal_mul (hpos w).le,
      ENNReal.ofReal_toReal (htop w)]

end StatFoundations
