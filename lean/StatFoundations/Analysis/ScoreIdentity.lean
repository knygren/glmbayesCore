module

public import StatFoundations.Analysis.SecondMoment
public import Mathlib.MeasureTheory.Measure.Haar.NormedSpace
public import Mathlib.MeasureTheory.Constructions.BorelSpace.Metrizable
public import Mathlib.MeasureTheory.Integral.Bochner.Basic
public import Mathlib.Analysis.Calculus.FDeriv.Comp

/-!
# The score identity for strongly log-concave densities: `E[U'(X; X - c)] ≤ d`

**Lemma A.2(i) of Core 29**, in the direction that its applications use
(Lemma 4.5: `E‖X - c‖²_K ≤ d - ∇U(c)ᵀ(EX - c)`). For `X ∝ e^{-U}` with `U`
`K`-strongly convex (`K ≻ 0`) and any `c`:

`∫ U'(x; x - c) e^{-U(x)} dx ≤ d ∫ e^{-U}` (`score_identity_le`),

with `U'(x; x - c)` integrable against `e^{-U}`.

**The derivative.** `U'(x; x - c)` (`dirDeriv U c x`) is the right derivative
of `s ↦ U(c + s(x - c))` at `s = 1`. It exists for every convex `U` and
every `x`, and it is `∇U(x)ᵀ(x - c)` wherever `U` is differentiable
(`dirDeriv_eq_of_hasFDerivAt`), so for the (almost everywhere defined)
gradient of Core 29 the two statements agree.

**Proof: the scaling form of the integration by parts**, as for
Lemma A.2(ii). Rescaling about `c`,
`∫ e^{-U(c + s(x - c))} dx = s^{-d} ∫ e^{-U}` (`integral_exp_neg_ray_scale`);
differentiating at `s = 1` from the right gives the identity. Fatou's lemma
gives the inequality: the difference quotients are bounded below by
`-M e^M e^{-U}` with `M = U(c) - min U` (`dirDeriv_ge`), which is
integrable.

Equality (Core 29's `= d`) needs an integrable upper bound as well; it is
proved where it is used, under Assumption UB (round 9).

Nothing is assumed.
-/

@[expose] public section

open Set MeasureTheory Filter Matrix
open scoped ENNReal Topology

namespace StatFoundations

variable {ι : Type*} [Fintype ι]

/-- `U'(x; x - c)`: the right derivative of `s ↦ U(c + s(x - c))` at `s = 1`. -/
noncomputable def dirDeriv (U : (ι → ℝ) → ℝ) (c x : ι → ℝ) : ℝ :=
  derivWithin (fun s : ℝ => U (c + s • (x - c))) (Ioi 1) 1

omit [Fintype ι] in
/-- A convex function is convex along every line. -/
lemma convexOn_ray {U : (ι → ℝ) → ℝ} (hU : ConvexOn ℝ univ U) (c w : ι → ℝ) :
    ConvexOn ℝ univ fun s : ℝ => U (c + s • w) := by
  have hl : ∀ s : ℝ, AffineMap.lineMap c (c + w) s = c + s • w := fun s => by
    rw [AffineMap.lineMap_apply, vsub_eq_sub, vadd_eq_add, add_sub_cancel_left, add_comm]
  have hG := ConvexOn.comp_affineMap (f := U) (AffineMap.lineMap c (c + w)) hU
  rw [preimage_univ] at hG
  exact hG.congr fun s _ => by simp only [Function.comp_apply, hl]

omit [Fintype ι] in
lemma hasDerivWithinAt_dirDeriv {U : (ι → ℝ) → ℝ} (hU : ConvexOn ℝ univ U) (c x : ι → ℝ) :
    HasDerivWithinAt (fun s : ℝ => U (c + s • (x - c))) (dirDeriv U c x) (Ioi 1) 1 :=
  (convexOn_ray hU c (x - c)).hasDerivWithinAt_rightDeriv_of_mem_interior (by simp)

/-- **Where `U` is differentiable, `U'(x; x - c) = ∇U(x)ᵀ(x - c)`.** -/
theorem dirDeriv_eq_of_hasFDerivAt {U : (ι → ℝ) → ℝ} {U' : (ι → ℝ) →L[ℝ] ℝ} {c x : ι → ℝ}
    (h : HasFDerivAt U U' x) : dirDeriv U c x = U' (x - c) := by
  have hf : HasDerivAt (fun s : ℝ => c + s • (x - c)) ((1 : ℝ) • (x - c)) 1 :=
    ((hasDerivAt_id (1 : ℝ)).smul_const (x - c)).const_add c
  have hx : x = c + (1 : ℝ) • (x - c) := by simp
  have hd := h.comp_hasDerivAt_of_eq (1 : ℝ) hf hx
  rw [one_smul] at hd
  exact hd.hasDerivWithinAt.derivWithin (uniqueDiffWithinAt_Ioi 1)

omit [Fintype ι] in
/-- `U'(x; x - c) ≥ U(x) - U(c)`. -/
theorem dirDeriv_ge {U : (ι → ℝ) → ℝ} (hU : ConvexOn ℝ univ U) (c x : ι → ℝ) :
    U x - U c ≤ dirDeriv U c x := by
  have hg := convexOn_ray hU c (x - c)
  have hd := hasDerivWithinAt_dirDeriv hU c x
  rw [hasDerivWithinAt_iff_tendsto_slope,
    sdiff_singleton_eq_self (by simp : (1 : ℝ) ∉ Ioi 1)] at hd
  refine ge_of_tendsto hd ?_
  filter_upwards [self_mem_nhdsWithin] with t (ht : 1 < t)
  have h := hg.slope_mono_adjacent (mem_univ 0) (mem_univ t) zero_lt_one ht
  rw [slope_def_field]
  simpa using h

omit [Fintype ι] in
/-- `U(c + (1 + h)(x - c)) - U(x) ≥ h U'(x; x - c)` for `h > 0`. -/
theorem dirDeriv_incr {U : (ι → ℝ) → ℝ} (hU : ConvexOn ℝ univ U) (c x : ι → ℝ) {h : ℝ}
    (hh : 0 < h) : h * dirDeriv U c x ≤ U (c + (1 + h) • (x - c)) - U x := by
  have hg := convexOn_ray hU c (x - c)
  have h1 := hg.rightDeriv_le_slope_of_mem_interior (x := 1) (y := 1 + h) (by simp)
    (mem_univ _) (by linarith)
  rw [slope_def_field, add_sub_cancel_left, le_div_iff₀ hh] at h1
  simp only [one_smul, add_sub_cancel] at h1
  have : derivWithin (fun s : ℝ => U (c + s • (x - c))) (Ioi 1) 1 = dirDeriv U c x := rfl
  rw [this] at h1
  linarith

/-- **Rescaling about `c`:** `∫ e^{-U(c + s(x - c))} dx = s^{-d} ∫ e^{-U}` for
`s > 0`. -/
theorem integral_exp_neg_ray_scale (U : (ι → ℝ) → ℝ) (c : ι → ℝ) {s : ℝ} (hs : 0 < s) :
    ∫ x, Real.exp (-U (c + s • (x - c)))
      = (s ^ Fintype.card ι)⁻¹ * ∫ x, Real.exp (-U x) := by
  have h1 : ∫ x, Real.exp (-U (c + s • (x - c))) = ∫ v, Real.exp (-U (c + s • v)) := by
    rw [← integral_add_left_eq_self (fun x => Real.exp (-U (c + s • (x - c)))) c]
    simp only [add_sub_cancel_left]
  have h2 := Measure.integral_comp_smul_of_nonneg volume (fun w => Real.exp (-U (c + w))) s
    (hR := hs.le)
  rw [Module.finrank_fintype_fun_eq_card, smul_eq_mul] at h2
  have h3 := integral_add_left_eq_self (μ := volume) (fun x => Real.exp (-U x)) c
  rw [h1, h2, h3]

/-- **Lemma A.2(i), in the form `≤ d`.** For `U` `K`-strongly convex with
`K ≻ 0` and any `c`, `U'(x; x - c) e^{-U(x)}` is integrable and
`∫ U'(x; x - c) e^{-U} ≤ d ∫ e^{-U}`. -/
theorem score_identity_le [DecidableEq ι] {K : Matrix ι ι ℝ} (hK : K.PosDef)
    {U : (ι → ℝ) → ℝ} (hU : StrongConvexWith K U) (c : ι → ℝ) :
    Integrable (fun x => dirDeriv U c x * Real.exp (-U x)) ∧
      ∫ x, dirDeriv U c x * Real.exp (-U x)
        ≤ Fintype.card ι * ∫ x, Real.exp (-U x) := by
  have hUcv : ConvexOn ℝ univ U := hU.1
  have hUc : Continuous U := continuousOn_univ.1 (ConvexOn.continuousOn isOpen_univ hUcv)
  have hUm : Measurable U := hUc.measurable
  -- `e^{-U}` is integrable
  have hE : Integrable fun x => Real.exp (-U x) := by
    have h := integrable_toReal_of_lintegral_ne_top
      (f := fun x => ENNReal.ofReal (Real.exp (-U x))) (by fun_prop)
      (hU.lintegral_exp_neg_lt_top hK).ne
    simpa [ENNReal.toReal_ofReal (Real.exp_pos _).le] using h
  set Z := ∫ x, Real.exp (-U x) with hZ
  have hZ0 : 0 ≤ Z := integral_nonneg fun x => (Real.exp_pos _).le
  -- a lower bound for the directional derivative
  obtain ⟨xs, hxs⟩ := hU.exists_isMin hK
  set M := U c - U xs with hM
  have hM0 : 0 ≤ M := by linarith [hxs c]
  have hDge : ∀ x, -M ≤ dirDeriv U c x := fun x => by
    have := dirDeriv_ge hUcv c x
    linarith [hxs x]
  set C := M * Real.exp M with hC
  have hC0 : 0 ≤ C := mul_nonneg hM0 (Real.exp_pos _).le
  have hMC : M ≤ C := le_mul_of_one_le_right hM0 (Real.one_le_exp hM0)
  -- the difference quotients
  have hB : ∀ n : ℕ, Integrable fun x =>
      Real.exp (-U (c + (1 + 1 / ((n : ℝ) + 1)) • (x - c))) := fun n =>
    ((hE.comp_add_left c).comp_smul (by positivity : (1 + 1 / ((n : ℝ) + 1)) ≠ 0)).comp_sub_right c
  have hint : ∀ n : ℕ, ∫ x, (((n : ℝ) + 1) * (Real.exp (-U x)
      - Real.exp (-U (c + (1 + 1 / ((n : ℝ) + 1)) • (x - c)))) + C * Real.exp (-U x))
      ≤ (Fintype.card ι + C) * Z := by
    intro n
    have hN : (0 : ℝ) < (n : ℝ) + 1 := by positivity
    have hs : (0 : ℝ) < 1 + 1 / ((n : ℝ) + 1) := by positivity
    have h1 : Integrable fun x => ((n : ℝ) + 1) * (Real.exp (-U x)
        - Real.exp (-U (c + (1 + 1 / ((n : ℝ) + 1)) • (x - c)))) :=
      (hE.sub (hB n)).const_mul _
    have h2 : Integrable fun x => C * Real.exp (-U x) := hE.const_mul _
    rw [integral_add h1 h2, integral_const_mul,
      integral_const_mul, integral_sub hE (hB n), integral_exp_neg_ray_scale U c hs, ← hZ]
    have hb := scale_bound ((n : ℝ) + 1) hN (Fintype.card ι)
    nlinarith [mul_le_mul_of_nonneg_right hb hZ0]
  -- pointwise lower bound and limit
  have hlow : ∀ n : ℕ, ∀ x, 0 ≤ ((n : ℝ) + 1) * (Real.exp (-U x)
      - Real.exp (-U (c + (1 + 1 / ((n : ℝ) + 1)) • (x - c)))) + C * Real.exp (-U x) := by
    intro n x
    set N : ℝ := (n : ℝ) + 1 with hNdef
    have hN : 0 < N := by rw [hNdef]; positivity
    have hN1 : 1 ≤ N := by rw [hNdef]; linarith [(n.cast_nonneg : (0 : ℝ) ≤ n)]
    have hinc := dirDeriv_incr hUcv c x (one_div_pos.2 hN)
    have hd := hDge x
    -- `U(c + (1 + 1/N)(x - c)) ≥ U x - M/N`
    have hstep : U x - M / N ≤ U (c + (1 + 1 / N) • (x - c)) := by
      have h1 := mul_le_mul_of_nonneg_left hd (one_div_pos.2 hN).le
      have h2 : 1 / N * -M = -(M / N) := by ring
      linarith
    have he : Real.exp (-U (c + (1 + 1 / N) • (x - c))) ≤ Real.exp (-U x) * Real.exp (M / N) := by
      rw [← Real.exp_add]
      exact Real.exp_le_exp.2 (by linarith)
    -- `N (e^{M/N} - 1) ≤ M e^M`
    have hy : Real.exp (M / N) - 1 ≤ M / N * Real.exp (M / N) := by
      have h1 := Real.add_one_le_exp (-(M / N))
      have h2 : Real.exp (-(M / N)) * Real.exp (M / N) = 1 := by
        rw [← Real.exp_add, neg_add_cancel, Real.exp_zero]
      nlinarith [Real.exp_pos (M / N)]
    have hMN : M / N ≤ M := div_le_self hM0 hN1
    have hexp : Real.exp (M / N) ≤ Real.exp M := Real.exp_le_exp.2 hMN
    have hkey : N * (Real.exp (M / N) - 1) ≤ C := by
      calc N * (Real.exp (M / N) - 1) ≤ N * (M / N * Real.exp (M / N)) :=
            mul_le_mul_of_nonneg_left hy hN.le
        _ = M * Real.exp (M / N) := by field_simp
        _ ≤ M * Real.exp M := mul_le_mul_of_nonneg_left hexp hM0
    have hE0 := Real.exp_pos (-U x)
    nlinarith [mul_le_mul_of_nonneg_left he hN.le, mul_le_mul_of_nonneg_left hkey hE0.le]
  have htend : ∀ x, Tendsto (fun n : ℕ => ((n : ℝ) + 1) * (Real.exp (-U x)
      - Real.exp (-U (c + (1 + 1 / ((n : ℝ) + 1)) • (x - c)))) + C * Real.exp (-U x)) atTop
      (𝓝 (dirDeriv U c x * Real.exp (-U x) + C * Real.exp (-U x))) := by
    intro x
    refine Tendsto.add ?_ tendsto_const_nhds
    have hd := (hasDerivWithinAt_dirDeriv hUcv c x).neg.exp
    rw [hasDerivWithinAt_iff_tendsto_slope,
      sdiff_singleton_eq_self (by simp : (1 : ℝ) ∉ Ioi 1)] at hd
    have hseq : Tendsto (fun n : ℕ => 1 + 1 / ((n : ℝ) + 1)) atTop (𝓝[>] 1) := by
      refine tendsto_nhdsWithin_iff.2 ⟨?_, Eventually.of_forall fun n => ?_⟩
      · have := (tendsto_one_div_add_atTop_nhds_zero_nat).const_add (1 : ℝ)
        simpa using this
      · show (1 : ℝ) < 1 + 1 / ((n : ℝ) + 1)
        have : (0 : ℝ) < 1 / ((n : ℝ) + 1) := by positivity
        linarith
    have h2 := (hd.comp hseq).neg
    have hlim : -(Real.exp (-(fun s : ℝ => U (c + s • (x - c))) 1) * -dirDeriv U c x)
        = dirDeriv U c x * Real.exp (-U x) := by
      simp only [one_smul, add_sub_cancel]
      ring
    rw [← hlim]
    refine Tendsto.congr (fun n => ?_) h2
    simp only [Function.comp_apply, slope_def_field, Pi.neg_apply, one_smul, add_sub_cancel,
      add_sub_cancel_left]
    rw [div_div_eq_mul_div, div_one]
    ring
  have hfm : ∀ n : ℕ, Measurable fun x => ((n : ℝ) + 1) * (Real.exp (-U x)
      - Real.exp (-U (c + (1 + 1 / ((n : ℝ) + 1)) • (x - c)))) + C * Real.exp (-U x) :=
    fun n => by fun_prop
  have hFint : ∀ n : ℕ, Integrable fun x => ((n : ℝ) + 1) * (Real.exp (-U x)
      - Real.exp (-U (c + (1 + 1 / ((n : ℝ) + 1)) • (x - c)))) + C * Real.exp (-U x) :=
    fun n => ((hE.sub (hB n)).const_mul _).add (hE.const_mul _)
  -- the limit `G = U'(·; · - c) e^{-U} + C e^{-U}`
  set G := fun x => dirDeriv U c x * Real.exp (-U x) + C * Real.exp (-U x) with hG
  have hGm : Measurable G := measurable_of_tendsto_metrizable hfm (tendsto_pi_nhds.2 htend)
  have hG0 : ∀ x, 0 ≤ G x := fun x =>
    ge_of_tendsto (htend x) (Eventually.of_forall fun n => hlow n x)
  have hdC : 0 ≤ (Fintype.card ι : ℝ) + C := by
    have : (0 : ℝ) ≤ Fintype.card ι := Nat.cast_nonneg _
    linarith
  -- Fatou
  have hfat : ∫⁻ x, ENNReal.ofReal (G x) ≤ ENNReal.ofReal ((Fintype.card ι + C) * Z) := by
    calc ∫⁻ x, ENNReal.ofReal (G x)
        ≤ ∫⁻ x, liminf (fun n : ℕ => ENNReal.ofReal (((n : ℝ) + 1) * (Real.exp (-U x)
            - Real.exp (-U (c + (1 + 1 / ((n : ℝ) + 1)) • (x - c)))) + C * Real.exp (-U x)))
            atTop :=
          lintegral_mono fun x => le_of_eq ((ENNReal.tendsto_ofReal (htend x)).liminf_eq).symm
      _ ≤ liminf (fun n : ℕ => ∫⁻ x, ENNReal.ofReal (((n : ℝ) + 1) * (Real.exp (-U x)
            - Real.exp (-U (c + (1 + 1 / ((n : ℝ) + 1)) • (x - c)))) + C * Real.exp (-U x)))
            atTop :=
          lintegral_liminf_le fun n => (hfm n).ennreal_ofReal
      _ ≤ ENNReal.ofReal ((Fintype.card ι + C) * Z) := by
          refine liminf_le_of_frequently_le'
            (Eventually.frequently (Eventually.of_forall fun n => ?_))
          rw [← ofReal_integral_eq_lintegral_ofReal (hFint n) (ae_of_all _ (hlow n))]
          exact ENNReal.ofReal_le_ofReal (hint n)
  have hGint : Integrable G :=
    ⟨hGm.aestronglyMeasurable, (hasFiniteIntegral_iff_ofReal (ae_of_all _ hG0)).2
      (lt_of_le_of_lt hfat ENNReal.ofReal_lt_top)⟩
  have hGle : ∫ x, G x ≤ (Fintype.card ι + C) * Z := by
    rw [integral_eq_lintegral_of_nonneg_ae (ae_of_all _ hG0) hGm.aestronglyMeasurable]
    exact ENNReal.toReal_le_of_le_ofReal (mul_nonneg hdC hZ0) hfat
  have hDint : Integrable fun x => dirDeriv U c x * Real.exp (-U x) :=
    (hGint.sub (hE.const_mul C)).congr (ae_of_all _ fun x => by simp [hG])
  refine ⟨hDint, ?_⟩
  have hsplit : ∫ x, G x = (∫ x, dirDeriv U c x * Real.exp (-U x)) + C * Z := by
    rw [hG, integral_add hDint (hE.const_mul C), integral_const_mul, ← hZ]
  rw [hsplit, add_mul] at hGle
  linarith

end StatFoundations
