module

public import StatFoundations.Probability.Gaussian.Smoothing

/-!
# The Gaussian TV shape `2Φ(x/2) - 1`

`tvShape` is nonnegative, monotone, continuous and concave on `[0, ∞)`
(`concaveOn_tvShape`): on `[0, ∞)` it is `2∫₀^{x/2} φ`, whose derivative
`φ(x/2)` decreases. Used for the bounded form of Core 29's Theorem 3.1(2) by
Jensen's inequality.

Nothing is assumed.
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Set

namespace StatFoundations

lemma Phi_sub_Phi {a b : ℝ} (hab : a ≤ b) :
    Phi b - Phi a = ∫ x in a..b, gaussianPDFReal 0 1 x := by
  have hset : Iic b \ Iic a = Ioc a b := by
    ext x
    simp [and_comm]
  unfold Phi
  rw [← measureReal_sdiff (Iic_subset_Iic.2 hab) measurableSet_Iic, hset,
    intervalIntegral.integral_of_le hab]
  simp only [Measure.real]
  rw [gaussianReal_apply_eq_integral 0 one_ne_zero, ENNReal.toReal_ofReal]
  exact setIntegral_nonneg measurableSet_Ioc fun x _ => gaussianPDFReal_nonneg 0 1 x

theorem Phi_mono : Monotone Phi := fun _ _ hab => by
  unfold Phi
  exact measureReal_mono (Iic_subset_Iic.2 hab)

theorem tvShape_mono : Monotone tvShape := fun a b hab => by
  unfold tvShape
  have := Phi_mono (div_le_div_of_nonneg_right hab (by norm_num : (0 : ℝ) ≤ 2))
  linarith

theorem tvShape_nonneg {x : ℝ} (hx : 0 ≤ x) : 0 ≤ tvShape x := by
  have h := tvShape_mono hx
  have h0 : tvShape 0 = 0 := by
    unfold tvShape
    rw [zero_div, Phi_zero]
    ring
  linarith

theorem measurable_tvShape : Measurable tvShape := tvShape_mono.measurable

lemma continuous_gaussianPDFReal01 : Continuous (gaussianPDFReal 0 1) := by
  unfold gaussianPDFReal
  fun_prop

theorem tvShape_eq {x : ℝ} (hx : 0 ≤ x) :
    tvShape x = 2 * ∫ t in (0 : ℝ)..(x / 2), gaussianPDFReal 0 1 t := by
  unfold tvShape
  rw [← Phi_sub_Phi (by linarith), Phi_zero]
  ring

lemma hasDerivAt_tvShapeAux (x : ℝ) :
    HasDerivAt (fun x => 2 * ∫ t in (0 : ℝ)..(x / 2), gaussianPDFReal 0 1 t)
      (gaussianPDFReal 0 1 (x / 2)) x := by
  have hc := continuous_gaussianPDFReal01
  have h1 := intervalIntegral.integral_hasDerivAt_right (a := 0) (b := x / 2)
    (hc.intervalIntegrable _ _) (hc.stronglyMeasurableAtFilter _ _) hc.continuousAt
  have h2 : HasDerivAt (fun x : ℝ => x / 2) (1 / 2) x := (hasDerivAt_id x).div_const 2
  have h3 := (h1.comp x h2).const_mul 2
  exact h3.congr_deriv (by ring)

theorem continuousOn_tvShape : ContinuousOn tvShape (Ici 0) :=
  (continuous_iff_continuousAt.2 fun x => (hasDerivAt_tvShapeAux x).continuousAt).continuousOn.congr
    fun _ hx => tvShape_eq hx

/-- **`2Φ(x/2) - 1` is concave on `[0, ∞)`.** -/
theorem concaveOn_tvShape : ConcaveOn ℝ (Ici 0) tvShape := by
  set H : ℝ → ℝ := fun x => 2 * ∫ t in (0 : ℝ)..(x / 2), gaussianPDFReal 0 1 t with hH
  have hd := hasDerivAt_tvShapeAux
  have hHc : ConcaveOn ℝ (Ici 0) H := by
    refine AntitoneOn.concaveOn_of_deriv (convex_Ici 0)
      (fun x _ => (hd x).continuousAt.continuousWithinAt)
      (fun x _ => (hd x).differentiableAt.differentiableWithinAt) ?_
    have hder : deriv H = fun x => gaussianPDFReal 0 1 (x / 2) := funext fun x => (hd x).deriv
    rw [hder, interior_Ici]
    intro x hx y hy hxy
    simp only [mem_Ioi] at hx hy
    simp only [gaussianPDFReal, NNReal.coe_one, mul_one, sub_zero]
    exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by nlinarith)) (by positivity)
  exact hHc.congr fun x hx => (tvShape_eq hx).symm

end StatFoundations
