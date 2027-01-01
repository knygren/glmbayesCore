module

public import StatFoundations.Analysis.LogConcave
public import StatFoundations.LinearAlgebra.Loewner
public import Mathlib.Analysis.Convex.Continuous
public import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
public import Mathlib.MeasureTheory.Integral.Pi
public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
public import Mathlib.MeasureTheory.Measure.Haar.OfBasis

/-!
# Growth of convex potentials; strongly log-concave densities are finite

* `ConvexOn.exists_ge_sub_norm`: a convex `U : ℝ^ι → ℝ` has a lower bound
  `m - L‖x‖`.
* `StrongConvexWith.exists_ge_quad`: if `U` is `K`-strongly convex with
  `K ≻ 0`, then `U x ≥ c + ε xᵀx` for some `ε > 0`.
* `StrongConvexWith.lintegral_exp_neg_lt_top`: hence `∫ e^{-U} < ∞`.
* `lintegral_pos_of_ne_zero`: a measurable density that vanishes nowhere has
  a positive integral.

Nothing is assumed.
-/

@[expose] public section

open Matrix MeasureTheory
open scoped ENNReal

namespace StatFoundations

variable {ι : Type*} [Fintype ι]

/-- The sup norm is at most the Euclidean norm. -/
lemma norm_le_sqrt_dotProduct (x : ι → ℝ) : ‖x‖ ≤ Real.sqrt (x ⬝ᵥ x) := by
  refine (pi_norm_le_iff_of_nonneg (Real.sqrt_nonneg _)).2 fun i => ?_
  rw [Real.norm_eq_abs, ← Real.sqrt_sq_eq_abs]
  refine Real.sqrt_le_sqrt ?_
  rw [sq]
  exact Finset.single_le_sum (f := fun j => x j * x j) (fun j _ => mul_self_nonneg (x j))
    (Finset.mem_univ i)

lemma dotProduct_self_nonneg' (x : ι → ℝ) : 0 ≤ x ⬝ᵥ x :=
  Finset.sum_nonneg fun i _ => mul_self_nonneg (x i)

/-- **A convex function has a linear lower bound in the norm.** -/
theorem ConvexOn.exists_ge_sub_norm {U : (ι → ℝ) → ℝ} (hU : ConvexOn ℝ Set.univ U) :
    ∃ m L : ℝ, 0 ≤ L ∧ ∀ x, m - L * ‖x‖ ≤ U x := by
  have hc : Continuous U := continuousOn_univ.1 (hU.continuousOn isOpen_univ)
  obtain ⟨x0, hx0, hmin⟩ := (isCompact_closedBall (0 : ι → ℝ) 1).exists_isMinOn
    (Metric.nonempty_closedBall.2 zero_le_one) hc.continuousOn
  have hmin' := isMinOn_iff.1 hmin
  have h0 : U x0 ≤ U 0 := hmin' 0 (Metric.mem_closedBall_self zero_le_one)
  refine ⟨U x0, U 0 - U x0, by linarith, fun x => ?_⟩
  by_cases hx : ‖x‖ ≤ 1
  · have h1 : U x0 ≤ U x := hmin' x (by rw [Metric.mem_closedBall, dist_zero_right]; exact hx)
    have h2 : 0 ≤ (U 0 - U x0) * ‖x‖ := mul_nonneg (by linarith) (norm_nonneg x)
    linarith
  · rw [not_le] at hx
    have hr0 : 0 < ‖x‖ := by linarith
    have hx0 : x ≠ 0 := norm_pos_iff.1 hr0
    have hu : ‖x‖⁻¹ • x ∈ Metric.closedBall (0 : ι → ℝ) 1 := by
      rw [Metric.mem_closedBall, dist_zero_right]
      exact (norm_smul_inv_norm (𝕜 := ℝ) hx0).le
    have h1 : U x0 ≤ U (‖x‖⁻¹ • x) := hmin' _ hu
    have hconv := hU.2 (Set.mem_univ x) (Set.mem_univ 0) (inv_pos.2 hr0).le
      (sub_nonneg.2 (inv_le_one_of_one_le₀ hx.le)) (by ring)
    rw [smul_zero, add_zero] at hconv
    simp only [smul_eq_mul] at hconv
    have hrr : ‖x‖ * ‖x‖⁻¹ = 1 := mul_inv_cancel₀ hr0.ne'
    have key : ‖x‖ * U x0 ≤ U x + (‖x‖ - 1) * U 0 := by
      have := mul_le_mul_of_nonneg_left (h1.trans hconv) hr0.le
      have e : ‖x‖ * (‖x‖⁻¹ * U x + (1 - ‖x‖⁻¹) * U 0) = U x + (‖x‖ - 1) * U 0 := by
        linear_combination (U x - U 0) * hrr
      linarith
    nlinarith

/-- **Strongly convex potentials grow quadratically:** if `U` is
`K`-strongly convex with `K ≻ 0`, then `U x ≥ c + ε xᵀx` with `ε > 0`. -/
theorem StrongConvexWith.exists_ge_quad [DecidableEq ι] {K : Matrix ι ι ℝ} (hK : K.PosDef)
    {U : (ι → ℝ) → ℝ} (hU : StrongConvexWith K U) :
    ∃ c ε : ℝ, 0 < ε ∧ ∀ x, c + ε * (x ⬝ᵥ x) ≤ U x := by
  obtain ⟨m, L, hL, hml⟩ :=
    ConvexOn.exists_ge_sub_norm (U := fun x => U x - 1 / 2 * (x ⬝ᵥ (K *ᵥ x))) hU.2
  obtain ⟨ε0, hε0, hK0⟩ := exists_pos_smul_le hK PosSemidef.one
  refine ⟨m - L ^ 2 / ε0, ε0 / 4, by positivity, fun x => ?_⟩
  have h1 : m - L * ‖x‖ ≤ U x - 1 / 2 * (x ⬝ᵥ (K *ᵥ x)) := hml x
  have h2 : ε0 * (x ⬝ᵥ x) ≤ x ⬝ᵥ (K *ᵥ x) := by
    have h := hK0.dotProduct_mulVec_nonneg x
    simp only [star_trivial, sub_mulVec, smul_mulVec, one_mulVec, dotProduct_sub,
      dotProduct_smul, smul_eq_mul] at h
    linarith
  set s := Real.sqrt (x ⬝ᵥ x) with hs
  have h3 : ‖x‖ ≤ s := norm_le_sqrt_dotProduct x
  have h4 : s ^ 2 = x ⬝ᵥ x := Real.sq_sqrt (dotProduct_self_nonneg' x)
  have hLs : L * ‖x‖ ≤ L * s := mul_le_mul_of_nonneg_left h3 hL
  have hq : 0 ≤ ε0 / 4 * s ^ 2 - L * s + L ^ 2 / ε0 := by
    have e : ε0 / 4 * s ^ 2 - L * s + L ^ 2 / ε0 = (ε0 * s - 2 * L) ^ 2 / (4 * ε0) := by
      field_simp
      ring
    rw [e]
    positivity
  rw [h4] at hq
  linarith

/-- **`e^{-U}` has a finite integral** when `U` is `K`-strongly convex,
`K ≻ 0`. -/
theorem StrongConvexWith.lintegral_exp_neg_lt_top [DecidableEq ι] {K : Matrix ι ι ℝ}
    (hK : K.PosDef) {U : (ι → ℝ) → ℝ} (hU : StrongConvexWith K U) :
    ∫⁻ x, ENNReal.ofReal (Real.exp (-U x)) < ⊤ := by
  obtain ⟨c, ε, hε, hc⟩ := hU.exists_ge_quad hK
  have hint : Integrable (fun x : ι → ℝ => Real.exp (-c) * ∏ i, Real.exp (-ε * x i ^ 2)) := by
    have := Integrable.fintype_prod (f := fun (_ : ι) (t : ℝ) => Real.exp (-ε * t ^ 2))
      (μ := fun _ => volume) fun _ => integrable_exp_neg_mul_sq hε
    exact this.const_mul _
  refine lt_of_le_of_lt (lintegral_mono fun x => ENNReal.ofReal_le_ofReal ?_)
    hint.lintegral_lt_top
  rw [← Real.exp_sum, ← Real.exp_add]
  apply Real.exp_le_exp.2
  have e : ∑ i, -ε * x i ^ 2 = -ε * (x ⬝ᵥ x) := by
    simp only [dotProduct, Finset.mul_sum, sq]
  linarith [hc x]

/-- A measurable density on `ℝ^ι` that vanishes nowhere has a positive
integral. -/
theorem lintegral_pos_of_ne_zero {f : (ι → ℝ) → ℝ≥0∞} (hf : Measurable f)
    (h : ∀ x, f x ≠ 0) : 0 < ∫⁻ x, f x := by
  rw [lintegral_pos_iff_support hf]
  have hs : Function.support f = Set.univ := Set.eq_univ_of_forall fun x => h x
  rw [hs]
  exact isOpen_univ.measure_pos _ Set.univ_nonempty

end StatFoundations
