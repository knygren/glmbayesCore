module

public import StatFoundations.Analysis.ScoreIdentity
public import StatFoundations.Probability.Gibbs
public import Mathlib.Analysis.Calculus.ParametricIntegral
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.MeasureTheory.Integral.Bochner.ContinuousLinearMap

/-!
# Gradients: quadratic forms, log partition functions, and the score bound

* `dotL g`: the functional `v ↦ gᵀv`; `hasFDerivAt_quad`: the gradient of
  `x ↦ xᵀSx` is `(S + Sᵀ)x`.
* **Tilted families.** For `V` `K`-strongly convex (`K ≻ 0`) let
  `Z(θ) = ∫ e^{θᵀx - V(x)} dx` (`partZ`). Then `Z` is differentiable with
  `∇Z(θ) = ∫ x e^{θᵀx - V(x)} dx` (`hasFDerivAt_partZ`, differentiation under
  the integral, dominated on the unit ball around `θ₀` by
  `e^{θ₀ᵀx - V(x)}(1 + Σₖ e^{±2d xₖ})`), so `∇ log Z(θ)` is the mean of the
  tilted law `∝ e^{θᵀx - V(x)}` (`hasFDerivAt_logPart`, `integral_gibbs_tilt_coord`).
  This is the multivariate Tweedie formula used for Lemma A.7(1) of Core 29.
* **The score bound** (`score_certificate`), the analytic step of Core 29's
  Lemma 4.5: for `U` `K`-strongly convex and differentiable at `c` with
  gradient `g`, `∫ ‖x - c‖²_K e^{-U} ≤ d ∫ e^{-U} - ∫ gᵀ(x - c) e^{-U}`. It
  combines Lemma A.2(i) (`score_identity_le`) with
  `U'(x; x - c) ≥ gᵀ(x - c) + ‖x - c‖²_K` (`dirDeriv_ge_grad`).

Nothing is assumed.
-/

@[expose] public section

open Set MeasureTheory Filter Matrix Metric
open scoped ENNReal Topology

namespace StatFoundations

variable {ι : Type*} [Fintype ι]

/-! ### Linear functionals and quadratic forms -/

/-- `v ↦ gᵀv` as a continuous linear functional. -/
noncomputable def dotL (g : ι → ℝ) : (ι → ℝ) →L[ℝ] ℝ :=
  ∑ k, g k • ContinuousLinearMap.proj k

theorem dotL_apply (g v : ι → ℝ) : dotL g v = g ⬝ᵥ v := by
  simp [dotL, dotProduct]

theorem dotL_smul (a : ℝ) (g : ι → ℝ) : dotL (a • g) = a • dotL g :=
  ContinuousLinearMap.ext fun v => by
    rw [FunLike.coe_smul, Pi.smul_apply, dotL_apply, dotL_apply, smul_dotProduct, smul_eq_mul]

theorem dotL_add (g h : ι → ℝ) : dotL (g + h) = dotL g + dotL h :=
  ContinuousLinearMap.ext fun v => by
    rw [FunLike.coe_add, Pi.add_apply, dotL_apply, dotL_apply, dotL_apply, add_dotProduct]

theorem dotL_sub (g h : ι → ℝ) : dotL (g - h) = dotL g - dotL h :=
  ContinuousLinearMap.ext fun v => by
    rw [FunLike.coe_sub, Pi.sub_apply, dotL_apply, dotL_apply, dotL_apply, sub_dotProduct]

theorem dotL_neg (g : ι → ℝ) : dotL (-g) = -dotL g :=
  ContinuousLinearMap.ext fun v => by
    rw [FunLike.coe_neg, Pi.neg_apply, dotL_apply, dotL_apply, neg_dotProduct]

theorem dotL_sum {α : Type*} (s : Finset α) (g : α → ι → ℝ) :
    dotL (∑ a ∈ s, g a) = ∑ a ∈ s, dotL (g a) := by
  refine ContinuousLinearMap.ext fun v => ?_
  simp only [dotL_apply, FunLike.coe_sum, Finset.sum_apply, sum_dotProduct]

theorem dotL_injective {g h : ι → ℝ} [DecidableEq ι] (e : dotL g = dotL h) : g = h := funext fun k => by
  have := congrArg (fun L => L (Pi.single k 1)) e
  simpa [dotL_apply] using this

theorem continuous_dotL : Continuous (dotL : (ι → ℝ) → (ι → ℝ) →L[ℝ] ℝ) := by
  show Continuous fun g : ι → ℝ => ∑ k, g k • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : ι => ℝ) k
  exact continuous_finsetSum _ fun k _ => (continuous_apply k).smul continuous_const

/-- `v ↦ Hv` as a continuous linear map. -/
noncomputable def mulVecL {κ : Type*} [Fintype κ] (H : Matrix κ ι ℝ) : (ι → ℝ) →L[ℝ] (κ → ℝ) :=
  LinearMap.toContinuousLinearMap (Matrix.mulVecLin H)

theorem mulVecL_apply {κ : Type*} [Fintype κ] (H : Matrix κ ι ℝ) (v : ι → ℝ) :
    mulVecL H v = H *ᵥ v := by
  simp [mulVecL]

theorem dotL_comp_mulVecL {κ : Type*} [Fintype κ] (H : Matrix κ ι ℝ) (g : κ → ℝ) :
    (dotL g).comp (mulVecL H) = dotL (Hᵀ *ᵥ g) :=
  ContinuousLinearMap.ext fun v => by
    rw [ContinuousLinearMap.comp_apply, dotL_apply, dotL_apply, mulVecL_apply, dotProduct_mulVec,
      mulVec_transpose]

/-- **The gradient of a quadratic form**: `∇(xᵀSx) = (S + Sᵀ)x`. -/
theorem hasFDerivAt_quad (S : Matrix ι ι ℝ) (x : ι → ℝ) :
    HasFDerivAt (fun y => y ⬝ᵥ (S *ᵥ y)) (dotL (S *ᵥ x + Sᵀ *ᵥ x)) x := by
  have hk := fun k (_ : k ∈ (Finset.univ : Finset ι)) =>
    (hasFDerivAt_apply (𝕜 := ℝ) k x).mul
      (HasFDerivAt.sum fun j (_ : j ∈ (Finset.univ : Finset ι)) =>
        (hasFDerivAt_apply (𝕜 := ℝ) j x).const_mul (S k j))
  have hsum := HasFDerivAt.sum hk
  refine (hsum.congr_fderiv (ContinuousLinearMap.ext fun v => ?_)).congr_of_eventuallyEq
    (Eventually.of_forall fun y => ?_)
  rotate_left
  · simp only [Finset.sum_apply, Pi.mul_apply]
    rfl
  have e1 : ∑ k, x k * ∑ j, S k j * v j = (Sᵀ *ᵥ x) ⬝ᵥ v := by
    show x ⬝ᵥ (S *ᵥ v) = _
    rw [dotProduct_mulVec, mulVec_transpose]
  have e2 : ∑ k, (∑ j, S k j * x j) * v k = (S *ᵥ x) ⬝ᵥ v := rfl
  simp only [FunLike.coe_sum, Finset.sum_apply, FunLike.coe_add, Pi.add_apply,
    FunLike.coe_smul, Pi.smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul]
  rw [Finset.sum_add_distrib, dotL_apply, add_dotProduct, e1, e2, add_comm]

/-- `|uᵀv| ≤ d ‖u‖ ‖v‖` (sup norms). -/
theorem abs_dot_le (u v : ι → ℝ) : |u ⬝ᵥ v| ≤ (Fintype.card ι : ℝ) * ‖u‖ * ‖v‖ := by
  rw [dotProduct]
  calc |∑ k, u k * v k| ≤ ∑ k, |u k * v k| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ _k : ι, ‖u‖ * ‖v‖ := Finset.sum_le_sum fun k _ => by
        rw [abs_mul]
        exact mul_le_mul (by simpa [Real.norm_eq_abs] using norm_le_pi_norm u k)
          (by simpa [Real.norm_eq_abs] using norm_le_pi_norm v k) (abs_nonneg _) (norm_nonneg _)
    _ = (Fintype.card ι : ℝ) * ‖u‖ * ‖v‖ := by
        rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
        ring

theorem norm_dotL_le (g : ι → ℝ) : ‖dotL g‖ ≤ (Fintype.card ι : ℝ) * ‖g‖ :=
  ContinuousLinearMap.opNorm_le_bound _ (by positivity) fun v => by
    rw [dotL_apply, Real.norm_eq_abs]
    exact abs_dot_le g v

/-! ### Tilted families -/

section Tilt

variable [DecidableEq ι] {K : Matrix ι ι ℝ} {V : (ι → ℝ) → ℝ}

omit [DecidableEq ι] in
theorem StrongConvexWith.tilt (hV : StrongConvexWith K V) (θ : ι → ℝ) :
    StrongConvexWith K fun x => V x - θ ⬝ᵥ x := by
  have e : (fun x => V x + (0 + (-θ) ⬝ᵥ x)) = fun x => V x - θ ⬝ᵥ x :=
    funext fun x => by rw [neg_dotProduct]; ring
  rw [← e]
  exact hV.add_affine 0 (-θ)

theorem integrable_exp_tilt (hK : K.PosDef) (hV : StrongConvexWith K V) (θ : ι → ℝ) :
    Integrable fun x => Real.exp (θ ⬝ᵥ x - V x) := by
  have hU := hV.tilt θ
  have hUm : Measurable fun x => V x - θ ⬝ᵥ x := hU.continuous.measurable
  have h := integrable_toReal_of_lintegral_ne_top
    (f := fun x => ENNReal.ofReal (Real.exp (-(V x - θ ⬝ᵥ x))))
    (ENNReal.measurable_ofReal.comp (Real.continuous_exp.measurable.comp hUm.neg)).aemeasurable
    (hU.lintegral_exp_neg_lt_top hK).ne
  refine h.congr (ae_of_all _ fun x => ?_)
  show (ENNReal.ofReal (Real.exp (-(V x - θ ⬝ᵥ x)))).toReal = Real.exp (θ ⬝ᵥ x - V x)
  rw [ENNReal.toReal_ofReal (Real.exp_pos _).le]
  congr 1
  ring

theorem integrable_dot_mul_tilt (hK : K.PosDef) (hV : StrongConvexWith K V) (θ b : ι → ℝ) :
    Integrable fun x => b ⬝ᵥ x * Real.exp (θ ⬝ᵥ x - V x) := by
  have hlin : ∀ a : ι → ℝ, Continuous fun x : ι → ℝ => a ⬝ᵥ x := fun a =>
    continuous_const.dotProduct continuous_id
  refine ((integrable_exp_tilt hK hV (θ + b)).add (integrable_exp_tilt hK hV (θ - b))).mono'
    ((hlin b).mul (Real.continuous_exp.comp ((hlin θ).sub hV.continuous))).aestronglyMeasurable
    (ae_of_all _ fun x => ?_)
  simp only [Pi.add_apply]
  rw [Real.norm_eq_abs, abs_mul, abs_of_pos (Real.exp_pos _), add_dotProduct, sub_dotProduct]
  have h : |b ⬝ᵥ x| ≤ Real.exp (b ⬝ᵥ x) + Real.exp (-(b ⬝ᵥ x)) := by
    rcases abs_cases (b ⬝ᵥ x) with ⟨h, -⟩ | ⟨h, -⟩ <;> rw [h]
    · linarith [Real.add_one_le_exp (b ⬝ᵥ x), Real.exp_pos (-(b ⬝ᵥ x))]
    · linarith [Real.add_one_le_exp (-(b ⬝ᵥ x)), Real.exp_pos (b ⬝ᵥ x)]
  have e1 : Real.exp (θ ⬝ᵥ x + b ⬝ᵥ x - V x) = Real.exp (b ⬝ᵥ x) * Real.exp (θ ⬝ᵥ x - V x) := by
    rw [← Real.exp_add]
    congr 1
    ring
  have e2 : Real.exp (θ ⬝ᵥ x - b ⬝ᵥ x - V x)
      = Real.exp (-(b ⬝ᵥ x)) * Real.exp (θ ⬝ᵥ x - V x) := by
    rw [← Real.exp_add]
    congr 1
    ring
  rw [e1, e2]
  have := mul_le_mul_of_nonneg_right h (Real.exp_pos (θ ⬝ᵥ x - V x)).le
  linarith

theorem integrable_coord_mul_tilt (hK : K.PosDef) (hV : StrongConvexWith K V) (θ : ι → ℝ)
    (k : ι) : Integrable fun x : ι → ℝ => x k * Real.exp (θ ⬝ᵥ x - V x) :=
  (integrable_dot_mul_tilt hK hV θ (Pi.single k 1)).congr
    (ae_of_all _ fun x => by simp only [single_dotProduct, one_mul])

/-- The partition function of the tilted family: `Z(θ) = ∫ e^{θᵀx - V(x)} dx`. -/
noncomputable def partZ (V : (ι → ℝ) → ℝ) (θ : ι → ℝ) : ℝ := ∫ x, Real.exp (θ ⬝ᵥ x - V x)

/-- The unnormalized first moments `∫ x e^{θᵀx - V(x)} dx`. -/
noncomputable def partM (V : (ι → ℝ) → ℝ) (θ : ι → ℝ) : ι → ℝ :=
  fun k => ∫ x, x k * Real.exp (θ ⬝ᵥ x - V x)

/-- The mean of the tilted law `∝ e^{θᵀx - V(x)}`. -/
noncomputable def tmean (V : (ι → ℝ) → ℝ) (θ : ι → ℝ) : ι → ℝ := (partZ V θ)⁻¹ • partM V θ

/-- `log Z(θ)`. -/
noncomputable def logPart (V : (ι → ℝ) → ℝ) (θ : ι → ℝ) : ℝ := Real.log (partZ V θ)

omit [DecidableEq ι] in
theorem partZ_eq (hVc : Continuous V) (θ : ι → ℝ) :
    partZ V θ = (gibbsNorm fun x => V x - θ ⬝ᵥ x).toReal := by
  have hc : Continuous fun x : ι → ℝ => Real.exp (θ ⬝ᵥ x - V x) :=
    Real.continuous_exp.comp ((continuous_const.dotProduct continuous_id).sub hVc)
  rw [partZ, integral_eq_lintegral_of_nonneg_ae (ae_of_all _ fun x => (Real.exp_pos _).le)
    hc.aestronglyMeasurable, gibbsNorm]
  congr 1
  refine lintegral_congr fun x => ?_
  congr 2
  show θ ⬝ᵥ x - V x = -(V x - θ ⬝ᵥ x)
  ring

theorem partZ_pos (hK : K.PosDef) (hV : StrongConvexWith K V) (θ : ι → ℝ) : 0 < partZ V θ := by
  rw [partZ_eq hV.continuous θ]
  exact ENNReal.toReal_pos (gibbsNorm_ne_zero (hV.tilt θ).continuous.measurable)
    (gibbsNorm_ne_top hK (hV.tilt θ))

theorem gibbsNorm_tilt_eq (hK : K.PosDef) (hV : StrongConvexWith K V) (θ : ι → ℝ) :
    (gibbsNorm fun x => V x - θ ⬝ᵥ x) = ENNReal.ofReal (partZ V θ) := by
  rw [partZ_eq hV.continuous θ, ENNReal.ofReal_toReal (gibbsNorm_ne_top hK (hV.tilt θ))]

theorem exp_logPart (hK : K.PosDef) (hV : StrongConvexWith K V) (θ : ι → ℝ) :
    Real.exp (logPart V θ) = partZ V θ :=
  Real.exp_log (partZ_pos hK hV θ)

omit [DecidableEq ι] in
/-- `e^{2d‖x‖} ≤ 1 + Σₖ (e^{2d xₖ} + e^{-2d xₖ})`. -/
lemma exp_norm_le (x : ι → ℝ) :
    Real.exp (2 * (Fintype.card ι : ℝ) * ‖x‖)
      ≤ 1 + ∑ k, (Real.exp (2 * (Fintype.card ι : ℝ) * x k)
        + Real.exp (-(2 * (Fintype.card ι : ℝ) * x k))) := by
  set d : ℝ := (Fintype.card ι : ℝ) with hd
  have hnn : 0 ≤ ∑ k, (Real.exp (2 * d * x k) + Real.exp (-(2 * d * x k))) :=
    Finset.sum_nonneg fun k _ => by positivity
  rcases isEmpty_or_nonempty ι with hι | hι
  · simp [hd]
  · obtain ⟨k, hk⟩ := Finite.exists_max fun j => |x j|
    have hxk : ‖x‖ ≤ |x k| := (pi_norm_le_iff_of_nonneg (abs_nonneg _)).2 fun j => by
      rw [Real.norm_eq_abs]
      exact hk j
    have h1 : Real.exp (2 * d * ‖x‖) ≤ Real.exp (2 * d * |x k|) :=
      Real.exp_le_exp.2 (mul_le_mul_of_nonneg_left hxk (by positivity))
    have h2 : Real.exp (2 * d * |x k|) ≤ Real.exp (2 * d * x k) + Real.exp (-(2 * d * x k)) := by
      rcases abs_cases (x k) with ⟨h, -⟩ | ⟨h, -⟩ <;> rw [h]
      · linarith [Real.exp_pos (-(2 * d * x k))]
      · rw [show 2 * d * -x k = -(2 * d * x k) by ring]
        linarith [Real.exp_pos (2 * d * x k)]
    have h3 := Finset.single_le_sum (f := fun j => Real.exp (2 * d * x j) + Real.exp (-(2 * d * x j)))
      (fun j _ => by positivity) (Finset.mem_univ k)
    beta_reduce at h3
    linarith

/-- **The gradient of the partition function**: `∇Z(θ₀) = ∫ x e^{θ₀ᵀx - V(x)} dx`. -/
theorem hasFDerivAt_partZ (hK : K.PosDef) (hV : StrongConvexWith K V) (θ0 : ι → ℝ) :
    HasFDerivAt (partZ V) (dotL (partM V θ0)) θ0 := by
  set d : ℝ := (Fintype.card ι : ℝ) with hd
  have hd0 : 0 ≤ d := Nat.cast_nonneg _
  have hVc := hV.continuous
  have hlin : ∀ θ : ι → ℝ, Continuous fun x : ι → ℝ => θ ⬝ᵥ x := fun θ =>
    continuous_const.dotProduct continuous_id
  have hcont : ∀ θ : ι → ℝ, Continuous fun x => Real.exp (θ ⬝ᵥ x - V x) := fun θ =>
    Real.continuous_exp.comp ((hlin θ).sub hVc)
  set bnd : (ι → ℝ) → ℝ := fun x => Real.exp (θ0 ⬝ᵥ x - V x)
    + ∑ k, (Real.exp ((θ0 + Pi.single k (2 * d)) ⬝ᵥ x - V x)
      + Real.exp ((θ0 - Pi.single k (2 * d)) ⬝ᵥ x - V x)) with hbnd_def
  have hbnd : Integrable bnd := (integrable_exp_tilt hK hV θ0).add
    (integrable_finsetSum _ fun k _ =>
      (integrable_exp_tilt hK hV _).add (integrable_exp_tilt hK hV _))
  have hbnd_eq : ∀ x, bnd x = Real.exp (θ0 ⬝ᵥ x - V x)
      * (1 + ∑ k, (Real.exp (2 * d * x k) + Real.exp (-(2 * d * x k)))) := fun x => by
    have ep : ∀ k, Real.exp ((θ0 + Pi.single k (2 * d)) ⬝ᵥ x - V x)
        = Real.exp (θ0 ⬝ᵥ x - V x) * Real.exp (2 * d * x k) := fun k => by
      rw [add_dotProduct, single_dotProduct, ← Real.exp_add]
      congr 1
      ring
    have em : ∀ k, Real.exp ((θ0 - Pi.single k (2 * d)) ⬝ᵥ x - V x)
        = Real.exp (θ0 ⬝ᵥ x - V x) * Real.exp (-(2 * d * x k)) := fun k => by
      rw [sub_dotProduct, single_dotProduct, ← Real.exp_add]
      congr 1
      ring
    simp only [hbnd_def, ep, em, mul_add, mul_one, Finset.mul_sum]
  have h_bound : ∀ᵐ x ∂(volume : Measure (ι → ℝ)), ∀ θ ∈ ball θ0 1,
      ‖Real.exp (θ ⬝ᵥ x - V x) • dotL x‖ ≤ bnd x := ae_of_all _ fun x θ hθ => by
    have hθ' : ‖θ - θ0‖ < 1 := by rwa [mem_ball, dist_eq_norm] at hθ
    have hsh : θ ⬝ᵥ x - V x ≤ θ0 ⬝ᵥ x - V x + d * ‖x‖ := by
      have h := abs_dot_le (θ - θ0) x
      have h2 : (θ - θ0) ⬝ᵥ x = θ ⬝ᵥ x - θ0 ⬝ᵥ x := sub_dotProduct _ _ _
      have h3 := mul_le_mul_of_nonneg_left
        (mul_le_mul_of_nonneg_right hθ'.le (norm_nonneg x)) hd0
      linarith [le_abs_self ((θ - θ0) ⬝ᵥ x)]
    have hx1 : d * ‖x‖ ≤ Real.exp (d * ‖x‖) := by linarith [Real.add_one_le_exp (d * ‖x‖)]
    calc ‖Real.exp (θ ⬝ᵥ x - V x) • dotL x‖ = Real.exp (θ ⬝ᵥ x - V x) * ‖dotL x‖ := by
          rw [norm_smul, Real.norm_eq_abs, abs_of_pos (Real.exp_pos _)]
      _ ≤ Real.exp (θ0 ⬝ᵥ x - V x + d * ‖x‖) * (d * ‖x‖) :=
          mul_le_mul (Real.exp_le_exp.2 hsh) (norm_dotL_le x) (norm_nonneg _) (Real.exp_pos _).le
      _ ≤ Real.exp (θ0 ⬝ᵥ x - V x + d * ‖x‖) * Real.exp (d * ‖x‖) :=
          mul_le_mul_of_nonneg_left hx1 (Real.exp_pos _).le
      _ = Real.exp (θ0 ⬝ᵥ x - V x) * Real.exp (2 * d * ‖x‖) := by
          rw [← Real.exp_add, ← Real.exp_add]
          congr 1
          ring
      _ ≤ Real.exp (θ0 ⬝ᵥ x - V x)
            * (1 + ∑ k, (Real.exp (2 * d * x k) + Real.exp (-(2 * d * x k)))) :=
          mul_le_mul_of_nonneg_left (exp_norm_le x) (Real.exp_pos _).le
      _ = bnd x := (hbnd_eq x).symm
  have h_diff : ∀ᵐ x ∂(volume : Measure (ι → ℝ)), ∀ θ ∈ ball θ0 1,
      HasFDerivAt (fun θ => Real.exp (θ ⬝ᵥ x - V x)) (Real.exp (θ ⬝ᵥ x - V x) • dotL x) θ :=
    ae_of_all _ fun x θ _ => by
      have h1 : HasFDerivAt (fun θ : ι → ℝ => θ ⬝ᵥ x - V x) (dotL x) θ := by
        have e : (fun θ : ι → ℝ => θ ⬝ᵥ x - V x) = fun θ => dotL x θ - V x :=
          funext fun θ => by rw [dotL_apply, dotProduct_comm]
        rw [e]
        exact (dotL x).hasFDerivAt.sub_const (V x)
      exact h1.exp
  have hF'meas : AEStronglyMeasurable (fun x => Real.exp (θ0 ⬝ᵥ x - V x) • dotL x) volume :=
    ((hcont θ0).smul continuous_dotL).aestronglyMeasurable
  have hmain := hasFDerivAt_integral_of_dominated_of_fderiv_le (μ := volume)
    (F := fun θ x => Real.exp (θ ⬝ᵥ x - V x))
    (F' := fun θ x => Real.exp (θ ⬝ᵥ x - V x) • dotL x) (x₀ := θ0) (bound := bnd)
    (ball_mem_nhds θ0 one_pos) (Eventually.of_forall fun θ => (hcont θ).aestronglyMeasurable)
    (integrable_exp_tilt hK hV θ0) hF'meas h_bound hbnd h_diff
  have hInt' : Integrable (fun x => Real.exp (θ0 ⬝ᵥ x - V x) • dotL x) :=
    hbnd.mono' hF'meas (h_bound.mono fun x hx => hx θ0 (mem_ball_self one_pos))
  refine hmain.congr_fderiv (ContinuousLinearMap.ext fun v => ?_)
  rw [ContinuousLinearMap.integral_apply hInt', dotL_apply]
  simp only [FunLike.coe_smul, Pi.smul_apply, dotL_apply, smul_eq_mul]
  calc ∫ x, Real.exp (θ0 ⬝ᵥ x - V x) * (x ⬝ᵥ v)
      = ∫ x, ∑ k, x k * Real.exp (θ0 ⬝ᵥ x - V x) * v k :=
        integral_congr_ae (ae_of_all _ fun x => by
          show Real.exp (θ0 ⬝ᵥ x - V x) * (x ⬝ᵥ v) = ∑ k, x k * Real.exp (θ0 ⬝ᵥ x - V x) * v k
          rw [show x ⬝ᵥ v = ∑ k, x k * v k from rfl, Finset.mul_sum]
          exact Finset.sum_congr rfl fun k _ => by ring)
    _ = ∑ k, (∫ x, x k * Real.exp (θ0 ⬝ᵥ x - V x)) * v k := by
        rw [integral_finsetSum _ fun k _ => (integrable_coord_mul_tilt hK hV θ0 k).mul_const _]
        exact Finset.sum_congr rfl fun k _ => integral_mul_const _ _
    _ = partM V θ0 ⬝ᵥ v := rfl

/-- **Tweedie's formula**: `∇ log Z(θ₀)` is the mean of the tilted law. -/
theorem hasFDerivAt_logPart (hK : K.PosDef) (hV : StrongConvexWith K V) (θ0 : ι → ℝ) :
    HasFDerivAt (logPart V) (dotL (tmean V θ0)) θ0 := by
  have h := (hasFDerivAt_partZ hK hV θ0).log (partZ_pos hK hV θ0).ne'
  rw [tmean, dotL_smul]
  exact h

omit [DecidableEq ι] in
/-- The mean of the Gibbs law `∝ e^{-(V - θᵀx)}` is `tmean V θ`. -/
theorem integral_gibbs_tilt_coord (hV : StrongConvexWith K V) (θ : ι → ℝ) (k : ι) :
    ∫ x, x k ∂gibbs (fun x => V x - θ ⬝ᵥ x) = tmean V θ k := by
  have hUc : Continuous fun x => V x - θ ⬝ᵥ x := (hV.tilt θ).continuous
  have hZ0 := gibbsNorm_ne_zero hUc.measurable
  rw [gibbs, integral_withDensity_eq_integral_toReal_smul (measurable_gibbsDens hUc.measurable)
    (ae_of_all _ fun x => ENNReal.div_lt_top ENNReal.ofReal_ne_top hZ0)]
  have hZ : (∫⁻ y, ENNReal.ofReal (Real.exp (-(V y - θ ⬝ᵥ y)))).toReal = partZ V θ := by
    rw [partZ_eq hV.continuous θ]
    rfl
  have e : ∀ x, (gibbsDens (fun x => V x - θ ⬝ᵥ x) x).toReal • x k
      = (partZ V θ)⁻¹ * (x k * Real.exp (θ ⬝ᵥ x - V x)) := fun x => by
    simp only [gibbsDens, ENNReal.toReal_div, smul_eq_mul]
    rw [ENNReal.toReal_ofReal (Real.exp_pos _).le, hZ]
    have : -(V x - θ ⬝ᵥ x) = θ ⬝ᵥ x - V x := by ring
    rw [this]
    ring
  simp_rw [e]
  rw [integral_const_mul]
  rfl

end Tilt

/-! ### The score bound -/

section Score

variable {K : Matrix ι ι ℝ} {U : (ι → ℝ) → ℝ}

/-- **Strong convexity along a ray from a point of differentiability**:
`U'(x; x - c) ≥ gᵀ(x - c) + ‖x - c‖²_K` when `∇U(c) = g`. -/
theorem dirDeriv_ge_grad (hK : K.PosSemidef) (hU : StrongConvexWith K U)
    {g c : ι → ℝ} (hg : HasFDerivAt U (dotL g) c) (x : ι → ℝ) :
    g ⬝ᵥ (x - c) + (x - c) ⬝ᵥ (K *ᵥ (x - c)) ≤ dirDeriv U c x := by
  have hψ := hU.ray c (x - c)
  have hd := hasDerivWithinAt_dirDeriv hU.1 c x
  rw [hasDerivWithinAt_iff_tendsto_slope,
    sdiff_singleton_eq_self (by simp : (1 : ℝ) ∉ Ioi 1)] at hd
  set w := x - c with hw
  set a := w ⬝ᵥ (K *ᵥ w) with ha_def
  have ha : 0 ≤ a := by
    have h := hK.dotProduct_mulVec_nonneg w
    simpa using h
  have e1 : c + (1 : ℝ) • w = x := by simp [hw]
  have e0 : c + (0 : ℝ) • w = c := by simp
  -- the slope of `ψ` on `[0, 1]` is at least `ψ'(0) = gᵀw`
  have hd0 : HasDerivAt (fun s : ℝ => U (c + s • w) - a / 2 * s ^ 2) (g ⬝ᵥ w) 0 := by
    have hf : HasDerivAt (fun s : ℝ => c + s • w) ((1 : ℝ) • w) 0 :=
      ((hasDerivAt_id (0 : ℝ)).smul_const w).const_add c
    have h1 := hg.comp_hasDerivAt_of_eq (0 : ℝ) hf e0.symm
    have h2 : HasDerivAt (fun s : ℝ => a / 2 * s ^ 2) 0 0 := by
      simpa using (hasDerivAt_pow 2 (0 : ℝ)).const_mul (a / 2)
    have h3 := h1.sub h2
    rw [one_smul, dotL_apply, sub_zero] at h3
    exact h3
  have hsl := hψ.le_slope_of_hasDerivAt (mem_univ 0) (mem_univ 1) zero_lt_one hd0
  rw [slope_def_field] at hsl
  simp only [e1, e0] at hsl
  have hsl' : g ⬝ᵥ w ≤ U x - U c - a / 2 := by
    norm_num at hsl
    linarith
  refine ge_of_tendsto hd ?_
  filter_upwards [self_mem_nhdsWithin] with t (ht : 1 < t)
  have ht0 : 0 < t := by linarith
  have ht1 : 0 < t - 1 := by linarith
  -- convexity of `ψ` at `1 = (1 - 1/t)·0 + (1/t)·t`
  have hc := hψ.2 (mem_univ (0 : ℝ)) (mem_univ t)
    (div_nonneg ht1.le ht0.le : (0 : ℝ) ≤ (t - 1) / t) (by positivity : (0 : ℝ) ≤ 1 / t)
    (by rw [← add_div, sub_add_cancel, div_self ht0.ne'])
  have harg : ((t - 1) / t) • (0 : ℝ) + (1 / t) • t = 1 := by
    rw [smul_zero, zero_add, smul_eq_mul, one_div, inv_mul_cancel₀ ht0.ne']
  rw [harg] at hc
  simp only [smul_eq_mul, e1, e0] at hc
  have hc' : t * (U x - a / 2) ≤ (t - 1) * U c + (U (c + t • w) - a / 2 * t ^ 2) := by
    have h3 := mul_le_mul_of_nonneg_left hc ht0.le
    have e : t * ((t - 1) / t * (U c - a / 2 * 0 ^ 2) + 1 / t * (U (c + t • w) - a / 2 * t ^ 2))
        = (t - 1) * U c + (U (c + t • w) - a / 2 * t ^ 2) := by
      have := ht0.ne'
      field_simp
      ring
    rw [e] at h3
    linarith
  rw [slope_def_field]
  show g ⬝ᵥ w + a ≤ (U (c + t • w) - U (c + (1 : ℝ) • w)) / (t - 1)
  rw [e1, le_div_iff₀ ht1]
  nlinarith [mul_le_mul_of_nonneg_left hsl' ht1.le, mul_nonneg ha (mul_nonneg ht1.le ht1.le)]

/-- **The score bound** (the analytic step of Core 29's Lemma 4.5). For `U`
`K`-strongly convex (`K ≻ 0`) with `∇U(c) = g`,
`∫ ‖x - c‖²_K e^{-U} ≤ d ∫ e^{-U} - ∫ gᵀ(x - c) e^{-U}`, all integrands integrable. -/
theorem score_certificate [DecidableEq ι] (hK : K.PosDef) (hU : StrongConvexWith K U)
    {g c : ι → ℝ} (hg : HasFDerivAt U (dotL g) c) :
    Integrable (fun x => (x - c) ⬝ᵥ (K *ᵥ (x - c)) * Real.exp (-U x)) ∧
      Integrable (fun x => g ⬝ᵥ (x - c) * Real.exp (-U x)) ∧
      ∫ x, (x - c) ⬝ᵥ (K *ᵥ (x - c)) * Real.exp (-U x)
        ≤ Fintype.card ι * (∫ x, Real.exp (-U x)) - ∫ x, g ⬝ᵥ (x - c) * Real.exp (-U x) := by
  obtain ⟨hD, hDle⟩ := score_identity_le hK hU c
  have hUc : Continuous U := hU.continuous
  have hlin : Integrable fun x => g ⬝ᵥ (x - c) * Real.exp (-U x) :=
    ((integrable_dot_mul_tilt hK hU 0 g).sub ((integrable_exp_tilt hK hU 0).const_mul (g ⬝ᵥ c))).congr
      (ae_of_all _ fun x => by
        simp only [Pi.sub_apply, zero_dotProduct, zero_sub, dotProduct_sub]
        ring)
  have hqc : Continuous fun x : ι → ℝ => (x - c) ⬝ᵥ (K *ᵥ (x - c)) * Real.exp (-U x) :=
    ((continuous_id.sub continuous_const).dotProduct
      (continuous_const.matrix_mulVec (continuous_id.sub continuous_const))).mul
      (Real.continuous_exp.comp hUc.neg)
  have hpt : ∀ x, (x - c) ⬝ᵥ (K *ᵥ (x - c)) * Real.exp (-U x)
      ≤ dirDeriv U c x * Real.exp (-U x) - g ⬝ᵥ (x - c) * Real.exp (-U x) := fun x => by
    have h := dirDeriv_ge_grad hK.posSemidef hU hg x
    have := mul_le_mul_of_nonneg_right h (Real.exp_pos (-U x)).le
    linarith
  have hq0 : ∀ x, 0 ≤ (x - c) ⬝ᵥ (K *ᵥ (x - c)) * Real.exp (-U x) := fun x => by
    have h := hK.posSemidef.dotProduct_mulVec_nonneg (x - c)
    simp only [star_trivial] at h
    exact mul_nonneg h (Real.exp_pos _).le
  have hqi : Integrable fun x => (x - c) ⬝ᵥ (K *ᵥ (x - c)) * Real.exp (-U x) :=
    (hD.sub hlin).mono' hqc.aestronglyMeasurable (ae_of_all _ fun x => by
      rw [Real.norm_eq_abs, abs_of_nonneg (hq0 x)]
      exact hpt x)
  refine ⟨hqi, hlin, ?_⟩
  calc ∫ x, (x - c) ⬝ᵥ (K *ᵥ (x - c)) * Real.exp (-U x)
      ≤ ∫ x, (dirDeriv U c x * Real.exp (-U x) - g ⬝ᵥ (x - c) * Real.exp (-U x)) :=
        integral_mono hqi (hD.sub hlin) hpt
    _ = (∫ x, dirDeriv U c x * Real.exp (-U x)) - ∫ x, g ⬝ᵥ (x - c) * Real.exp (-U x) :=
        integral_sub hD hlin
    _ ≤ _ := by linarith

end Score

end StatFoundations
