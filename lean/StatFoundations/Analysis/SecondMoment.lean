module

public import StatFoundations.Analysis.ConvexGrowth
public import StatFoundations.Analysis.ConvexIBP
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.LinearAlgebra.AffineSpace.AffineMap
public import Mathlib.Order.LiminfLimsup
public import Mathlib.MeasureTheory.Group.LIntegral
public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic

/-!
# Second moment about the mode of a strongly log-concave density

**Lemma A.2(ii) of Core 29** (`second_moment_le_of_min`). If `U` is
`K`-strongly convex (`K ≻ 0`) and `x⋆` minimizes `U`, then
`∫ ‖x - x⋆‖²_K e^{-U(x)} dx ≤ d ∫ e^{-U}`, that is, `E‖X - x⋆‖²_K ≤ d` for
`X ∝ e^{-U}`.

**Proof, without derivatives of `U`.** Core 29 integrates by parts against
the a.e. gradient. Here the same identity is used in its scaling form,
which needs no gradient. Along each ray `s ↦ x⋆ + s v`, strong convexity and
the minimum at `s = 0` give `U(x⋆ + (1 + h)v) - U(x⋆ + v) ≥ h ‖v‖²_K`
(`ray_incr`). Integrating over `v` and scaling `v ↦ (1 + h)v`
(`lintegral_comp_smul_pi`, Jacobian `(1 + h)^d`):
`∫ [e^{-U(x⋆+v)} - e^{-U(x⋆+(1+h)v)}] / h dv = (1 - (1 + h)^{-d}) / h · Z ≤ d Z`
(`scale_bound`), while the integrand is at least
`e^{-U(x⋆+v)} (1 - e^{-h‖v‖²_K}) / h → ‖v‖²_K e^{-U(x⋆+v)}`. Fatou's lemma
finishes. The integrands are non-negative because `U` increases along rays
from its minimizer.

Also `StrongConvexWith.exists_isMin`: a minimizer exists.

Nothing is assumed.
-/

@[expose] public section

open Set MeasureTheory Filter Matrix
open scoped ENNReal Topology

namespace StatFoundations

/-- Affine functions on `ℝ` are convex. -/
lemma convexOn_affine_real (c k : ℝ) : ConvexOn ℝ univ fun s : ℝ => c + k * s := by
  refine ⟨convex_univ, fun x _ y _ a b _ _ hab => le_of_eq ?_⟩
  simp only [smul_eq_mul]
  linear_combination (-c) * hab

/-- **Increments along a ray from the minimum.** If `g(s) - (q/2)s²` is
convex, `q ≥ 0`, and `g` is minimal at `0`, then
`g(1 + h) - g(1) ≥ q h` for `h > 0`. -/
lemma ray_incr {g : ℝ → ℝ} {q : ℝ} (hq : 0 ≤ q)
    (hH : ConvexOn ℝ univ fun s => g s - q / 2 * s ^ 2) (hmin : ∀ s, g 0 ≤ g s) {h : ℝ}
    (hh : 0 < h) : q * h ≤ g (1 + h) - g 1 := by
  set H := fun s => g s - q / 2 * s ^ 2 with hHdef
  have key : ∀ t, 0 < t → t < 1 → -(q / 2) * t ≤ (H (1 + h) - H 1) / h := by
    intro t ht0 ht1
    have h1 := hH.slope_mono_adjacent (mem_univ 0) (mem_univ 1) ht0 ht1
    have h2 := hH.slope_mono_adjacent (mem_univ t) (mem_univ (1 + h)) ht1
      (by linarith : (1 : ℝ) < 1 + h)
    have h3 : -(q / 2) * t ≤ (H t - H 0) / (t - 0) := by
      rw [sub_zero, le_div_iff₀ ht0]
      have := hmin t
      simp only [hHdef]
      nlinarith
    rw [show (1 + h) - 1 = h by ring] at h2
    linarith
  have hc : Continuous fun t : ℝ => -(q / 2) * t := by fun_prop
  have ht : Tendsto (fun t : ℝ => -(q / 2) * t) (𝓝[>] 0) (𝓝 0) := by
    have := (hc.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Ioi (0 : ℝ)))
    simpa using this
  have hS : 0 ≤ (H (1 + h) - H 1) / h := by
    refine le_of_tendsto ht ?_
    filter_upwards [Ioo_mem_nhdsGT (show (0 : ℝ) < 1 by norm_num)] with t ht
    exact key t ht.1 ht.2
  have hSH : 0 ≤ H (1 + h) - H 1 := by
    have := mul_nonneg hS hh.le
    rwa [div_mul_cancel₀ _ hh.ne'] at this
  simp only [hHdef] at hSH
  nlinarith [mul_nonneg hq (sq_nonneg h)]

/-- `(1 + 1/N)^{-d} ≥ 1 - d/N`, in the form `N(1 - (1 + 1/N)^{-d}) ≤ d`. -/
lemma scale_bound (N : ℝ) (hN : 0 < N) (d : ℕ) : N * (1 - ((1 + 1 / N) ^ d)⁻¹) ≤ d := by
  have e1 : ((1 + 1 / N) ^ d)⁻¹ = (1 + -(1 / (N + 1))) ^ d := by
    rw [← inv_pow, one_add_div hN.ne', inv_div, ← sub_eq_add_neg,
      one_sub_div (by linarith : N + 1 ≠ 0), add_sub_cancel_right]
  have hb := one_add_mul_le_pow (show (-2 : ℝ) ≤ -(1 / (N + 1)) by
    have : 0 ≤ 1 / (N + 1) := by positivity
    have : 1 / (N + 1) ≤ 1 := by rw [div_le_one (by linarith)]; linarith
    linarith) d
  rw [e1]
  have hd : (0 : ℝ) ≤ d := Nat.cast_nonneg d
  have h1 : 1 - (1 + -(1 / (N + 1))) ^ d ≤ d * (1 / (N + 1)) := by linarith
  have h2 : N * (d * (1 / (N + 1))) ≤ d := by
    have h3 : N * (1 / (N + 1)) ≤ 1 := by
      rw [mul_one_div, div_le_one (by linarith)]
      linarith
    nlinarith
  nlinarith [mul_le_mul_of_nonneg_left h1 hN.le]

variable {ι : Type*} [Fintype ι]

/-- **Scaling the variable:** `∫ f(Rx) dx = |R^d|⁻¹ ∫ f`. -/
theorem lintegral_comp_smul_pi [DecidableEq ι] {f : (ι → ℝ) → ℝ≥0∞} (hf : Measurable f)
    {R : ℝ} (hR : R ≠ 0) :
    ∫⁻ x, f (R • x) = ENNReal.ofReal |(R ^ Fintype.card ι)⁻¹| * ∫⁻ x, f x := by
  have hdet : (R • (1 : Matrix ι ι ℝ)).det = R ^ Fintype.card ι := by
    simp
  have hV := Real.map_matrix_volume_pi_eq_smul_volume_pi (M := R • (1 : Matrix ι ι ℝ))
    (by rw [hdet]; exact pow_ne_zero _ hR)
  have hfun : (⇑(R • (1 : Matrix ι ι ℝ)).mulVecLin) = fun x => R • x := by
    funext x
    simp
  rw [hfun, hdet] at hV
  rw [← lintegral_map (g := fun x : ι → ℝ => R • x) hf (measurable_id.const_smul R), hV,
    lintegral_smul_measure, smul_eq_mul]

/-- Along a ray, a `K`-strongly convex `U` is `vᵀKv`-strongly convex. -/
theorem StrongConvexWith.ray {K : Matrix ι ι ℝ} {U : (ι → ℝ) → ℝ} (hU : StrongConvexWith K U)
    (xs v : ι → ℝ) :
    ConvexOn ℝ univ fun s : ℝ => U (xs + s • v) - (v ⬝ᵥ (K *ᵥ v)) / 2 * s ^ 2 := by
  have hl : ∀ s : ℝ, AffineMap.lineMap xs (xs + v) s = xs + s • v := fun s => by
    rw [AffineMap.lineMap_apply, vsub_eq_sub, vadd_eq_add, add_sub_cancel_left, add_comm]
  have hG := ConvexOn.comp_affineMap (f := fun x => U x - 1 / 2 * (x ⬝ᵥ (K *ᵥ x)))
    (AffineMap.lineMap xs (xs + v)) hU.2
  rw [preimage_univ] at hG
  refine (hG.add (convexOn_affine_real (1 / 2 * (xs ⬝ᵥ (K *ᵥ xs)))
    (1 / 2 * (xs ⬝ᵥ (K *ᵥ v) + v ⬝ᵥ (K *ᵥ xs))))).congr fun s _ => ?_
  simp only [Pi.add_apply, Function.comp_apply, hl, mulVec_add, mulVec_smul, dotProduct_add,
    add_dotProduct, dotProduct_smul, smul_dotProduct, smul_eq_mul]
  ring

/-- **A strongly convex potential has a minimizer.** -/
theorem StrongConvexWith.exists_isMin [DecidableEq ι] {K : Matrix ι ι ℝ} (hK : K.PosDef)
    {U : (ι → ℝ) → ℝ} (hU : StrongConvexWith K U) : ∃ xs, ∀ x, U xs ≤ U x := by
  obtain ⟨c, ε, hε, hc⟩ := hU.exists_ge_quad hK
  have hUc : Continuous U :=
    continuousOn_univ.1 (ConvexOn.continuousOn (f := U) isOpen_univ hU.1)
  refine hUc.exists_forall_le ?_
  have h1 : Tendsto (fun x : ι → ℝ => c + ε * ‖x‖ ^ 2) (cocompact _) atTop :=
    tendsto_atTop_add_const_left _ c
      (((tendsto_pow_atTop two_ne_zero).comp tendsto_norm_cocompact_atTop).const_mul_atTop hε)
  refine tendsto_atTop_mono (fun x => ?_) h1
  have h2 : ‖x‖ ^ 2 ≤ x ⬝ᵥ x := by
    calc ‖x‖ ^ 2 ≤ Real.sqrt (x ⬝ᵥ x) ^ 2 :=
          pow_le_pow_left₀ (norm_nonneg _) (norm_le_sqrt_dotProduct x) 2
      _ = x ⬝ᵥ x := Real.sq_sqrt (dotProduct_self_nonneg' x)
  nlinarith [hc x]

/-- **Lemma A.2(ii) (second moment about the mode).** If `U` is
`K`-strongly convex, `K ≻ 0`, and `x⋆` minimizes `U`, then
`∫ (x - x⋆)ᵀK(x - x⋆) e^{-U(x)} dx ≤ d ∫ e^{-U}`. -/
theorem second_moment_le_of_min [DecidableEq ι] {K : Matrix ι ι ℝ} (hK : K.PosDef)
    {U : (ι → ℝ) → ℝ} (hU : StrongConvexWith K U) {xs : ι → ℝ} (hmin : ∀ x, U xs ≤ U x) :
    ∫⁻ x, ENNReal.ofReal ((x - xs) ⬝ᵥ (K *ᵥ (x - xs)) * Real.exp (-U x))
      ≤ (Fintype.card ι : ℝ≥0∞) * ∫⁻ x, ENNReal.ofReal (Real.exp (-U x)) := by
  have hUc : Continuous U :=
    continuousOn_univ.1 (ConvexOn.continuousOn (f := U) isOpen_univ hU.1)
  have hUm : Measurable U := hUc.measurable
  set Z := ∫⁻ x, ENNReal.ofReal (Real.exp (-U x)) with hZdef
  have hZ : Z ≠ ⊤ := (hU.lintegral_exp_neg_lt_top hK).ne
  have htr : ∀ F : (ι → ℝ) → ℝ≥0∞, ∫⁻ x, F x = ∫⁻ v, F (xs + v) := fun F =>
    (lintegral_add_left_eq_self F xs).symm
  have hZv : ∫⁻ v, ENNReal.ofReal (Real.exp (-U (xs + v))) = Z :=
    (htr fun x => ENNReal.ofReal (Real.exp (-U x))).symm
  rw [htr]
  simp only [add_sub_cancel_left]
  have hq0 : ∀ v : ι → ℝ, 0 ≤ v ⬝ᵥ (K *ᵥ v) := fun v => by
    simpa using hK.posSemidef.dotProduct_mulVec_nonneg v
  have hincr : ∀ v : ι → ℝ, ∀ h : ℝ, 0 < h →
      v ⬝ᵥ (K *ᵥ v) * h ≤ U (xs + (1 + h) • v) - U (xs + v) := by
    intro v h hh
    have := ray_incr (g := fun s : ℝ => U (xs + s • v)) (hq0 v) (hU.ray xs v)
      (fun s => by simpa using hmin (xs + s • v)) hh
    simpa using this
  -- the integral of each difference quotient is at most `d Z`
  have hstep : ∀ n : ℕ, ∫⁻ v, ENNReal.ofReal (((n : ℝ) + 1) * (Real.exp (-U (xs + v))
      - Real.exp (-U (xs + (1 + 1 / ((n : ℝ) + 1)) • v)))) ≤ (Fintype.card ι : ℝ≥0∞) * Z := by
    intro n
    set N : ℝ := (n : ℝ) + 1 with hN
    have hNpos : 0 < N := by rw [hN]; positivity
    have hh : 0 < 1 / N := one_div_pos.2 hNpos
    have hs0 : 0 < 1 + 1 / N := by linarith
    have hc0 : 0 < ((1 + 1 / N) ^ Fintype.card ι)⁻¹ := inv_pos.2 (pow_pos hs0 _)
    have hBle : ∀ v, Real.exp (-U (xs + (1 + 1 / N) • v)) ≤ Real.exp (-U (xs + v)) := fun v => by
      apply Real.exp_le_exp.2
      have h1 := hincr v (1 / N) hh
      have h2 := mul_nonneg (hq0 v) hh.le
      linarith
    have hsplit : ∫⁻ v, ENNReal.ofReal (Real.exp (-U (xs + v)))
        = (∫⁻ v, ENNReal.ofReal (Real.exp (-U (xs + v)) - Real.exp (-U (xs + (1 + 1 / N) • v))))
          + ∫⁻ v, ENNReal.ofReal (Real.exp (-U (xs + (1 + 1 / N) • v))) := by
      refine (lintegral_congr fun v => ?_).trans (lintegral_add_left (μ := volume)
        (f := fun v => ENNReal.ofReal (Real.exp (-U (xs + v))
          - Real.exp (-U (xs + (1 + 1 / N) • v)))) (by fun_prop)
        (fun v => ENNReal.ofReal (Real.exp (-U (xs + (1 + 1 / N) • v)))))
      rw [← ENNReal.ofReal_add (sub_nonneg.2 (hBle v)) (Real.exp_pos _).le, sub_add_cancel]
    have hscale : ∫⁻ v, ENNReal.ofReal (Real.exp (-U (xs + (1 + 1 / N) • v)))
        = ENNReal.ofReal (((1 + 1 / N) ^ Fintype.card ι)⁻¹) * Z := by
      rw [lintegral_comp_smul_pi (f := fun v => ENNReal.ofReal (Real.exp (-U (xs + v))))
        (by fun_prop) hs0.ne', hZv, abs_of_pos hc0]
    set A := ∫⁻ v, ENNReal.ofReal (Real.exp (-U (xs + v))
      - Real.exp (-U (xs + (1 + 1 / N) • v))) with hA
    have hZeq : Z = A + ENNReal.ofReal (((1 + 1 / N) ^ Fintype.card ι)⁻¹) * Z := by
      refine hZv.symm.trans (hsplit.trans ?_)
      rw [hscale, hA]
    have hAfin : A ≠ ⊤ := by
      intro hA'
      rw [hA', top_add] at hZeq
      exact hZ hZeq
    have hreal : A.toReal = (1 - ((1 + 1 / N) ^ Fintype.card ι)⁻¹) * Z.toReal := by
      have := congrArg ENNReal.toReal hZeq
      rw [ENNReal.toReal_add hAfin (ENNReal.mul_ne_top ENNReal.ofReal_ne_top hZ),
        ENNReal.toReal_mul, ENNReal.toReal_ofReal hc0.le] at this
      linarith
    have hbound := scale_bound N hNpos (Fintype.card ι)
    calc ∫⁻ v, ENNReal.ofReal (N * (Real.exp (-U (xs + v))
          - Real.exp (-U (xs + (1 + 1 / N) • v))))
        = ENNReal.ofReal N * A := by
          rw [hA, ← lintegral_const_mul' _ _ ENNReal.ofReal_ne_top]
          congr 1
          funext v
          rw [ENNReal.ofReal_mul hNpos.le]
      _ = ENNReal.ofReal (N * A.toReal) := by
          rw [ENNReal.ofReal_mul hNpos.le, ENNReal.ofReal_toReal hAfin]
      _ ≤ ENNReal.ofReal (Fintype.card ι * Z.toReal) := by
          apply ENNReal.ofReal_le_ofReal
          rw [hreal, ← mul_assoc]
          exact mul_le_mul_of_nonneg_right hbound ENNReal.toReal_nonneg
      _ = (Fintype.card ι : ℝ≥0∞) * Z := by
          rw [ENNReal.ofReal_mul (Nat.cast_nonneg _), ENNReal.ofReal_toReal hZ,
            ENNReal.ofReal_natCast]
  -- pointwise lower bound for each difference quotient
  have hlow : ∀ n : ℕ, ∀ v : ι → ℝ, ENNReal.ofReal (Real.exp (-U (xs + v)) *
      (v ⬝ᵥ (K *ᵥ v) - (v ⬝ᵥ (K *ᵥ v)) ^ 2 / ((n : ℝ) + 1 + v ⬝ᵥ (K *ᵥ v))))
      ≤ ENNReal.ofReal (((n : ℝ) + 1) * (Real.exp (-U (xs + v))
        - Real.exp (-U (xs + (1 + 1 / ((n : ℝ) + 1)) • v)))) := by
    intro n v
    apply ENNReal.ofReal_le_ofReal
    have h1 := hincr v (1 / ((n : ℝ) + 1)) (by positivity)
    set N : ℝ := (n : ℝ) + 1 with hN
    have hN0 : 0 < N := by rw [hN]; positivity
    set Q := v ⬝ᵥ (K *ᵥ v) with hQ
    have hQ0 : 0 ≤ Q := hq0 v
    set e := Real.exp (-U (xs + v)) with he
    have he0 : 0 < e := Real.exp_pos _
    have hNQ : 0 < N + Q := by linarith
    have hB : Real.exp (-U (xs + (1 + 1 / N) • v)) ≤ e * Real.exp (-(Q / N)) := by
      rw [he, ← Real.exp_add]
      apply Real.exp_le_exp.2
      have : Q * (1 / N) = Q / N := by ring
      linarith
    have hexp : Real.exp (-(Q / N)) ≤ N / (N + Q) := by
      have h3 : Q / N + 1 ≤ Real.exp (Q / N) := Real.add_one_le_exp _
      have h4 : Q / N + 1 = (N + Q) / N := by
        rw [add_div, div_self hN0.ne']
        ring
      rw [h4] at h3
      rw [Real.exp_neg]
      calc (Real.exp (Q / N))⁻¹ ≤ ((N + Q) / N)⁻¹ := inv_anti₀ (div_pos hNQ hN0) h3
        _ = N / (N + Q) := inv_div _ _
    have hB2 : Real.exp (-U (xs + (1 + 1 / N) • v)) ≤ e * (N / (N + Q)) :=
      hB.trans (mul_le_mul_of_nonneg_left hexp he0.le)
    have hid : e * (Q - Q ^ 2 / (N + Q)) = N * (e - e * (N / (N + Q))) := by
      field_simp
      ring
    rw [hid]
    exact mul_le_mul_of_nonneg_left (by linarith) hN0.le
  -- the lower bounds converge to `vᵀKv e^{-U(x⋆+v)}`
  have htend : ∀ v : ι → ℝ, Tendsto (fun n : ℕ => ENNReal.ofReal (Real.exp (-U (xs + v)) *
      (v ⬝ᵥ (K *ᵥ v) - (v ⬝ᵥ (K *ᵥ v)) ^ 2 / ((n : ℝ) + 1 + v ⬝ᵥ (K *ᵥ v))))) atTop
      (𝓝 (ENNReal.ofReal (v ⬝ᵥ (K *ᵥ v) * Real.exp (-U (xs + v))))) := by
    intro v
    apply ENNReal.tendsto_ofReal
    have hden : Tendsto (fun n : ℕ => (n : ℝ) + 1 + v ⬝ᵥ (K *ᵥ v)) atTop atTop :=
      tendsto_atTop_add_const_right _ _
        (tendsto_atTop_add_const_right _ _ tendsto_natCast_atTop_atTop)
    have h0 := (tendsto_const_nhds : Tendsto (fun _ : ℕ => (v ⬝ᵥ (K *ᵥ v)) ^ 2) atTop
      (𝓝 ((v ⬝ᵥ (K *ᵥ v)) ^ 2))).div_atTop hden
    have h1 := (tendsto_const_nhds : Tendsto (fun _ : ℕ => v ⬝ᵥ (K *ᵥ v)) atTop
      (𝓝 (v ⬝ᵥ (K *ᵥ v)))).sub h0
    rw [sub_zero] at h1
    have h2 := h1.const_mul (Real.exp (-U (xs + v)))
    rwa [mul_comm (v ⬝ᵥ (K *ᵥ v))]
  have hfm : ∀ n : ℕ, Measurable fun v : ι → ℝ => ENNReal.ofReal (((n : ℝ) + 1) *
      (Real.exp (-U (xs + v)) - Real.exp (-U (xs + (1 + 1 / ((n : ℝ) + 1)) • v)))) :=
    fun n => by fun_prop
  -- Fatou
  calc ∫⁻ v, ENNReal.ofReal (v ⬝ᵥ (K *ᵥ v) * Real.exp (-U (xs + v)))
      ≤ ∫⁻ v, liminf (fun n : ℕ => ENNReal.ofReal (((n : ℝ) + 1) *
          (Real.exp (-U (xs + v)) - Real.exp (-U (xs + (1 + 1 / ((n : ℝ) + 1)) • v))))) atTop := by
        refine lintegral_mono fun v => ?_
        rw [← (htend v).liminf_eq]
        exact liminf_le_liminf (Eventually.of_forall fun n => hlow n v)
    _ ≤ liminf (fun n : ℕ => ∫⁻ v, ENNReal.ofReal (((n : ℝ) + 1) *
          (Real.exp (-U (xs + v)) - Real.exp (-U (xs + (1 + 1 / ((n : ℝ) + 1)) • v))))) atTop :=
        lintegral_liminf_le hfm
    _ ≤ (Fintype.card ι : ℝ≥0∞) * Z :=
        liminf_le_of_frequently_le' (Eventually.frequently (Eventually.of_forall hstep))

end StatFoundations
