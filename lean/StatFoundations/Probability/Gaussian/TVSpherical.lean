import StatFoundations.Probability.TotalVariation.Basic
import StatFoundations.Probability.Gaussian.Diagonal
import StatFoundations.Probability.Gaussian.ChiLaw

/-!
# Total variation between centred spherical normals

Moved from `Core27/Lemma2.lean` (round 2c, 31 Dec 2026).

For `0 < s < s'` and `m = card J ≥ 1`, with `r = s'/s`,

    TV(N(0, s I_m), N(0, s' I_m)) = erf_m(√(r/(r−1) · m ln r / 2)) − erf_m(√(1/(r−1) · m ln r / 2)),

the right side being `sphericalTV m r`. By Scheffé (F2), the variance-`s`
density is larger exactly on the ball `‖x‖² ≤ m ln r · s s'/(s' − s)`
(`dens_le_iff`), and each law gives the ball an `erf_m` probability
(`pi_gaussian_ball`).

**Assumption.** F7, the χ law, as the hypothesis `ChiNormLaw J` (see
`ChiLaw.lean`). Everything else is proved. Core 27 calls `sphericalTV`
`dTerm` and uses `tv_pi_gaussianReal` in its Lemma 2.
-/

open Real MeasureTheory ProbabilityTheory Set Matrix WithLp
open scoped RealInnerProductSpace ENNReal

namespace StatFoundations

/-- The TV between `N(0, s I_m)` and `N(0, s' I_m)` as a function of
`r = s'/s` (`tv_pi_gaussianReal`); `0` for `r ≤ 1`. -/
noncomputable def sphericalTV (m : ℕ) (r : ℝ) : ℝ :=
  if 1 < r then
    erfN m (√(r / (r - 1) * ((m : ℝ) * log r / 2))) - erfN m (√(1 / (r - 1) * ((m : ℝ) * log r / 2)))
  else 0

/-- The product of `m` centred 1-D normal densities with variance `v`. -/
lemma prod_gaussianPDFReal {J : Type*} [Fintype J] (v : NNReal) (z : J → ℝ) :
    ∏ j, gaussianPDFReal 0 v (z j)
      = (√(2 * π * v))⁻¹ ^ Fintype.card J * exp (-(∑ j, z j ^ 2) / (2 * v)) := by
  simp only [gaussianPDFReal, sub_zero]
  rw [Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, ← Real.exp_sum]
  congr 2
  rw [neg_div, Finset.sum_div, ← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun j _ => neg_div _ _

/-- **Where one block density exceeds the other.** For `0 < s < s'`, the
variance-`s'` density is at most the variance-`s` density exactly when
`Q ≤ m ln(s'/s) · s s'/(s' − s)`, with `Q = Σ xⱼ²`. -/
lemma dens_le_iff (m : ℕ) {s s' : ℝ} (hs : 0 < s) (hss : s < s') (Q : ℝ) :
    (√(2 * π * s'))⁻¹ ^ m * exp (-Q / (2 * s')) ≤ (√(2 * π * s))⁻¹ ^ m * exp (-Q / (2 * s))
      ↔ Q ≤ m * log (s' / s) * (s * s' / (s' - s)) := by
  have hs' : 0 < s' := hs.trans hss
  have hd : 0 < s' - s := by linarith
  have hπ : 0 < 2 * π := by positivity
  have hA : 0 < (√(2 * π * s'))⁻¹ ^ m * exp (-Q / (2 * s')) := by positivity
  have hB : 0 < (√(2 * π * s))⁻¹ ^ m * exp (-Q / (2 * s)) := by positivity
  have c1 : (√(2 * π * s'))⁻¹ ^ m ≠ 0 := by positivity
  have c2 : (√(2 * π * s))⁻¹ ^ m ≠ 0 := by positivity
  rw [← Real.log_le_log_iff hA hB, Real.log_mul c1 (Real.exp_pos _).ne',
    Real.log_mul c2 (Real.exp_pos _).ne', Real.log_pow, Real.log_pow, Real.log_exp, Real.log_exp,
    Real.log_inv, Real.log_inv, Real.log_sqrt (by positivity : (0 : ℝ) ≤ 2 * π * s'),
    Real.log_sqrt (by positivity : (0 : ℝ) ≤ 2 * π * s), Real.log_mul hπ.ne' hs'.ne',
    Real.log_mul hπ.ne' hs.ne', Real.log_div hs'.ne' hs.ne']
  obtain ⟨K, hKdef⟩ : ∃ K : ℝ, K = (s' - s) / (2 * s * s') := ⟨_, rfl⟩
  have hK : 0 < K := by rw [hKdef]; positivity
  have hQK : -Q / (2 * s') = -Q / (2 * s) + Q * K := by
    rw [hKdef]
    field_simp
    ring
  have hXK : (m : ℝ) * (log s' - log s) * (s * s' / (s' - s)) * K
      = (m : ℝ) * (log s' - log s) / 2 := by
    rw [hKdef]
    field_simp
  constructor
  · intro h
    by_contra hc
    push Not at hc
    have := mul_lt_mul_of_pos_right hc hK
    linarith
  · intro h
    have := mul_le_mul_of_nonneg_right h hK.le
    linarith

/-- `diag(c) x = c • x`. -/
lemma toEuclideanCLM_diagonal_const {J : Type*} [Fintype J] [DecidableEq J] (c : ℝ)
    (x : EuclideanSpace ℝ J) : toEuclideanCLM (𝕜 := ℝ) (diagonal fun _ : J => c) x = c • x := by
  ext j
  simp [mulVec_diagonal]

/-- **Ball probabilities of a spherical normal.** Under F7, for `v > 0` and
`α ≥ 0`, `Π_J N(0, v){‖x‖ ≤ α} = erf_m(α / √v / √2)`, `m = card J ≥ 1`. -/
theorem pi_gaussian_ball {J : Type} [Fintype J] [DecidableEq J] (hF7 : ChiNormLaw J)
    (hm : 1 ≤ Fintype.card J) {v : ℝ} (hv : 0 < v) {α : ℝ} (hα : 0 ≤ α) :
    (Measure.pi fun _ : J => gaussianReal 0 v.toNNReal).real (toLp 2 ⁻¹' {y | ‖y‖ ≤ α})
      = erfN (Fintype.card J) (α / √v / √2) := by
  have hsv : 0 < √v := Real.sqrt_pos.2 hv
  have hdiag := multivariateGaussian_diagonal (ι := J) (v := fun _ => v) (fun _ => hv.le)
  have hW : diagonal (fun _ : J => (√v)⁻¹) * diagonal (fun _ : J => v)
      * (diagonal fun _ : J => (√v)⁻¹)ᴴ = 1 := by
    rw [diagonal_conjTranspose, diagonal_mul_diagonal, diagonal_mul_diagonal, ← diagonal_one]
    congr 1
    funext j
    simp only [Pi.star_apply, star_trivial]
    rw [mul_comm ((√v)⁻¹) v, mul_assoc, ← mul_inv, Real.mul_self_sqrt hv.le,
      mul_inv_cancel₀ hv.ne']
  have h3 := multivariateGaussian_ball hF7 hm 0 (PosSemidef.diagonal (d := fun _ : J => v) fun _ => hv.le) hW
    (α := α / √v) (by positivity)
  have hset : {x : EuclideanSpace ℝ J |
      ‖toEuclideanCLM (𝕜 := ℝ) (diagonal fun _ : J => (√v)⁻¹) (x - 0)‖ ≤ α / √v}
      = {y | ‖y‖ ≤ α} := by
    ext x
    simp only [mem_ofPred_eq, sub_zero, toEuclideanCLM_diagonal_const, norm_smul, norm_inv,
      Real.norm_eq_abs, abs_of_pos hsv]
    rw [div_eq_inv_mul]
    constructor
    · intro h
      exact le_of_mul_le_mul_left h (inv_pos.2 hsv)
    · intro h
      exact mul_le_mul_of_nonneg_left h (inv_pos.2 hsv).le
  rw [hset, hdiag] at h3
  rw [← h3]
  simp only [Measure.real]
  rw [← MeasurableEquiv.coe_toLp, MeasurableEquiv.map_apply]

/-- **TV between spherical normals.** Under F7, for `0 < s < s'`,
`TV(Π_J N(0, s), Π_J N(0, s')) = sphericalTV m (s'/s)`, `m = card J ≥ 1`.
(Core 27, proof of Lemma 2, steps 2.5–2.7.) -/
theorem tv_pi_gaussianReal {J : Type} [Fintype J] [DecidableEq J] (hF7 : ChiNormLaw J)
    (hm : 1 ≤ Fintype.card J) {s s' : ℝ} (hs : 0 < s) (hss : s < s') :
    tv (Measure.pi fun _ : J => gaussianReal 0 s.toNNReal)
        (Measure.pi fun _ : J => gaussianReal 0 s'.toNNReal)
      = sphericalTV (Fintype.card J) (s' / s) := by
  have hs' : 0 < s' := hs.trans hss
  have hd : s' - s ≠ 0 := by linarith
  have hr : 1 < s' / s := (one_lt_div hs).2 hss
  have hlog : 0 < log (s' / s) := Real.log_pos hr
  have hs0 : s ≠ 0 := hs.ne'
  have hs'0 : s' ≠ 0 := hs'.ne'
  set t : ℝ := (Fintype.card J : ℝ) * log (s' / s) * (s * s' / (s' - s)) with htdef
  have hm0 : (0 : ℝ) < Fintype.card J := by exact_mod_cast hm
  have ht : 0 ≤ t := by
    rw [htdef]
    have : 0 < s' - s := by linarith
    exact mul_nonneg (mul_nonneg hm0.le hlog.le) (div_nonneg (mul_nonneg hs.le hs'.le) this.le)
  -- densities
  have hvs : s.toNNReal ≠ 0 := (Real.toNNReal_pos.2 hs).ne'
  have hvs' : s'.toNNReal ≠ 0 := (Real.toNNReal_pos.2 hs').ne'
  have hPs := pi_gaussianReal_withDensity (J := J) hvs
  have hPs' := pi_gaussianReal_withDensity (J := J) hvs'
  have hf : Measurable fun x : J → ℝ => ENNReal.ofReal (∏ j, gaussianPDFReal 0 s.toNNReal (x j)) :=
    Measurable.ennreal_ofReal
      (Finset.measurable_prod _ fun j _ => (measurable_gaussianPDFReal 0 _).comp
        (measurable_pi_apply j))
  have hg : Measurable fun x : J → ℝ =>
      ENNReal.ofReal (∏ j, gaussianPDFReal 0 s'.toNNReal (x j)) :=
    Measurable.ennreal_ofReal
      (Finset.measurable_prod _ fun j _ => (measurable_gaussianPDFReal 0 _).comp
        (measurable_pi_apply j))
  have : IsProbabilityMeasure ((Measure.pi fun _ : J => (volume : Measure ℝ)).withDensity
      fun x => ENNReal.ofReal (∏ j, gaussianPDFReal 0 s.toNNReal (x j))) :=
    hPs ▸ (inferInstance : IsProbabilityMeasure (Measure.pi fun _ : J => gaussianReal 0 s.toNNReal))
  have : IsProbabilityMeasure ((Measure.pi fun _ : J => (volume : Measure ℝ)).withDensity
      fun x => ENNReal.ofReal (∏ j, gaussianPDFReal 0 s'.toNNReal (x j))) :=
    hPs' ▸ (inferInstance : IsProbabilityMeasure (Measure.pi fun _ : J => gaussianReal 0 s'.toNNReal))
  have hS := scheffe' (Measure.pi fun _ : J => (volume : Measure ℝ)) hf hg
  rw [← hPs, ← hPs'] at hS
  -- the Scheffé set is the ball `‖x‖ ≤ √t`
  have hset : {x : J → ℝ | ENNReal.ofReal (∏ j, gaussianPDFReal 0 s'.toNNReal (x j))
      ≤ ENNReal.ofReal (∏ j, gaussianPDFReal 0 s.toNNReal (x j))}
      = toLp 2 ⁻¹' {y : EuclideanSpace ℝ J | ‖y‖ ≤ √t} := by
    ext z
    simp only [mem_ofPred_eq, mem_preimage]
    rw [ENNReal.ofReal_le_ofReal_iff
        (Finset.prod_nonneg fun j _ => gaussianPDFReal_nonneg 0 s.toNNReal (z j)),
      prod_gaussianPDFReal, prod_gaussianPDFReal, Real.coe_toNNReal _ hs.le,
      Real.coe_toNNReal _ hs'.le, dens_le_iff (Fintype.card J) hs hss, ← htdef]
    have hn : ‖toLp 2 z‖ ^ 2 = ∑ j, z j ^ 2 := by
      rw [EuclideanSpace.real_norm_sq_eq]
    rw [← hn]
    constructor
    · intro h
      calc ‖toLp 2 z‖ = √(‖toLp 2 z‖ ^ 2) := (Real.sqrt_sq (norm_nonneg _)).symm
        _ ≤ √t := Real.sqrt_le_sqrt h
    · intro h
      calc ‖toLp 2 z‖ ^ 2 ≤ √t ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h 2
        _ = t := Real.sq_sqrt ht
  rw [hS, hset, pi_gaussian_ball hF7 hm hs (Real.sqrt_nonneg t),
    pi_gaussian_ball hF7 hm hs' (Real.sqrt_nonneg t)]
  simp only [sphericalTV, hr, ↓reduceIte]
  have e1 : √t / √s / √2 = √(s' / s / (s' / s - 1) * ((Fintype.card J : ℝ) * log (s' / s) / 2)) := by
    rw [← Real.sqrt_div ht s, ← Real.sqrt_div (div_nonneg ht hs.le) 2]
    congr 1
    rw [htdef]
    field_simp
  have e2 : √t / √s' / √2 = √(1 / (s' / s - 1) * ((Fintype.card J : ℝ) * log (s' / s) / 2)) := by
    rw [← Real.sqrt_div ht s', ← Real.sqrt_div (div_nonneg ht hs'.le) 2]
    congr 1
    rw [htdef]
    field_simp
  rw [e1, e2]

end StatFoundations
