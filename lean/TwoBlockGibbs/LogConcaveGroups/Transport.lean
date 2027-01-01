module

public import TwoBlockGibbs.LogConcaveGroups.SubGaussian
public import StatFoundations.Probability.Gibbs
public import StatFoundations.Analysis.SecondMoment
public import Literature.BobkovLedoux2000

/-!
# Lemma A.4: transport between exponential tilts

For a `K`-strongly convex `V` (`K ≻ 0`) and `θ ∈ ℝ^ι`, let
`μ_θ ∝ e^{θᵀx - V(x)}` (`gibbs (tiltPot V θ)`).

* **(i)** `KL(μ_θ ‖ μ_θ') = log E_θ e^{aᵀx} - E_θ aᵀx ≤ ½‖θ - θ'‖²_{K⁻¹}`,
  `a = θ' - θ` (`subGaussian_of_slc`).
* **(ii) `lemma_A4_ii`.** `W_{2,K}(μ_θ, μ_θ')² ≤ ‖θ - θ'‖²_{K⁻¹}`: E2 with base
  `μ_θ'` and `f = dμ_θ/dμ_θ' = e^{(θ-θ')ᵀx} Z_θ'/Z_θ`, then (i).

Along the way: exponential moments of `μ_θ` (`lintegral_exp_dot`,
`integral_exp_dot`) and integrability of linear functionals.

Uses E1 (through `subGaussian_of_slc`) and E2 as hypotheses.
-/

@[expose] public section

open Matrix MeasureTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

variable {ι : Type} [Fintype ι] [DecidableEq ι] {K : Matrix ι ι ℝ} {V : (ι → ℝ) → ℝ}

/-- The tilted potential `V_θ(x) = V(x) - θᵀx`; `μ_θ = gibbs (tiltPot V θ)`. -/
def tiltPot (V : (ι → ℝ) → ℝ) (θ x : ι → ℝ) : ℝ := V x - θ ⬝ᵥ x

omit [DecidableEq ι] in
theorem strongConvexWith_tiltPot (hV : StrongConvexWith K V) (θ : ι → ℝ) :
    StrongConvexWith K (tiltPot V θ) := by
  have h := hV.add_affine 0 (-θ)
  have e : (fun x => V x + (0 + (-θ) ⬝ᵥ x)) = tiltPot V θ := funext fun x => by
    simp [tiltPot, sub_eq_add_neg]
  rwa [e] at h

omit [DecidableEq ι] in
theorem measurable_tiltPot (hV : StrongConvexWith K V) (θ : ι → ℝ) :
    Measurable (tiltPot V θ) :=
  (strongConvexWith_tiltPot hV θ).continuous.measurable

omit [Fintype ι] [DecidableEq ι] in
theorem exp_tiltPot_mul [Fintype ι] (θ b x : ι → ℝ) :
    Real.exp (-tiltPot V θ x) * Real.exp (b ⬝ᵥ x) = Real.exp (-tiltPot V (θ + b) x) := by
  rw [← Real.exp_add]
  congr 1
  simp only [tiltPot, add_dotProduct]
  ring

omit [DecidableEq ι] in
/-- **Exponential moments of a tilt:** `E_θ e^{bᵀx} = Z_{θ+b} / Z_θ`. -/
theorem lintegral_exp_dot (hV : StrongConvexWith K V) (θ b : ι → ℝ) :
    ∫⁻ x, ENNReal.ofReal (Real.exp (b ⬝ᵥ x)) ∂gibbs (tiltPot V θ)
      = gibbsNorm (tiltPot V (θ + b)) * (gibbsNorm (tiltPot V θ))⁻¹ := by
  have hb : Measurable fun x : ι → ℝ => b ⬝ᵥ x :=
    (continuous_const.dotProduct continuous_id).measurable
  rw [lintegral_gibbs (measurable_tiltPot hV θ) (by fun_prop)]
  congr 1
  unfold gibbsNorm
  refine lintegral_congr fun x => ?_
  rw [← ENNReal.ofReal_mul (Real.exp_pos _).le, exp_tiltPot_mul]

theorem integrable_exp_dot (hK : K.PosDef) (hV : StrongConvexWith K V) (θ b : ι → ℝ) :
    Integrable (fun x => Real.exp (b ⬝ᵥ x)) (gibbs (tiltPot V θ)) := by
  have hb : Measurable fun x : ι → ℝ => Real.exp (b ⬝ᵥ x) :=
    Real.continuous_exp.measurable.comp (continuous_const.dotProduct continuous_id).measurable
  refine ⟨hb.aestronglyMeasurable,
    (hasFiniteIntegral_iff_ofReal (ae_of_all _ fun x => (Real.exp_pos _).le)).2 ?_⟩
  rw [lintegral_exp_dot hV]
  exact ENNReal.mul_lt_top
    (lt_top_iff_ne_top.2 (gibbsNorm_ne_top hK (strongConvexWith_tiltPot hV _)))
    (ENNReal.inv_lt_top.2 (pos_iff_ne_zero.2 (gibbsNorm_ne_zero (measurable_tiltPot hV θ))))

omit [DecidableEq ι] in
theorem integral_exp_dot (hV : StrongConvexWith K V) (θ b : ι → ℝ) :
    ∫ x, Real.exp (b ⬝ᵥ x) ∂gibbs (tiltPot V θ)
      = (gibbsNorm (tiltPot V (θ + b))).toReal * ((gibbsNorm (tiltPot V θ)).toReal)⁻¹ := by
  have hb : Measurable fun x : ι → ℝ => Real.exp (b ⬝ᵥ x) :=
    Real.continuous_exp.measurable.comp (continuous_const.dotProduct continuous_id).measurable
  rw [integral_eq_lintegral_of_nonneg_ae (ae_of_all _ fun x => (Real.exp_pos _).le)
    hb.aestronglyMeasurable, lintegral_exp_dot hV, ENNReal.toReal_mul, ENNReal.toReal_inv]

/-- Linear functionals are integrable under a tilt. -/
theorem integrable_dot (hK : K.PosDef) (hV : StrongConvexWith K V) (θ b : ι → ℝ) :
    Integrable (fun x => b ⬝ᵥ x) (gibbs (tiltPot V θ)) := by
  refine ((integrable_exp_dot hK hV θ b).add (integrable_exp_dot hK hV θ (-b))).mono'
    (continuous_const.dotProduct continuous_id).measurable.aestronglyMeasurable
    (ae_of_all _ fun x => ?_)
  simpa [Real.norm_eq_abs] using abs_le_exp_add_exp_neg (b ⬝ᵥ x)

/-- **Lemma A.4(ii).** For a `K`-strongly convex `V` (`K ≻ 0`), the tilts
`μ_θ ∝ e^{θᵀx - V(x)}` satisfy `W_{2,K}(μ_θ, μ_θ')² ≤ ‖θ - θ'‖²_{K⁻¹}`. -/
theorem lemma_A4_ii (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hK : K.PosDef)
    (hV : StrongConvexWith K V) (θ θ' : ι → ℝ) :
    optCost (costK K) (gibbs (tiltPot V θ)) (gibbs (tiltPot V θ'))
      ≤ ENNReal.ofReal ((θ - θ') ⬝ᵥ (K⁻¹ *ᵥ (θ - θ'))) := by
  have hU := strongConvexWith_tiltPot hV θ
  have hU' := strongConvexWith_tiltPot hV θ'
  have := isProbabilityMeasure_gibbs hK hU
  have := isProbabilityMeasure_gibbs hK hU'
  set Z := gibbsNorm (tiltPot V θ) with hZ
  set Z' := gibbsNorm (tiltPot V θ') with hZ'
  have hZ0 : Z ≠ 0 := gibbsNorm_ne_zero (measurable_tiltPot hV θ)
  have hZt : Z ≠ ⊤ := gibbsNorm_ne_top hK hU
  have hZ0' : Z' ≠ 0 := gibbsNorm_ne_zero (measurable_tiltPot hV θ')
  have hZt' : Z' ≠ ⊤ := gibbsNorm_ne_top hK hU'
  -- the density `f = dμ_θ / dμ_θ'`
  set f : (ι → ℝ) → ℝ≥0∞ := fun x => ENNReal.ofReal (Real.exp ((θ - θ') ⬝ᵥ x)) * (Z' * Z⁻¹)
    with hfdef
  have hf : Measurable f :=
    (ENNReal.measurable_ofReal.comp (Real.continuous_exp.measurable.comp
      (continuous_const.dotProduct continuous_id).measurable)).mul_const _
  have hdens : (gibbs (tiltPot V θ')).withDensity f = gibbs (tiltPot V θ) := by
    unfold gibbs
    rw [← withDensity_mul _ (measurable_gibbsDens (measurable_tiltPot hV θ')) hf]
    congr 1
    funext x
    simp only [Pi.mul_apply, gibbsDens_eq, hfdef]
    have hθ : θ' + (θ - θ') = θ := by abel
    calc ENNReal.ofReal (Real.exp (-tiltPot V θ' x)) * Z'⁻¹
          * (ENNReal.ofReal (Real.exp ((θ - θ') ⬝ᵥ x)) * (Z' * Z⁻¹))
        = ENNReal.ofReal (Real.exp (-tiltPot V θ' x))
            * ENNReal.ofReal (Real.exp ((θ - θ') ⬝ᵥ x)) * (Z'⁻¹ * Z') * Z⁻¹ := by ring
      _ = ENNReal.ofReal (Real.exp (-tiltPot V θ x)) * Z⁻¹ := by
        rw [ENNReal.inv_mul_cancel hZ0' hZt', mul_one,
          ← ENNReal.ofReal_mul (Real.exp_pos _).le, exp_tiltPot_mul, hθ]
  -- the hypotheses of E2
  have h1 : ∫⁻ x, f x ∂gibbs (tiltPot V θ') = 1 := by
    have h := congrArg (fun m : Measure (ι → ℝ) => m univ) hdens
    simp only [withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ] at h
    rw [h]
    exact measure_univ
  have hmom : ∃ x₀, ∫⁻ x, costK K x x₀ ∂(gibbs (tiltPot V θ')).withDensity f < ⊤ := by
    obtain ⟨xs, hmin⟩ := hU.exists_isMin hK
    refine ⟨xs, ?_⟩
    rw [hdens]
    have hq : Continuous fun x : ι → ℝ => (x - xs) ⬝ᵥ (K *ᵥ (x - xs)) :=
      (continuous_id.sub continuous_const).dotProduct
        (continuous_const.matrix_mulVec (continuous_id.sub continuous_const))
    have hcm : Measurable fun x => costK K x xs :=
      ENNReal.measurable_ofReal.comp hq.measurable
    rw [lintegral_gibbs (measurable_tiltPot hV θ) hcm]
    have hle : ∫⁻ x, ENNReal.ofReal (Real.exp (-tiltPot V θ x)) * costK K x xs
        ≤ (Fintype.card ι : ℝ≥0∞) * Z := by
      refine le_of_eq_of_le (lintegral_congr fun x => ?_) (second_moment_le_of_min hK hU hmin)
      have hq0 : 0 ≤ (x - xs) ⬝ᵥ (K *ᵥ (x - xs)) := by
        simpa using hK.posSemidef.dotProduct_mulVec_nonneg (x - xs)
      rw [costK, mul_comm, ← ENNReal.ofReal_mul hq0]
    exact ENNReal.mul_lt_top
      (lt_of_le_of_lt hle (ENNReal.mul_lt_top (ENNReal.natCast_lt_top _)
        (lt_top_iff_ne_top.2 hZt)))
      (ENNReal.inv_lt_top.2 (pos_iff_ne_zero.2 hZ0))
  -- `log f` is affine
  have hZr : 0 < Z.toReal := ENNReal.toReal_pos hZ0 hZt
  have hZr' : 0 < Z'.toReal := ENNReal.toReal_pos hZ0' hZt'
  set L := Real.log (Z'.toReal * Z.toReal⁻¹) with hL
  have hlog : (fun x => Real.log (f x).toReal) = fun x => (θ - θ') ⬝ᵥ x + L := by
    funext x
    simp only [hfdef]
    rw [ENNReal.toReal_mul, ENNReal.toReal_ofReal (Real.exp_pos _).le, ENNReal.toReal_mul,
      ENNReal.toReal_inv, Real.log_mul (Real.exp_pos _).ne'
        (mul_pos hZr' (inv_pos.2 hZr)).ne', Real.log_exp]
  have hint : Integrable (fun x => Real.log (f x).toReal)
      ((gibbs (tiltPot V θ')).withDensity f) := by
    rw [hdens, hlog]
    exact (integrable_dot hK hV θ (θ - θ')).add (integrable_const L)
  have hT := hE2 ι K (tiltPot V θ') hK hU' f hf h1 hmom hint
  rw [hdens, hlog] at hT
  -- the entropy is `log E_θ e^{aᵀx} - E_θ aᵀx`, `a = θ' - θ`
  have hKL : ∫ x, ((θ - θ') ⬝ᵥ x + L) ∂gibbs (tiltPot V θ)
      ≤ 1 / 2 * ((θ - θ') ⬝ᵥ (K⁻¹ *ᵥ (θ - θ'))) := by
    have hsg : Real.log (∫ x, Real.exp ((θ' - θ) ⬝ᵥ x) ∂gibbs (tiltPot V θ))
        - ∫ x, (θ' - θ) ⬝ᵥ x ∂gibbs (tiltPot V θ)
        ≤ 1 / 2 * ((θ' - θ) ⬝ᵥ (K⁻¹ *ᵥ (θ' - θ))) :=
      subGaussian_of_slc hE1 hK (measurable_gibbsDens (measurable_tiltPot hV θ))
        (lintegral_gibbsDens hK hU) (slc_gibbsDens hU) (gibbsDens_ne_zero hK hU) (θ' - θ)
    have hθ : θ + (θ' - θ) = θ' := by abel
    have hneg : θ' - θ = -(θ - θ') := (neg_sub θ θ').symm
    rw [integral_exp_dot hV, hθ, ← hZ', ← hZ, ← hL] at hsg
    rw [integral_add (integrable_dot hK hV θ (θ - θ')) (integrable_const L)]
    have hc : ∫ _x, L ∂gibbs (tiltPot V θ) = L := by simp
    have hm : ∫ x, (θ' - θ) ⬝ᵥ x ∂gibbs (tiltPot V θ)
        = -∫ x, (θ - θ') ⬝ᵥ x ∂gibbs (tiltPot V θ) := by
      rw [← integral_neg]
      simp only [hneg, neg_dotProduct]
    have hqq : (θ' - θ) ⬝ᵥ (K⁻¹ *ᵥ (θ' - θ)) = (θ - θ') ⬝ᵥ (K⁻¹ *ᵥ (θ - θ')) := by
      rw [hneg, mulVec_neg, neg_dotProduct, dotProduct_neg, neg_neg]
    rw [hc]
    rw [hm, hqq] at hsg
    linarith
  calc optCost (costK K) (gibbs (tiltPot V θ)) (gibbs (tiltPot V θ'))
      ≤ 2 * ENNReal.ofReal (∫ x, ((θ - θ') ⬝ᵥ x + L) ∂gibbs (tiltPot V θ)) := hT
    _ ≤ 2 * ENNReal.ofReal (1 / 2 * ((θ - θ') ⬝ᵥ (K⁻¹ *ᵥ (θ - θ')))) :=
        by gcongr
    _ = ENNReal.ofReal ((θ - θ') ⬝ᵥ (K⁻¹ *ᵥ (θ - θ'))) := by
        rw [← ENNReal.ofReal_ofNat 2, ← ENNReal.ofReal_mul (by norm_num)]
        congr 1
        ring

end TwoBlockGibbs.LogConcaveGroups
