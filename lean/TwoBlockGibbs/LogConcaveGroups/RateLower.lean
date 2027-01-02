module

public import TwoBlockGibbs.LogConcaveGroups.CramerRao
public import TwoBlockGibbs.LogConcaveGroups.L2Rate
public import StatFoundations.Probability.MarkovRateLower
public import Mathlib.MeasureTheory.Integral.Pi

/-!
# Core 29, Theorem 3.1(4): `ρ⋆ ≥ ρ_lo`

**Theorem 3.1(4)** (`theorem3_1_4`). Under the assumptions already in force
for parts (1)–(3) (LC, LB, `P₀ ≻ 0`, Condition R, and E1, which gives
`π_γ` its second moments), if in addition Assumption UB holds and `p > 0`,
then `ρ_lo ≤ ρ⋆ = l2Rate K π_γ`.

The lower bound is a complement to part (3) and plays no role in the sampler:
the bound used for sampling is `ρ⋆ ≤ ρ_hi < 1` (part (3)), which gives
geometric ergodicity and enters the run-length formula.

**Proof.** The γ-chain maps linear functions to linear functions of the
drift `d(γ) = E[γ' | γ] = P₀⁻¹(Λμ_γ + Σᵢ AᵢᵀE[βᵢ | γ])`
(`gammaKernel_dot`: block 2 is Gaussian with mean `mean₂(β)`, and block 1 is
the product of the group conditionals). Since `P₀ d(γ) = Λμ_γ + Σᵢ AᵢᵀE[βᵢ | γ]`,
Lemma A.7(3) in integrated form and `ρ P₀ ⪯ M(C_max)` give the monotone drift
`ρ‖x - y‖²_{P₀} ≤ (x - y)ᵀP₀(d(x) - d(y))` (`drift_mono`), for every `ρ` in
the set whose supremum is `ρ_lo`. `StatFoundations.rate_lower_of_drift` then
gives `ρ ≤ l2Rate`.

**The additional hypotheses.** Only UB and `p > 0` are new relative to
parts (1)–(3). LB, Condition R and E1 are used here only to make `π_γ` a
probability measure with finite second moments (Lemma A.7(2)). `p > 0`
excludes the one-point parameter space.
-/

@[expose] public section

open Matrix MeasureTheory ProbabilityTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

namespace Model

variable {J p q : ℕ} (M : Model J p q) {Cmin Cmax : Fin J → Matrix (Fin q) (Fin q) ℝ}

/-! ### Linear functions under the two blocks -/

theorem noise2_dot (w : Fin p → ℝ) :
    Integrable (fun z => w ⬝ᵥ z) M.noise2 ∧ ∫ z, w ⬝ᵥ z ∂M.noise2 = 0 := by
  have hL : ∀ x : EuclideanSpace ℝ (Fin p),
      w ⬝ᵥ WithLp.ofLp x = innerSL ℝ (WithLp.toLp 2 w) x := fun x => by
    rw [innerSL_apply_apply, EuclideanSpace.inner_eq_star_dotProduct, star_trivial,
      WithLp.ofLp_toLp, dotProduct_comm]
  have hmeas : Measurable fun z : Fin p → ℝ => w ⬝ᵥ z :=
    (continuous_const.dotProduct continuous_id).measurable
  have hI : Integrable (fun x : EuclideanSpace ℝ (Fin p) => innerSL ℝ (WithLp.toLp 2 w) x)
      (multivariateGaussian 0 M.P0⁻¹) :=
    (innerSL ℝ (WithLp.toLp 2 w)).integrable_comp IsGaussian.integrable_id
  unfold noise2
  constructor
  · rw [integrable_map_measure hmeas.aestronglyMeasurable
      (WithLp.measurable_ofLp 2 _).aemeasurable]
    exact hI.congr (ae_of_all _ fun x => (hL x).symm)
  · rw [integral_map (WithLp.measurable_ofLp 2 _).aemeasurable hmeas.aestronglyMeasurable]
    simp only [hL]
    rw [(innerSL ℝ (WithLp.toLp 2 w)).integral_comp_id_comm IsGaussian.integrable_id,
      integral_id_multivariateGaussian, map_zero]

theorem block2_dot (β : Fin J → Fin q → ℝ) (w : Fin p → ℝ) :
    Integrable (fun y => w ⬝ᵥ y) (M.block2 β) ∧ ∫ y, w ⬝ᵥ y ∂M.block2 β = w ⬝ᵥ M.mean2 β := by
  obtain ⟨hi, h0⟩ := M.noise2_dot w
  have hmeas : Measurable fun z : Fin p → ℝ => w ⬝ᵥ z :=
    (continuous_const.dotProduct continuous_id).measurable
  have hadd : Measurable fun z : Fin p → ℝ => M.mean2 β + z := measurable_const_add _
  have hi' : Integrable (fun z => w ⬝ᵥ M.mean2 β + w ⬝ᵥ z) M.noise2 := (integrable_const _).add hi
  rw [M.block2_apply]
  constructor
  · rw [integrable_map_measure hmeas.aestronglyMeasurable hadd.aemeasurable]
    exact hi'.congr (ae_of_all _ fun z => by simp [dotProduct_add])
  · rw [integral_map hadd.aemeasurable hmeas.aestronglyMeasurable]
    simp only [dotProduct_add]
    rw [integral_add (integrable_const _) hi, integral_const, probReal_univ, one_smul, h0,
      add_zero]

theorem block2_abs_le (β : Fin J → Fin q → ℝ) (w : Fin p → ℝ) :
    ∫ y, |w ⬝ᵥ y| ∂M.block2 β ≤ |w ⬝ᵥ M.mean2 β| + ∫ z, |w ⬝ᵥ z| ∂M.noise2 := by
  have hi := (M.noise2_dot w).1
  have hmeas : Measurable fun z : Fin p → ℝ => |w ⬝ᵥ z| :=
    (continuous_const.dotProduct continuous_id).abs.measurable
  have hadd : Measurable fun z : Fin p → ℝ => M.mean2 β + z := measurable_const_add _
  rw [M.block2_apply, integral_map hadd.aemeasurable hmeas.aestronglyMeasurable]
  have hb : Integrable (fun z => |w ⬝ᵥ M.mean2 β| + |w ⬝ᵥ z|) M.noise2 :=
    (integrable_const _).add hi.abs
  calc ∫ z, |w ⬝ᵥ (M.mean2 β + z)| ∂M.noise2
      ≤ ∫ z, (|w ⬝ᵥ M.mean2 β| + |w ⬝ᵥ z|) ∂M.noise2 :=
        integral_mono_of_nonneg (ae_of_all _ fun z => abs_nonneg _) hb
          (ae_of_all _ fun z => by
            show |w ⬝ᵥ (M.mean2 β + z)| ≤ |w ⬝ᵥ M.mean2 β| + |w ⬝ᵥ z|
            rw [dotProduct_add]; exact abs_add_le _ _)
    _ = |w ⬝ᵥ M.mean2 β| + ∫ z, |w ⬝ᵥ z| ∂M.noise2 := by
        rw [integral_add (integrable_const _) hi.abs, integral_const, probReal_univ, one_smul]

theorem integrable_dot_condLaw (hLC : M.LC) (i : Fin J) (γ : Fin p → ℝ) (a : Fin q → ℝ) :
    Integrable (fun b => a ⬝ᵥ b) (M.condLaw i γ) := by
  rw [M.condLaw_eq_gibbs hLC i γ]
  exact integrable_dot_gibbs (M.Psi_posDef i).inv (M.Vpot_strongConvex_Psi hLC i) (M.A i *ᵥ γ) a

theorem integral_dot_condLaw (hLC : M.LC) (i : Fin J) (γ : Fin p → ℝ) (a : Fin q → ℝ) :
    ∫ b, a ⬝ᵥ b ∂M.condLaw i γ = a ⬝ᵥ M.condMean i γ := by
  have hk : ∀ k, Integrable (fun b : Fin q → ℝ => a k * b k) (M.condLaw i γ) := fun k => by
    refine (M.integrable_dot_condLaw hLC i γ (Pi.single k (a k))).congr (ae_of_all _ fun b => ?_)
    simp [single_dotProduct]
  simp only [dotProduct]
  rw [integral_finsetSum _ fun k _ => hk k]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [integral_const_mul]
  rfl

theorem block1_lin (hLC : M.LC) (hLB : M.LB Cmin) (γ : Fin p → ℝ) (u : Fin J → Fin q → ℝ) :
    Integrable (fun β : Fin J → Fin q → ℝ => ∑ i, u i ⬝ᵥ β i) (M.block1 γ) ∧
      ∫ β, ∑ i, u i ⬝ᵥ β i ∂M.block1 γ = ∑ i, u i ⬝ᵥ M.condMean i γ := by
  have : ∀ i, IsProbabilityMeasure (M.condLaw i γ) := fun i => M.condLaw_isProb hLC hLB i γ
  rw [M.block1_eq_pi hLC hLB γ]
  have hint : ∀ i, Integrable (fun β : Fin J → Fin q → ℝ => u i ⬝ᵥ β i)
      (Measure.pi fun i => M.condLaw i γ) := fun i =>
    integrable_comp_eval (μ := fun i => M.condLaw i γ) (f := fun b => u i ⬝ᵥ b)
      (M.integrable_dot_condLaw hLC i γ (u i))
  refine ⟨integrable_finsetSum _ fun i _ => hint i, ?_⟩
  rw [integral_finsetSum _ fun i _ => hint i]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [integral_comp_eval (μ := fun i => M.condLaw i γ) (f := fun b => u i ⬝ᵥ b)
    (M.integrable_dot_condLaw hLC i γ (u i)).aestronglyMeasurable]
  exact M.integral_dot_condLaw hLC i γ (u i)

/-- `wᵀ mean₂(β)` as an affine function of `β`. -/
theorem dot_mean2 (w : Fin p → ℝ) (β : Fin J → Fin q → ℝ) :
    w ⬝ᵥ M.mean2 β = ((M.P0⁻¹)ᵀ *ᵥ w) ⬝ᵥ (M.Lam *ᵥ M.muGamma)
      + ∑ i, (M.A i *ᵥ ((M.P0⁻¹)ᵀ *ᵥ w)) ⬝ᵥ β i := by
  rw [mean2, dotProduct_mulVec w M.P0⁻¹, ← mulVec_transpose, dotProduct_add, dotProduct_sum]
  congr 1
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [dotProduct_mulVec _ (M.A i)ᵀ, vecMul_transpose]

/-- **The drift** `d(γ) = E[γ' | γ] = mean₂(E[β | γ])`. -/
noncomputable def drift (γ : Fin p → ℝ) : Fin p → ℝ := M.mean2 fun i => M.condMean i γ

/-- **The γ-chain on linear functions**: `E[wᵀγ' | γ] = wᵀd(γ)`. -/
theorem gammaKernel_dot (hLC : M.LC) (hLB : M.LB Cmin) (γ w : Fin p → ℝ) :
    Integrable (fun y => w ⬝ᵥ y) (M.gammaKernel γ) ∧
      ∫ y, w ⬝ᵥ y ∂M.gammaKernel γ = w ⬝ᵥ M.drift γ := by
  have := M.isMarkovKernel_block1 hLC hLB
  have := M.isMarkovKernel_block2
  set u : Fin J → Fin q → ℝ := fun i => M.A i *ᵥ ((M.P0⁻¹)ᵀ *ᵥ w)
  set c0 : ℝ := ((M.P0⁻¹)ᵀ *ᵥ w) ⬝ᵥ (M.Lam *ᵥ M.muGamma)
  have hlin := M.block1_lin hLC hLB γ u
  have hm : ∀ β, w ⬝ᵥ M.mean2 β = c0 + ∑ i, u i ⬝ᵥ β i := M.dot_mean2 w
  have hint1 : Integrable (fun β => w ⬝ᵥ M.mean2 β) (M.block1 γ) := by
    simp only [hm]; exact (integrable_const _).add hlin.1
  have hmeas : Measurable fun y : Fin p → ℝ => w ⬝ᵥ y :=
    (continuous_const.dotProduct continuous_id).measurable
  have hInt : Integrable (fun y => w ⬝ᵥ y) ((M.block2 ∘ₖ M.block1) γ) := by
    rw [integrable_comp_iff hmeas.aestronglyMeasurable]
    refine ⟨ae_of_all _ fun β => (M.block2_dot β w).1, ?_⟩
    refine (hint1.abs.add (integrable_const (∫ z, |w ⬝ᵥ z| ∂M.noise2))).mono'
      (hmeas.norm.stronglyMeasurable.integral_kernel (κ := M.block2)).aestronglyMeasurable
      (ae_of_all _ fun β => ?_)
    show ‖∫ z, ‖w ⬝ᵥ z‖ ∂M.block2 β‖ ≤ |w ⬝ᵥ M.mean2 β| + ∫ z, |w ⬝ᵥ z| ∂M.noise2
    rw [Real.norm_eq_abs, abs_of_nonneg (integral_nonneg fun y => norm_nonneg _)]
    simp only [Real.norm_eq_abs]
    exact M.block2_abs_le β w
  refine ⟨hInt, ?_⟩
  show ∫ y, w ⬝ᵥ y ∂(M.block2 ∘ₖ M.block1) γ = _
  rw [Kernel.integral_comp hInt, integral_congr_ae (ae_of_all _ fun β => (M.block2_dot β w).2)]
  simp only [hm]
  rw [integral_add (integrable_const _) hlin.1, integral_const, probReal_univ, one_smul, hlin.2,
    drift, hm]

/-! ### The monotone drift -/

theorem P0_mulVec_drift (hP0 : M.P0.PosDef) (γ : Fin p → ℝ) :
    M.P0 *ᵥ M.drift γ = M.Lam *ᵥ M.muGamma + M.driftSum γ := by
  rw [drift, mean2, mulVec_mulVec, mul_nonsing_inv _ ((isUnit_iff_isUnit_det _).1 hP0.isUnit),
    one_mulVec, driftSum]

/-- **The drift is `ρ`-monotone in `‖·‖_{P₀}`** for every `ρ` with
`ρP₀ ⪯ M(C_max)`. -/
theorem drift_mono (hLC : M.LC) (hUB : M.UB Cmin Cmax) (hP0 : M.P0.PosDef) {ρ : ℝ}
    (hρ : (M.Mmat Cmax - ρ • M.P0).PosSemidef) (x y : Fin p → ℝ) :
    ρ * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y))) ≤ (x - y) ⬝ᵥ (M.P0 *ᵥ (M.drift x - M.drift y)) := by
  rw [mulVec_sub M.P0 (M.drift x) (M.drift y), M.P0_mulVec_drift hP0, M.P0_mulVec_drift hP0, add_sub_add_left_eq_sub]
  have h1 := M.lemma_A7_3 hLC hUB x y
  have h2 := hρ.dotProduct_mulVec_nonneg (x - y)
  simp only [star_trivial, sub_mulVec, smul_mulVec, dotProduct_sub, dotProduct_smul,
    smul_eq_mul] at h2
  linarith

/-! ### The stationary law -/

theorem piGamma_singleton (hp : 0 < p) (x : Fin p → ℝ) : M.piGamma {x} = 0 := by
  have : Nonempty (Fin p) := ⟨⟨0, hp⟩⟩
  rw [piGamma, smul_apply, piGammaU, withDensity_apply _ (measurableSet_singleton x),
    Measure.restrict_eq_zero.mpr (measure_singleton x), lintegral_zero_measure, smul_zero]

theorem memLp_dot_piGamma (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (w : Fin p → ℝ) :
    MemLp (fun x => w ⬝ᵥ x) 2 M.piGamma := by
  obtain ⟨-, -, hq⟩ := M.postMoments hE1 hLC hLB hP0 hR
  have h0 : Integrable (fun y => y ⬝ᵥ (M.P0 *ᵥ y)) M.piGamma := by
    simpa only [sub_zero] using hq 0
  have hc : Continuous fun x : Fin p → ℝ => w ⬝ᵥ x := continuous_const.dotProduct continuous_id
  rw [memLp_two_iff_integrable_sq hc.aestronglyMeasurable]
  refine (h0.const_mul (w ⬝ᵥ (M.P0⁻¹ *ᵥ w))).mono' (hc.pow 2).aestronglyMeasurable
    (ae_of_all _ fun x => ?_)
  rw [Real.norm_eq_abs, abs_of_nonneg (sq_nonneg _)]
  exact dot_sq_le hP0 w x

/-! ### Theorem 3.1(4) -/

/-- **Core 29, Theorem 3.1(4).** Under the assumptions of parts (1)–(3)
(LC, LB, `P₀ ≻ 0`, Condition R, E1), if in addition UB holds and `p > 0`,
then `ρ_lo ≤ ρ⋆`. -/
theorem theorem3_1_4 (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin)
    (hUB : M.UB Cmin Cmax) (hp : 0 < p) : M.rhoLo Cmax ≤ l2Rate M.gammaKernel M.piGamma := by
  have := M.isMarkovKernel_gammaKernel hLC hLB
  have := M.isProbabilityMeasure_piGamma (M.piGammaU_ne_zero hLC)
    (M.piGammaU_ne_top hLC hLB hP0 hR)
  unfold rhoLo
  refine Real.sSup_le (fun ρ hρ => ?_) (l2Rate_nonneg M.gammaKernel)
  obtain ⟨hρ0, hρP⟩ := hρ
  exact rate_lower_of_drift M.gammaKernel (M.gammaKernel_invariant hLC hLB hP0)
    (M.memLp_dot_piGamma hE1 hLC hLB hP0 hR) (M.piGamma_singleton hp) M.drift
    (fun x w => (M.gammaKernel_dot hLC hLB x w).1) (fun x w => (M.gammaKernel_dot hLC hLB x w).2)
    hP0 hρ0 (M.drift_mono hLC hUB hP0 hρP)

end Model

end TwoBlockGibbs.LogConcaveGroups
