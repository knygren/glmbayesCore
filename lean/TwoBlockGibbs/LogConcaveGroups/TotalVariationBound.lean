module

public import TwoBlockGibbs.LogConcaveGroups.Stationary
public import TwoBlockGibbs.LogConcaveGroups.GeneralCoupling
public import Mathlib.Probability.Moments.Variance
public import StatFoundations.Probability.Gaussian.TVShape

/-!
# Theorem 3.1(2) and Corollary 4.1: total variation after `k` iterations

Couple the chain from `γ⁽⁰⁾` with a stationary copy `γ̃⁽⁰⁾ ~ π_γ` drawn
independently, using the block-1 coupling of part (1) at every step and common
block-2 noise (`pairKernel`). After `j` steps the pair has marginals
`L(γ⁽ʲ⁾)` and `π_γ` (`iterComp_map_fst`, `gammaKernel_invariant`) and
`E‖γ⁽ʲ⁾ - γ̃⁽ʲ⁾‖²_{P₀} ≤ ρ_hi^{2j} E‖γ⁽⁰⁾ - γ̃⁽⁰⁾‖²_{P₀}` (`lintegral_pairQ_iter`).
At the last step both laws are mixtures of `block2` over the coupled block-1
draws (`map_fst_comp_mix`), so by Lemma A.9
`TV ≤ E‖mean₂β - mean₂β̃‖_{P₀}/√(2π)`; Jensen and Minkowski finish:

`TV(L(γ⁽ᵏ⁾), π_γ) ≤ ρ_hi^k/√(2π) · (‖γ⁽⁰⁾ - c‖_{P₀} + √B)`
whenever `E_π‖γ̃ - c‖²_{P₀} ≤ B` (`theorem3_1_2_of_le`). With Definition 2.14
(`admissible`, `B = p/(1 - ρ_hi)`) this is Theorem 3.1(2); starting in the
admissible set it is Corollary 4.1(2).

`piGamma` is assumed normalizable (`0 < ∫ margDens < ∞`); round 5d proves this
under Condition R. Uses E1–E4 (through part (1)) as hypotheses.
-/

@[expose] public section

open Real Matrix MeasureTheory ProbabilityTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

section General

variable {α : Type*} [MeasurableSpace α]

/-- `k` steps of a kernel from `ν₀`. -/
noncomputable def iterComp (K : Kernel α α) (ν0 : Measure α) : ℕ → Measure α
  | 0 => ν0
  | j + 1 => K ∘ₘ iterComp K ν0 j

theorem isProbabilityMeasure_iterComp (K : Kernel α α) [IsMarkovKernel K] (ν0 : Measure α)
    [IsProbabilityMeasure ν0] : ∀ j, IsProbabilityMeasure (iterComp K ν0 j)
  | 0 => by
    show IsProbabilityMeasure ν0
    infer_instance
  | j + 1 => by
    have := isProbabilityMeasure_iterComp K ν0 j
    show IsProbabilityMeasure (K ∘ₘ iterComp K ν0 j)
    infer_instance

theorem iterComp_invariant (K : Kernel α α) {μ : Measure α} (h : K ∘ₘ μ = μ) :
    ∀ j, iterComp K μ j = μ
  | 0 => rfl
  | j + 1 => by
    show K ∘ₘ iterComp K μ j = μ
    rw [iterComp_invariant K h j, h]

/-- **Jensen for the square**: `(E X)² ≤ E X²`. -/
theorem sq_integral_le {μ : Measure α} [IsProbabilityMeasure μ] {X : α → ℝ} (hX : MemLp X 2 μ) :
    (∫ x, X x ∂μ) ^ 2 ≤ ∫ x, X x ^ 2 ∂μ := by
  have h := variance_nonneg X μ
  rw [variance_eq_sub hX] at h
  have e : μ[X ^ 2] = ∫ x, X x ^ 2 ∂μ := rfl
  linarith

theorem memLp_two_of_lintegral {μ : Measure α} {X : α → ℝ} (hXm : Measurable X)
    (h : ∫⁻ x, ENNReal.ofReal (X x ^ 2) ∂μ ≠ ⊤) : MemLp X 2 μ := by
  rw [memLp_two_iff_integrable_sq hXm.aestronglyMeasurable]
  exact ⟨(hXm.pow_const 2).aestronglyMeasurable,
    (hasFiniteIntegral_iff_ofReal (ae_of_all _ fun x => sq_nonneg _)).2 (lt_top_iff_ne_top.2 h)⟩

/-- `E√Y ≤ √(EY)` for `Y ≥ 0` with `E Y < ∞`, and `√Y` is integrable. -/
theorem integral_sqrt_le {μ : Measure α} [IsProbabilityMeasure μ] {Y : α → ℝ}
    (hYm : Measurable Y) (hY0 : ∀ x, 0 ≤ Y x) (h : ∫⁻ x, ENNReal.ofReal (Y x) ∂μ ≠ ⊤) :
    Integrable (fun x => √(Y x)) μ ∧ ∫ x, √(Y x) ∂μ ≤ √(∫ x, Y x ∂μ) := by
  have hs : ∀ x, √(Y x) ^ 2 = Y x := fun x => Real.sq_sqrt (hY0 x)
  have hm : Measurable fun x => √(Y x) := hYm.sqrt
  have hL : MemLp (fun x => √(Y x)) 2 μ := memLp_two_of_lintegral hm (by simpa only [hs] using h)
  refine ⟨hL.integrable one_le_two, ?_⟩
  have hj := sq_integral_le hL
  simp only [hs] at hj
  exact (le_abs_self _).trans (Real.abs_le_sqrt hj)

/-- **The triangle inequality for `‖·‖_P`**, `P ≻ 0`. -/
theorem sqrt_quad_sub_le {ι : Type*} [Fintype ι] [DecidableEq ι] {P : Matrix ι ι ℝ}
    (hP : P.PosDef) (u v : ι → ℝ) :
    √((u - v) ⬝ᵥ (P *ᵥ (u - v))) ≤ √(u ⬝ᵥ (P *ᵥ u)) + √(v ⬝ᵥ (P *ᵥ v)) := by
  obtain ⟨W, V, hVW, hW⟩ := exists_whitening hP.inv
  have hPdet : IsUnit P.det := (Matrix.isUnit_iff_isUnit_det _).1 hP.isUnit
  have hn : ∀ x : ι → ℝ, √(x ⬝ᵥ (P *ᵥ x))
      = ‖toEuclideanCLM (𝕜 := ℝ) W (WithLp.toLp 2 x)‖ := by
    intro x
    rw [← Real.sqrt_sq (norm_nonneg (toEuclideanCLM (𝕜 := ℝ) W (WithLp.toLp 2 x))),
      whiten_norm_sq _ hW hVW, Matrix.nonsing_inv_nonsing_inv _ hPdet]
  rw [hn, hn, hn, WithLp.toLp_sub, map_sub]
  exact norm_sub_le _ _

end General

namespace Model

variable {J p q : ℕ} (M : Model J p q)

/-- The law of `γ⁽ᵏ⁾` from a start law `μ₀`. -/
noncomputable def chainLaw (μ0 : Measure (Fin p → ℝ)) (k : ℕ) : Measure (Fin p → ℝ) :=
  iterComp M.gammaKernel μ0 k

/-- `‖x - y‖²_{P₀}` on pairs. -/
noncomputable def pairQ (z : (Fin p → ℝ) × (Fin p → ℝ)) : ℝ≥0∞ :=
  ENNReal.ofReal ((z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2)))

/-- `‖mean₂β - mean₂β̃‖²_{P₀}` on block-1 pairs. -/
noncomputable def meanQ (w : (Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ)) : ℝ :=
  (M.mean2 w.1 - M.mean2 w.2) ⬝ᵥ (M.P0 *ᵥ (M.mean2 w.1 - M.mean2 w.2))

theorem continuous_quadP0 : Continuous fun z : (Fin p → ℝ) × (Fin p → ℝ) =>
    (z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2)) :=
  (continuous_fst.sub continuous_snd).dotProduct
    (continuous_const.matrix_mulVec (continuous_fst.sub continuous_snd))

theorem measurable_pairQ : Measurable M.pairQ :=
  ENNReal.measurable_ofReal.comp M.continuous_quadP0.measurable

theorem measurable_meanQ : Measurable M.meanQ := by
  have h := M.continuous_quadP0.measurable.comp
    ((M.measurable_mean2.comp measurable_fst).prodMk (M.measurable_mean2.comp measurable_snd))
  exact h

theorem meanQ_nonneg (w : (Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ)) : 0 ≤ M.meanQ w := by
  have h := M.P0_posSemidef.dotProduct_mulVec_nonneg (M.mean2 w.1 - M.mean2 w.2)
  simp only [star_trivial] at h
  exact h

theorem isMarkovKernel_block2 : IsMarkovKernel M.block2 :=
  ⟨fun β => ⟨by
    rw [M.block2_apply, Measure.map_apply (measurable_const_add _) MeasurableSet.univ,
      preimage_univ]
    exact measure_univ⟩⟩

/-- `block2` read off the first coordinate of a block-1 pair. -/
noncomputable def block2Fst :
    Kernel ((Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ)) (Fin p → ℝ) :=
  M.block2.comap Prod.fst measurable_fst

/-- `block2` read off the second coordinate of a block-1 pair. -/
noncomputable def block2Snd :
    Kernel ((Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ)) (Fin p → ℝ) :=
  M.block2.comap Prod.snd measurable_snd

theorem isMarkovKernel_block2Fst : IsMarkovKernel M.block2Fst := by
  have := M.isMarkovKernel_block2
  unfold block2Fst
  infer_instance

theorem isMarkovKernel_block2Snd : IsMarkovKernel M.block2Snd := by
  have := M.isMarkovKernel_block2
  unfold block2Snd
  infer_instance

theorem isProbabilityMeasure_piGamma (hZ0 : M.piGammaU univ ≠ 0) (hZt : M.piGammaU univ ≠ ⊤) :
    IsProbabilityMeasure M.piGamma :=
  ⟨by rw [piGamma, smul_apply, smul_eq_mul, ENNReal.inv_mul_cancel hZ0 hZt]⟩

section Chain

variable (η : Kernel ((Fin p → ℝ) × (Fin p → ℝ)) ((Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ)))
  [IsMarkovKernel η]

/-! ### Marginals of the coupled chain -/

theorem map_fst_comp_pairKernel (hfst : ∀ x y, (η (x, y)).map Prod.fst = M.block1 x)
    (ν : Measure ((Fin p → ℝ) × (Fin p → ℝ))) :
    (M.pairKernel η ∘ₘ ν).map Prod.fst = M.gammaKernel ∘ₘ ν.map Prod.fst := by
  ext s hs
  rw [Measure.map_apply measurable_fst hs,
    Measure.bind_apply (measurable_fst hs) (Kernel.aemeasurable _),
    Measure.bind_apply hs (Kernel.aemeasurable _),
    lintegral_map (M.gammaKernel.measurable_coe hs) measurable_fst]
  refine lintegral_congr fun ω => ?_
  obtain ⟨x, y⟩ := ω
  rw [← Measure.map_apply measurable_fst hs, M.pairKernel_fst η (hfst x y)]

theorem map_snd_comp_pairKernel (hsnd : ∀ x y, (η (x, y)).map Prod.snd = M.block1 y)
    (ν : Measure ((Fin p → ℝ) × (Fin p → ℝ))) :
    (M.pairKernel η ∘ₘ ν).map Prod.snd = M.gammaKernel ∘ₘ ν.map Prod.snd := by
  ext s hs
  rw [Measure.map_apply measurable_snd hs,
    Measure.bind_apply (measurable_snd hs) (Kernel.aemeasurable _),
    Measure.bind_apply hs (Kernel.aemeasurable _),
    lintegral_map (M.gammaKernel.measurable_coe hs) measurable_snd]
  refine lintegral_congr fun ω => ?_
  obtain ⟨x, y⟩ := ω
  rw [← Measure.map_apply measurable_snd hs, M.pairKernel_snd η (hsnd x y)]

theorem iterComp_map_fst (hfst : ∀ x y, (η (x, y)).map Prod.fst = M.block1 x)
    (ν0 : Measure ((Fin p → ℝ) × (Fin p → ℝ))) :
    ∀ j, (iterComp (M.pairKernel η) ν0 j).map Prod.fst = M.chainLaw (ν0.map Prod.fst) j
  | 0 => rfl
  | j + 1 => by
    show (M.pairKernel η ∘ₘ iterComp (M.pairKernel η) ν0 j).map Prod.fst
      = M.gammaKernel ∘ₘ M.chainLaw (ν0.map Prod.fst) j
    rw [M.map_fst_comp_pairKernel η hfst, iterComp_map_fst hfst ν0 j]

theorem iterComp_map_snd (hsnd : ∀ x y, (η (x, y)).map Prod.snd = M.block1 y)
    (ν0 : Measure ((Fin p → ℝ) × (Fin p → ℝ))) :
    ∀ j, (iterComp (M.pairKernel η) ν0 j).map Prod.snd = M.chainLaw (ν0.map Prod.snd) j
  | 0 => rfl
  | j + 1 => by
    show (M.pairKernel η ∘ₘ iterComp (M.pairKernel η) ν0 j).map Prod.snd
      = M.gammaKernel ∘ₘ M.chainLaw (ν0.map Prod.snd) j
    rw [M.map_snd_comp_pairKernel η hsnd, iterComp_map_snd hsnd ν0 j]

/-! ### The last step as a mixture of `block2` -/

lemma pairKernel_preimage (ω : (Fin p → ℝ) × (Fin p → ℝ)) {s : Set (Fin p → ℝ)}
    (hs : MeasurableSet s) (f : (Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ) → Fin J → Fin q → ℝ)
    (g : (Fin p → ℝ) × (Fin p → ℝ) → Fin p → ℝ) (hg : Measurable g)
    (hgf : ∀ z, g (M.pairMap z) = M.mean2 (f z.1) + z.2) :
    M.pairKernel η ω (g ⁻¹' s) = ∫⁻ w, M.block2 (f w) s ∂η ω := by
  rw [M.pairKernel_apply η, Measure.map_apply M.measurable_pairMap (hg hs),
    Measure.prod_apply (M.measurable_pairMap (hg hs))]
  refine lintegral_congr fun w => ?_
  rw [M.block2_apply, Measure.map_apply (measurable_const_add _) hs]
  congr 1
  ext z
  simp only [mem_preimage, hgf]

theorem map_fst_comp_mix (ν : Measure ((Fin p → ℝ) × (Fin p → ℝ))) :
    (M.pairKernel η ∘ₘ ν).map Prod.fst
      = M.block2Fst ∘ₘ (η ∘ₘ ν) := by
  ext s hs
  have hb : Measurable fun w : (Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ) => M.block2 w.1 s :=
    (M.block2.measurable_coe hs).comp measurable_fst
  rw [Measure.map_apply measurable_fst hs,
    Measure.bind_apply (measurable_fst hs) (Kernel.aemeasurable _),
    Measure.bind_apply hs (Kernel.aemeasurable _)]
  simp only [block2Fst, Kernel.comap_apply]
  rw [Measure.lintegral_bind (Kernel.aemeasurable _) hb.aemeasurable]
  exact lintegral_congr fun ω =>
    M.pairKernel_preimage η ω hs Prod.fst Prod.fst measurable_fst fun _ => rfl

theorem map_snd_comp_mix (ν : Measure ((Fin p → ℝ) × (Fin p → ℝ))) :
    (M.pairKernel η ∘ₘ ν).map Prod.snd
      = M.block2Snd ∘ₘ (η ∘ₘ ν) := by
  ext s hs
  have hb : Measurable fun w : (Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ) => M.block2 w.2 s :=
    (M.block2.measurable_coe hs).comp measurable_snd
  rw [Measure.map_apply measurable_snd hs,
    Measure.bind_apply (measurable_snd hs) (Kernel.aemeasurable _),
    Measure.bind_apply hs (Kernel.aemeasurable _)]
  simp only [block2Snd, Kernel.comap_apply]
  rw [Measure.lintegral_bind (Kernel.aemeasurable _) hb.aemeasurable]
  exact lintegral_congr fun ω =>
    M.pairKernel_preimage η ω hs Prod.snd Prod.snd measurable_snd fun _ => rfl

/-! ### Iterating the contraction -/

variable {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}

omit [IsMarkovKernel η] in
theorem lintegral_meanQ_le
    (hbd : ∀ x y, ∫⁻ w, ENNReal.ofReal ((M.mean2 w.1 - M.mean2 w.2)
          ⬝ᵥ (M.P0 *ᵥ (M.mean2 w.1 - M.mean2 w.2))) ∂η (x, y)
        ≤ ENNReal.ofReal (M.rhoHi Cmin ^ 2 * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y)))))
    (ν : Measure ((Fin p → ℝ) × (Fin p → ℝ))) :
    ∫⁻ w, ENNReal.ofReal (M.meanQ w) ∂(η ∘ₘ ν)
      ≤ ENNReal.ofReal (M.rhoHi Cmin ^ 2) * ∫⁻ z, M.pairQ z ∂ν := by
  have hm : Measurable fun w => ENNReal.ofReal (M.meanQ w) :=
    ENNReal.measurable_ofReal.comp M.measurable_meanQ
  rw [Measure.lintegral_bind (Kernel.aemeasurable _) hm.aemeasurable,
    ← lintegral_const_mul _ M.measurable_pairQ]
  refine lintegral_mono fun ω => ?_
  obtain ⟨x, y⟩ := ω
  rw [pairQ, ← ENNReal.ofReal_mul (sq_nonneg _)]
  exact hbd x y

theorem lintegral_pairQ_comp
    (hbd : ∀ x y, ∫⁻ w, ENNReal.ofReal ((M.mean2 w.1 - M.mean2 w.2)
          ⬝ᵥ (M.P0 *ᵥ (M.mean2 w.1 - M.mean2 w.2))) ∂η (x, y)
        ≤ ENNReal.ofReal (M.rhoHi Cmin ^ 2 * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y)))))
    (ν : Measure ((Fin p → ℝ) × (Fin p → ℝ))) :
    ∫⁻ z, M.pairQ z ∂(M.pairKernel η ∘ₘ ν)
      ≤ ENNReal.ofReal (M.rhoHi Cmin ^ 2) * ∫⁻ z, M.pairQ z ∂ν := by
  rw [Measure.lintegral_bind (Kernel.aemeasurable _) M.measurable_pairQ.aemeasurable,
    ← lintegral_const_mul _ M.measurable_pairQ]
  refine lintegral_mono fun ω => ?_
  obtain ⟨x, y⟩ := ω
  have h := (M.lintegral_pairKernel η (x, y)).trans_le (hbd x y)
  rw [pairQ, ← ENNReal.ofReal_mul (sq_nonneg _)]
  exact h

theorem lintegral_pairQ_iter
    (hbd : ∀ x y, ∫⁻ w, ENNReal.ofReal ((M.mean2 w.1 - M.mean2 w.2)
          ⬝ᵥ (M.P0 *ᵥ (M.mean2 w.1 - M.mean2 w.2))) ∂η (x, y)
        ≤ ENNReal.ofReal (M.rhoHi Cmin ^ 2 * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y)))))
    (ν0 : Measure ((Fin p → ℝ) × (Fin p → ℝ))) :
    ∀ j, ∫⁻ z, M.pairQ z ∂iterComp (M.pairKernel η) ν0 j
      ≤ ENNReal.ofReal (M.rhoHi Cmin ^ 2) ^ j * ∫⁻ z, M.pairQ z ∂ν0
  | 0 => by simp [iterComp]
  | j + 1 => by
    show ∫⁻ z, M.pairQ z ∂(M.pairKernel η ∘ₘ iterComp (M.pairKernel η) ν0 j) ≤ _
    refine (M.lintegral_pairQ_comp η hbd _).trans ?_
    rw [pow_succ (ENNReal.ofReal (M.rhoHi Cmin ^ 2)) j,
      mul_comm (ENNReal.ofReal (M.rhoHi Cmin ^ 2) ^ j), mul_assoc]
    gcongr
    exact lintegral_pairQ_iter hbd ν0 j


end Chain

variable {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}

/-! ### Theorem 3.1(2) -/

/-- **Definition 2.14 (the admissible reference set).** `c` is admissible if
`E_{π_γ}‖γ̃ - c‖²_{P₀} ≤ p/(1 - ρ_hi)`. -/
def admissible (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) (c : Fin p → ℝ) : Prop :=
  ∫⁻ y, ENNReal.ofReal ((y - c) ⬝ᵥ (M.P0 *ᵥ (y - c))) ∂M.piGamma
    ≤ ENNReal.ofReal (p / (1 - M.rhoHi Cmin))

/-- **The initial distance** (Minkowski): if `E_π‖γ̃ - c‖²_{P₀} ≤ B` then
`E‖γ⁽⁰⁾ - γ̃⁽⁰⁾‖²_{P₀} ≤ (‖γ⁽⁰⁾ - c‖_{P₀} + √B)²` for `γ̃⁽⁰⁾ ~ π_γ`. -/
theorem lintegral_start_le (hP0 : M.P0.PosDef) [IsProbabilityMeasure M.piGamma]
    (γ0 c : Fin p → ℝ) {B : ℝ} (hB : 0 ≤ B)
    (hc : ∫⁻ y, ENNReal.ofReal ((y - c) ⬝ᵥ (M.P0 *ᵥ (y - c))) ∂M.piGamma ≤ ENNReal.ofReal B) :
    ∫⁻ z, M.pairQ z ∂(Measure.dirac γ0).prod M.piGamma
      ≤ ENNReal.ofReal ((√((γ0 - c) ⬝ᵥ (M.P0 *ᵥ (γ0 - c))) + √B) ^ 2) := by
  set a := √((γ0 - c) ⬝ᵥ (M.P0 *ᵥ (γ0 - c))) with ha
  have hqc : Continuous fun y : Fin p → ℝ => (y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)) :=
    (continuous_id.sub continuous_const).dotProduct
      (continuous_const.matrix_mulVec (continuous_id.sub continuous_const))
  have hq0 : ∀ y : Fin p → ℝ, 0 ≤ (y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)) := fun y => by
    have h := M.P0_posSemidef.dotProduct_mulVec_nonneg (y - c)
    simp only [star_trivial] at h
    exact h
  have hfin := ne_top_of_le_ne_top ENNReal.ofReal_ne_top hc
  obtain ⟨hint, hjen⟩ := integral_sqrt_le hqc.measurable hq0 hfin
  have hqint : Integrable (fun y => (y - c) ⬝ᵥ (M.P0 *ᵥ (y - c))) M.piGamma :=
    ⟨hqc.measurable.aestronglyMeasurable,
      (hasFiniteIntegral_iff_ofReal (ae_of_all _ hq0)).2 (lt_top_iff_ne_top.2 hfin)⟩
  have hsq : ∫ y, (y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)) ∂M.piGamma ≤ B := by
    rw [integral_eq_lintegral_of_nonneg_ae (ae_of_all _ hq0) hqc.measurable.aestronglyMeasurable]
    exact ENNReal.toReal_le_of_le_ofReal hB hc
  have hr : ∫ y, √((y - c) ⬝ᵥ (M.P0 *ᵥ (y - c))) ∂M.piGamma ≤ √B :=
    hjen.trans (Real.sqrt_le_sqrt hsq)
  rw [Measure.dirac_prod, lintegral_map M.measurable_pairQ measurable_prodMk_left]
  have hpt : ∀ y : Fin p → ℝ, M.pairQ (γ0, y)
      ≤ ENNReal.ofReal ((a + √((y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)))) ^ 2) := by
    intro y
    show ENNReal.ofReal ((γ0 - y) ⬝ᵥ (M.P0 *ᵥ (γ0 - y))) ≤ _
    refine ENNReal.ofReal_le_ofReal ?_
    have h := sqrt_quad_sub_le hP0 (γ0 - c) (y - c)
    rw [sub_sub_sub_cancel_right] at h
    have hx0 : 0 ≤ (γ0 - y) ⬝ᵥ (M.P0 *ᵥ (γ0 - y)) := by
      have h' := M.P0_posSemidef.dotProduct_mulVec_nonneg (γ0 - y)
      simp only [star_trivial] at h'
      exact h'
    calc (γ0 - y) ⬝ᵥ (M.P0 *ᵥ (γ0 - y)) = √((γ0 - y) ⬝ᵥ (M.P0 *ᵥ (γ0 - y))) ^ 2 :=
          (Real.sq_sqrt hx0).symm
      _ ≤ _ := pow_le_pow_left₀ (Real.sqrt_nonneg _) h 2
  refine (lintegral_mono hpt).trans ?_
  have hexp : ∀ y : Fin p → ℝ, (a + √((y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)))) ^ 2
      = a ^ 2 + 2 * a * √((y - c) ⬝ᵥ (M.P0 *ᵥ (y - c))) + (y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)) :=
    fun y => by rw [add_sq, Real.sq_sqrt (hq0 y)]
  have hint1 : Integrable (fun y : Fin p → ℝ =>
      a ^ 2 + 2 * a * √((y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)))) M.piGamma :=
    (integrable_const _).add (hint.const_mul _)
  have hint2 : Integrable (fun y : Fin p → ℝ => (a + √((y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)))) ^ 2)
      M.piGamma := by
    simp_rw [hexp]
    exact hint1.add hqint
  rw [← ofReal_integral_eq_lintegral_ofReal hint2 (ae_of_all _ fun y => sq_nonneg _)]
  refine ENNReal.ofReal_le_ofReal ?_
  rw [integral_congr_ae (ae_of_all _ hexp), integral_add hint1 hqint,
    integral_add (integrable_const _) (hint.const_mul _), integral_const_mul]
  have h1 : ∫ _y, a ^ 2 ∂M.piGamma = a ^ 2 := by simp
  rw [h1]
  have ha0 : 0 ≤ a := Real.sqrt_nonneg _
  have hsB := Real.sq_sqrt hB
  have h2 := mul_le_mul_of_nonneg_left hr (by positivity : (0 : ℝ) ≤ 2 * a)
  nlinarith

/-- **The last step of the coupled chain.** There is a probability `λ` on block-1
pairs with `L(γ⁽ᵏ⁾) = ∫ block2(β) λ(dβ, dβ̃)`, `π_γ = ∫ block2(β̃) λ(dβ, dβ̃)`, and
`E_λ‖mean₂β - mean₂β̃‖_{P₀} ≤ ρ_hi^k (‖γ⁽⁰⁾ - c‖_{P₀} + √B)` whenever
`E_π‖γ̃ - c‖²_{P₀} ≤ B`. -/
theorem exists_final_coupling (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hZ0 : M.piGammaU univ ≠ 0) (hZt : M.piGammaU univ ≠ ⊤)
    (γ0 c : Fin p → ℝ) {B : ℝ} (hB : 0 ≤ B)
    (hc : ∫⁻ y, ENNReal.ofReal ((y - c) ⬝ᵥ (M.P0 *ᵥ (y - c))) ∂M.piGamma ≤ ENNReal.ofReal B)
    {k : ℕ} (hk : 1 ≤ k) :
    ∃ lam : Measure ((Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ)), IsProbabilityMeasure lam ∧
      M.chainLaw (Measure.dirac γ0) k = M.block2Fst ∘ₘ lam ∧
      M.piGamma = M.block2Snd ∘ₘ lam ∧ Integrable (fun w => √(M.meanQ w)) lam ∧
      ∫ w, √(M.meanQ w) ∂lam
        ≤ M.rhoHi Cmin ^ k * (√((γ0 - c) ⬝ᵥ (M.P0 *ᵥ (γ0 - c))) + √B) := by
  obtain ⟨η, hη1, hfst, hsnd, hbd⟩ := M.exists_block1_coupling hE1 hE2 hE3 hE4 hLC hLB hP0
  have hπ := M.isProbabilityMeasure_piGamma hZ0 hZt
  have hK2 := M.isMarkovKernel_pairKernel η
  have hB1 := M.isMarkovKernel_block2Fst
  have hB2 := M.isMarkovKernel_block2Snd
  have hρ0 : 0 ≤ M.rhoHi Cmin := M.rhoG_nonneg Cmin
  obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
  set ν0 := (Measure.dirac γ0).prod M.piGamma with hν0def
  have hν := isProbabilityMeasure_iterComp (M.pairKernel η) ν0 j
  have hfst0 : ν0.map Prod.fst = Measure.dirac γ0 := by
    rw [hν0def, Measure.map_fst_prod, measure_univ, one_smul]
  have hsnd0 : ν0.map Prod.snd = M.piGamma := by
    rw [hν0def, Measure.map_snd_prod, measure_univ, one_smul]
  have hL : M.chainLaw (Measure.dirac γ0) (j + 1)
      = (M.pairKernel η ∘ₘ iterComp (M.pairKernel η) ν0 j).map Prod.fst := by
    show M.gammaKernel ∘ₘ M.chainLaw (Measure.dirac γ0) j = _
    rw [M.map_fst_comp_pairKernel η hfst, M.iterComp_map_fst η hfst ν0 j, hfst0]
  have hPi : M.piGamma = (M.pairKernel η ∘ₘ iterComp (M.pairKernel η) ν0 j).map Prod.snd := by
    rw [M.map_snd_comp_pairKernel η hsnd, M.iterComp_map_snd η hsnd ν0 j, hsnd0, chainLaw,
      iterComp_invariant _ (M.gammaKernel_invariant hLC hLB hP0),
      M.gammaKernel_invariant hLC hLB hP0]
  rw [M.map_fst_comp_mix η] at hL
  rw [M.map_snd_comp_mix η] at hPi
  set lam := η ∘ₘ iterComp (M.pairKernel η) ν0 j with hlam
  set a := √((γ0 - c) ⬝ᵥ (M.P0 *ᵥ (γ0 - c))) with ha
  have hE0 := M.lintegral_start_le hP0 γ0 c hB hc
  have hE : ∫⁻ w, ENNReal.ofReal (M.meanQ w) ∂lam
      ≤ ENNReal.ofReal (M.rhoHi Cmin ^ (2 * (j + 1)) * (a + √B) ^ 2) :=
    calc ∫⁻ w, ENNReal.ofReal (M.meanQ w) ∂lam
        ≤ ENNReal.ofReal (M.rhoHi Cmin ^ 2)
            * ∫⁻ z, M.pairQ z ∂iterComp (M.pairKernel η) ν0 j := M.lintegral_meanQ_le η hbd _
      _ ≤ ENNReal.ofReal (M.rhoHi Cmin ^ 2)
            * (ENNReal.ofReal (M.rhoHi Cmin ^ 2) ^ j * ∫⁻ z, M.pairQ z ∂ν0) := by
          gcongr
          exact M.lintegral_pairQ_iter η hbd ν0 j
      _ ≤ ENNReal.ofReal (M.rhoHi Cmin ^ 2)
            * (ENNReal.ofReal (M.rhoHi Cmin ^ 2) ^ j * ENNReal.ofReal ((a + √B) ^ 2)) := by
          gcongr
      _ = ENNReal.ofReal (M.rhoHi Cmin ^ (2 * (j + 1)) * (a + √B) ^ 2) := by
          rw [← mul_assoc, ← pow_succ', ← ENNReal.ofReal_pow (sq_nonneg _),
            ← ENNReal.ofReal_mul (pow_nonneg (sq_nonneg _) _), ← pow_mul]
  have hfin : ∫⁻ w, ENNReal.ofReal (M.meanQ w) ∂lam ≠ ⊤ :=
    ne_top_of_le_ne_top ENNReal.ofReal_ne_top hE
  obtain ⟨hint, hjen⟩ := integral_sqrt_le M.measurable_meanQ M.meanQ_nonneg hfin
  have hreal : ∫ w, M.meanQ w ∂lam ≤ M.rhoHi Cmin ^ (2 * (j + 1)) * (a + √B) ^ 2 := by
    rw [integral_eq_lintegral_of_nonneg_ae (ae_of_all _ M.meanQ_nonneg)
      M.measurable_meanQ.aestronglyMeasurable]
    exact ENNReal.toReal_le_of_le_ofReal (mul_nonneg (pow_nonneg hρ0 _) (sq_nonneg _)) hE
  have hsq : √(M.rhoHi Cmin ^ (2 * (j + 1)) * (a + √B) ^ 2)
      = M.rhoHi Cmin ^ (j + 1) * (a + √B) := by
    rw [show M.rhoHi Cmin ^ (2 * (j + 1)) * (a + √B) ^ 2
        = (M.rhoHi Cmin ^ (j + 1) * (a + √B)) ^ 2 by ring,
      Real.sqrt_sq (mul_nonneg (pow_nonneg hρ0 _)
        (add_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)))]
  refine ⟨lam, by rw [hlam]; infer_instance, hL, hPi, hint, ?_⟩
  calc ∫ w, √(M.meanQ w) ∂lam ≤ √(∫ w, M.meanQ w ∂lam) := hjen
    _ ≤ √(M.rhoHi Cmin ^ (2 * (j + 1)) * (a + √B) ^ 2) := Real.sqrt_le_sqrt hreal
    _ = _ := hsq

/-- **Core 29, Theorem 3.1(2)**, with the reference point's spread as a
parameter: if `E_{π_γ}‖γ̃ - c‖²_{P₀} ≤ B`, then for every `k ≥ 1`
`TV(L(γ⁽ᵏ⁾), π_γ) ≤ ρ_hi^k/√(2π) · (‖γ⁽⁰⁾ - c‖_{P₀} + √B)`. -/
theorem theorem3_1_2_of_le (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hZ0 : M.piGammaU univ ≠ 0) (hZt : M.piGammaU univ ≠ ⊤)
    (γ0 c : Fin p → ℝ) {B : ℝ} (hB : 0 ≤ B)
    (hc : ∫⁻ y, ENNReal.ofReal ((y - c) ⬝ᵥ (M.P0 *ᵥ (y - c))) ∂M.piGamma ≤ ENNReal.ofReal B)
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma
      ≤ M.rhoHi Cmin ^ k / √(2 * π) * (√((γ0 - c) ⬝ᵥ (M.P0 *ᵥ (γ0 - c))) + √B) := by
  obtain ⟨lam, hlam, hL, hPi, hint, hE⟩ :=
    M.exists_final_coupling hE1 hE2 hE3 hE4 hLC hLB hP0 hZ0 hZt γ0 c hB hc hk
  have hB1 := M.isMarkovKernel_block2Fst
  have hB2 := M.isMarkovKernel_block2Snd
  rw [hL, hPi]
  calc tv (M.block2Fst ∘ₘ lam) (M.block2Snd ∘ₘ lam)
      ≤ ∫ w, √(M.meanQ w) / √(2 * π) ∂lam :=
        tv_bind_le lam _ _ (hint.div_const _) fun w => by
          simp only [block2Fst, block2Snd, Kernel.comap_apply]
          exact M.lemma_A9 hP0 w.1 w.2
    _ = (∫ w, √(M.meanQ w) ∂lam) / √(2 * π) := integral_div _ _
    _ ≤ M.rhoHi Cmin ^ k * (√((γ0 - c) ⬝ᵥ (M.P0 *ᵥ (γ0 - c))) + √B) / √(2 * π) := by gcongr
    _ = _ := by ring

/-- **Theorem 3.1(2), bounded form**: under the hypotheses of
`theorem3_1_2_of_le`, `TV(L(γ⁽ᵏ⁾), π_γ) ≤ 2Φ(½ρ_hi^k (‖γ⁽⁰⁾ - c‖_{P₀} + √B)) - 1`.
By Lemma A.9 in exact form, Jensen for the concave `2Φ(x/2) - 1`, and its
monotonicity. -/
theorem theorem3_1_2_bounded_of_le (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hZ0 : M.piGammaU univ ≠ 0) (hZt : M.piGammaU univ ≠ ⊤)
    (γ0 c : Fin p → ℝ) {B : ℝ} (hB : 0 ≤ B)
    (hc : ∫⁻ y, ENNReal.ofReal ((y - c) ⬝ᵥ (M.P0 *ᵥ (y - c))) ∂M.piGamma ≤ ENNReal.ofReal B)
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma
      ≤ tvShape (M.rhoHi Cmin ^ k * (√((γ0 - c) ⬝ᵥ (M.P0 *ᵥ (γ0 - c))) + √B)) := by
  obtain ⟨lam, hlam, hL, hPi, hint, hE⟩ :=
    M.exists_final_coupling hE1 hE2 hE3 hE4 hLC hLB hP0 hZ0 hZt γ0 c hB hc hk
  have hB1 := M.isMarkovKernel_block2Fst
  have hB2 := M.isMarkovKernel_block2Snd
  have hint' : Integrable (fun w => tvShape √(M.meanQ w)) lam := by
    refine (hint.div_const √(2 * π)).mono'
      (measurable_tvShape.comp M.measurable_meanQ.sqrt).aestronglyMeasurable
      (ae_of_all _ fun w => ?_)
    rw [Real.norm_eq_abs, abs_of_nonneg (tvShape_nonneg (Real.sqrt_nonneg _))]
    exact two_Phi_half_sub_one_le (Real.sqrt_nonneg _)
  rw [hL, hPi]
  calc tv (M.block2Fst ∘ₘ lam) (M.block2Snd ∘ₘ lam)
      ≤ ∫ w, tvShape √(M.meanQ w) ∂lam :=
        tv_bind_le lam _ _ hint' fun w => by
          simp only [block2Fst, block2Snd, Kernel.comap_apply]
          exact M.lemma_A9_shape hP0 w.1 w.2
    _ ≤ tvShape (∫ w, √(M.meanQ w) ∂lam) :=
        concaveOn_tvShape.le_map_integral continuousOn_tvShape isClosed_Ici
          (ae_of_all _ fun w => Real.sqrt_nonneg _) hint hint'
    _ ≤ _ := tvShape_mono hE

/-- **Core 29, Theorem 3.1(2).** Under LC, LB, `P₀ ≻ 0` and Condition R, with
E1–E4 and `π_γ` normalizable: for every start `γ⁽⁰⁾`, every `k ≥ 1` and every
admissible `c` (Definition 2.14),
`TV(L(γ⁽ᵏ⁾), π_γ) ≤ ρ_hi^k/√(2π) · (‖γ⁽⁰⁾ - c‖_{P₀} + √(p/(1 - ρ_hi)))`. -/
theorem theorem3_1_2_of_normalizable (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (hZ0 : M.piGammaU univ ≠ 0)
    (hZt : M.piGammaU univ ≠ ⊤) (γ0 c : Fin p → ℝ) (hc : M.admissible Cmin c)
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma
      ≤ M.rhoHi Cmin ^ k / √(2 * π)
        * (√((γ0 - c) ⬝ᵥ (M.P0 *ᵥ (γ0 - c))) + √(p / (1 - M.rhoHi Cmin))) :=
  M.theorem3_1_2_of_le hE1 hE2 hE3 hE4 hLC hLB hP0 hZ0 hZt γ0 c
    (div_nonneg (Nat.cast_nonneg p) (sub_nonneg.2 (le_of_lt hR))) hc hk

/-- **Core 29, Corollary 4.1(2).** From an admissible start,
`TV(L(γ⁽ᵏ⁾), π_γ) ≤ ρ_hi^k √(p/(2π(1 - ρ_hi)))` for `k ≥ 1`. -/
theorem corollary4_1_2_of_normalizable (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (hZ0 : M.piGammaU univ ≠ 0)
    (hZt : M.piGammaU univ ≠ ⊤) (γ0 : Fin p → ℝ) (hγ0 : M.admissible Cmin γ0)
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma
      ≤ M.rhoHi Cmin ^ k * √(p / (2 * π * (1 - M.rhoHi Cmin))) := by
  have h := M.theorem3_1_2_of_normalizable hE1 hE2 hE3 hE4 hLC hLB hP0 hR hZ0 hZt γ0 γ0 hγ0 hk
  rw [sub_self, zero_dotProduct, Real.sqrt_zero, zero_add] at h
  have hd : p / (2 * π * (1 - M.rhoHi Cmin)) = p / (1 - M.rhoHi Cmin) / (2 * π) := by
    rw [div_div, mul_comm]
  rw [hd, Real.sqrt_div (div_nonneg (Nat.cast_nonneg p) (sub_nonneg.2 (le_of_lt hR)))]
  exact h.trans (le_of_eq (by ring))

end Model

end TwoBlockGibbs.LogConcaveGroups
