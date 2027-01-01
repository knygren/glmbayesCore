module

public import TwoBlockGibbs.LogConcaveGroups.Smoothing
public import TwoBlockGibbs.LogConcaveGroups.Moments
public import StatFoundations.Probability.Gaussian.Density

/-!
# The posterior of `γ` and invariance of the γ-chain

The joint posterior density of `(γ, β)`, up to a constant, is
`f(γ, β) = e^{-½(γ-μ_γ)ᵀΛ(γ-μ_γ)} Πᵢ e^{ℓᵢ(βᵢ)} φ(βᵢ; Hᵢγ, Ψᵢ)` (`jointDens`).
Its `γ`-marginal is `e^{-½(γ-μ_γ)ᵀΛ(γ-μ_γ)} Πᵢ Zᵢ(γ)` (`margDens`), and
`piGammaU = margDens · dγ` is the marginal posterior `π_γ` up to a constant.

* `block1_comp`: `block1 ∘ π_γ = π_β`, since `f = margDens · block1Dens`.
* `block2_comp`: `block2 ∘ π_β = π_γ`, since for fixed `β`,
  `f(·, β) ∝ e^{-½(γ - mean₂β)ᵀP₀(γ - mean₂β)}` (`jointExp_eq`, completing the
  square) and that is the density of `N(mean₂β, P₀⁻¹)` (`withDensity_gaussQuad`).
* `gammaKernel_invariant`: `K ∘ π_γ = π_γ`, and so for the normalized `piGamma`.

No normalizability is needed for invariance; `piGamma` is a probability
measure when `0 < ∫ margDens < ∞`.

Nothing is assumed.
-/

@[expose] public section

open Real Matrix MeasureTheory ProbabilityTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

namespace Model

variable {J p q : ℕ} (M : Model J p q)

/-- The prior kernel `e^{-½(γ-μ_γ)ᵀΛ(γ-μ_γ)}`. -/
noncomputable def priorDens (γ : Fin p → ℝ) : ℝ≥0∞ :=
  ENNReal.ofReal (Real.exp (-(1 / 2) * ((γ - M.muGamma) ⬝ᵥ (M.Lam *ᵥ (γ - M.muGamma)))))

/-- The joint posterior density of `(γ, β)`, up to a constant. -/
noncomputable def jointDens (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) : ℝ≥0∞ :=
  M.priorDens γ * ∏ i, M.condDensU i γ (β i)

/-- The marginal posterior density of `γ`, up to a constant. -/
noncomputable def margDens (γ : Fin p → ℝ) : ℝ≥0∞ := M.priorDens γ * ∏ i, M.condNorm i γ

/-- The marginal posterior density of `β`, up to a constant. -/
noncomputable def betaDens (β : Fin J → Fin q → ℝ) : ℝ≥0∞ := ∫⁻ γ, M.jointDens γ β

/-- `π_γ` up to a constant. -/
noncomputable def piGammaU : Measure (Fin p → ℝ) := volume.withDensity M.margDens

/-- `π_β` up to a constant. -/
noncomputable def piBetaU : Measure (Fin J → Fin q → ℝ) := volume.withDensity M.betaDens

/-- **The marginal posterior `π_γ`.** -/
noncomputable def piGamma : Measure (Fin p → ℝ) := (M.piGammaU univ)⁻¹ • M.piGammaU

/-! ### Measurability -/

theorem priorDens_ne_top (γ : Fin p → ℝ) : M.priorDens γ ≠ ⊤ := ENNReal.ofReal_ne_top

theorem measurable_priorDens : Measurable M.priorDens := by
  unfold priorDens
  fun_prop

theorem measurable_jointDens (hLC : M.LC) :
    Measurable fun z : (Fin p → ℝ) × (Fin J → Fin q → ℝ) => M.jointDens z.1 z.2 := by
  unfold jointDens
  refine (M.measurable_priorDens.comp measurable_fst).mul
    (Finset.measurable_prod _ fun i _ => ?_)
  have hi : Measurable fun z : (Fin p → ℝ) × (Fin J → Fin q → ℝ) => z.2 i :=
    (measurable_pi_apply i).comp measurable_snd
  exact (M.measurable_condDensU hLC i).comp (measurable_fst.prodMk hi)

theorem measurable_jointDens_swap (hLC : M.LC) :
    Measurable fun z : (Fin J → Fin q → ℝ) × (Fin p → ℝ) => M.jointDens z.2 z.1 := by
  unfold jointDens
  refine (M.measurable_priorDens.comp measurable_snd).mul
    (Finset.measurable_prod _ fun i _ => ?_)
  have hi : Measurable fun z : (Fin J → Fin q → ℝ) × (Fin p → ℝ) => z.1 i :=
    (measurable_pi_apply i).comp measurable_fst
  exact (M.measurable_condDensU hLC i).comp (measurable_snd.prodMk hi)

theorem measurable_margDens (hLC : M.LC) : Measurable M.margDens :=
  M.measurable_priorDens.mul (Finset.measurable_prod _ fun i _ => M.measurable_condNorm hLC i)

theorem measurable_betaDens (hLC : M.LC) : Measurable M.betaDens :=
  (M.measurable_jointDens hLC).lintegral_prod_left'

/-! ### The two factorizations -/

/-- `f(γ, β) = margDens(γ) · block1Dens(γ, β)`. -/
theorem jointDens_eq_block1 (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) :
    M.jointDens γ β = M.margDens γ * M.block1Dens γ β := by
  rw [jointDens, margDens, block1Dens, mul_assoc, ← Finset.prod_mul_distrib]
  congr 1
  refine Finset.prod_congr rfl fun i _ => ?_
  rw [ENNReal.mul_div_cancel (M.condNorm_ne_zero hLC i γ) (M.condNorm_ne_top hLC hLB i γ)]

/-- `∫ f(γ, β) dβ = margDens(γ)`. -/
theorem lintegral_jointDens_beta (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) (γ : Fin p → ℝ) : ∫⁻ β, M.jointDens γ β = M.margDens γ := by
  unfold jointDens margDens
  rw [lintegral_const_mul' _ _ (M.priorDens_ne_top γ)]
  congr 1
  exact lintegral_pi_prod (μ := fun _ : Fin J => (volume : Measure (Fin q → ℝ)))
    (f := fun i b => M.condDensU i γ b)
    (fun i => (M.measurable_condDensU hLC i).comp (measurable_const.prodMk measurable_id))
    (fun _ _ => ENNReal.ofReal_ne_top) (fun i => M.condNorm_ne_top hLC hLB i γ)

/-- The exponent of `f`. -/
noncomputable def jointExp (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) : ℝ :=
  -(1 / 2) * ((γ - M.muGamma) ⬝ᵥ (M.Lam *ᵥ (γ - M.muGamma)))
    + ∑ i, (-(1 / 2) * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))
      + ((M.A i *ᵥ γ) ⬝ᵥ β i - M.Vpot i (β i)))

theorem jointDens_eq_exp (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) :
    M.jointDens γ β = ENNReal.ofReal (Real.exp (M.jointExp γ β)) := by
  have hc : ∀ i, M.condDensU i γ (β i) = ENNReal.ofReal (Real.exp
      (-(1 / 2) * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))
        + ((M.A i *ᵥ γ) ⬝ᵥ β i - M.Vpot i (β i)))) := fun i => by
    unfold condDensU
    rw [M.condDensU_exponent]
  rw [jointDens, priorDens, Finset.prod_congr rfl fun i _ => hc i,
    ← ENNReal.ofReal_prod_of_nonneg fun i _ => (Real.exp_pos _).le, ← Real.exp_sum,
    ← ENNReal.ofReal_mul (Real.exp_pos _).le, ← Real.exp_add]
  rfl

lemma dot_A (i : Fin J) (γ : Fin p → ℝ) (b : Fin q → ℝ) :
    (M.A i *ᵥ γ) ⬝ᵥ b = γ ⬝ᵥ ((M.A i)ᵀ *ᵥ b) := by
  rw [dotProduct_comm, dotProduct_mulVec, ← mulVec_transpose, dotProduct_comm]

/-- The exponent as a quadratic in `γ`: `-½γᵀP₀γ + γᵀb(β) + k(β)`. -/
theorem jointExp_quad (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) :
    M.jointExp γ β = -(1 / 2) * (γ ⬝ᵥ (M.P0 *ᵥ γ))
      + γ ⬝ᵥ (M.Lam *ᵥ M.muGamma + ∑ i, (M.A i)ᵀ *ᵥ β i)
      + (-(1 / 2) * (M.muGamma ⬝ᵥ (M.Lam *ᵥ M.muGamma)) - ∑ i, M.Vpot i (β i)) := by
  have hΛ : M.Lamᵀ = M.Lam := by
    simpa [conjTranspose_eq_transpose_of_trivial] using M.Lam_posSemidef.isHermitian.eq
  have hsym : M.muGamma ⬝ᵥ (M.Lam *ᵥ γ) = γ ⬝ᵥ (M.Lam *ᵥ M.muGamma) := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hΛ, dotProduct_comm]
  have hq : ∀ i, (M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ))
      = γ ⬝ᵥ (((M.H i)ᵀ * (M.Psi i)⁻¹ * M.H i) *ᵥ γ) := fun i => StatFoundations.quad_rect _ _ _
  have hP : γ ⬝ᵥ (M.P0 *ᵥ γ)
      = γ ⬝ᵥ (M.Lam *ᵥ γ) + ∑ i, γ ⬝ᵥ (((M.H i)ᵀ * (M.Psi i)⁻¹ * M.H i) *ᵥ γ) := by
    rw [P0, add_mulVec, dotProduct_add, sum_mulVec, dotProduct_sum]
  rw [jointExp, hP, dotProduct_add, dotProduct_sum]
  simp only [hq, M.dot_A, mulVec_sub, dotProduct_sub, sub_dotProduct, hsym, Finset.sum_add_distrib,
    Finset.sum_sub_distrib, Finset.mul_sum, mul_add]
  ring

/-- **Completing the square**: `f(γ, β) = f(mean₂β, β) e^{-½‖γ - mean₂β‖²_{P₀}}`. -/
theorem jointExp_eq (hP0 : M.P0.PosDef) (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) :
    M.jointExp γ β = M.jointExp (M.mean2 β) β
      - 1 / 2 * ((γ - M.mean2 β) ⬝ᵥ (M.P0 *ᵥ (γ - M.mean2 β))) := by
  have hdet : IsUnit M.P0.det := (Matrix.isUnit_iff_isUnit_det _).1 hP0.isUnit
  have hsym : M.P0ᵀ = M.P0 := by
    simpa [conjTranspose_eq_transpose_of_trivial] using M.P0_posSemidef.isHermitian.eq
  set b := M.Lam *ᵥ M.muGamma + ∑ i, (M.A i)ᵀ *ᵥ β i with hb
  have hm : M.P0 *ᵥ M.mean2 β = b := by
    rw [mean2, mulVec_mulVec, mul_nonsing_inv _ hdet, one_mulVec]
  have hs : M.mean2 β ⬝ᵥ (M.P0 *ᵥ γ) = γ ⬝ᵥ (M.P0 *ᵥ M.mean2 β) := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hsym, dotProduct_comm]
  rw [M.jointExp_quad γ, M.jointExp_quad (M.mean2 β), ← hb]
  simp only [mulVec_sub, dotProduct_sub, sub_dotProduct, hs, hm]
  ring

/-- For fixed `β`, `f(·, β) dγ` is a multiple of `block2 β`. -/
theorem withDensity_jointDens (hP0 : M.P0.PosDef) :
    ∃ c : ℝ≥0∞, c ≠ ⊤ ∧ ∀ β : Fin J → Fin q → ℝ,
      volume.withDensity (fun γ => M.jointDens γ β) = (M.jointDens (M.mean2 β) β * c) • M.block2 β := by
  obtain ⟨c, -, hct, h⟩ := withDensity_gaussQuad hP0
  refine ⟨c, hct, fun β => ?_⟩
  have e : (fun γ => M.jointDens γ β) = fun γ => M.jointDens (M.mean2 β) β *
      ENNReal.ofReal (Real.exp (-(1 / 2) * ((γ - M.mean2 β) ⬝ᵥ (M.P0 *ᵥ (γ - M.mean2 β))))) := by
    funext γ
    rw [M.jointDens_eq_exp, M.jointDens_eq_exp, ← ENNReal.ofReal_mul (Real.exp_pos _).le,
      ← Real.exp_add, M.jointExp_eq hP0 γ β]
    congr 2
    ring
  have hm : Measurable fun γ : Fin p → ℝ =>
      ENNReal.ofReal (Real.exp (-(1 / 2) * ((γ - M.mean2 β) ⬝ᵥ (M.P0 *ᵥ (γ - M.mean2 β))))) := by
    fun_prop
  have h3 : volume.withDensity (fun γ => M.jointDens (M.mean2 β) β *
      ENNReal.ofReal (Real.exp (-(1 / 2) * ((γ - M.mean2 β) ⬝ᵥ (M.P0 *ᵥ (γ - M.mean2 β))))))
      = M.jointDens (M.mean2 β) β • volume.withDensity (fun γ : Fin p → ℝ =>
        ENNReal.ofReal (Real.exp (-(1 / 2) * ((γ - M.mean2 β) ⬝ᵥ (M.P0 *ᵥ (γ - M.mean2 β)))))) :=
    withDensity_smul _ hm
  rw [e, h3, h (M.mean2 β), smul_smul, M.block2_apply, noise2]

/-! ### Invariance -/

theorem block1_comp (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin) :
    M.block1 ∘ₘ M.piGammaU = M.piBetaU := by
  have hJ := M.measurable_jointDens hLC
  ext s hs
  rw [Measure.bind_apply hs M.block1.measurable.aemeasurable, piGammaU,
    lintegral_withDensity_eq_lintegral_mul _ (M.measurable_margDens hLC)
      (M.block1.measurable_coe hs), piBetaU, withDensity_apply _ hs]
  have e : ∀ γ, (M.margDens * fun γ => M.block1 γ s) γ = ∫⁻ β in s, M.jointDens γ β := by
    intro γ
    have hb : Measurable fun b => M.block1Dens γ b :=
      (M.measurable_block1Dens hLC).comp (measurable_const.prodMk measurable_id)
    rw [Pi.mul_apply, block1, Kernel.withDensity_apply' _ (M.measurable_block1Dens hLC) _ s,
      Kernel.const_apply, ← lintegral_const_mul _ hb]
    exact lintegral_congr fun β => (M.jointDens_eq_block1 hLC hLB γ β).symm
  rw [lintegral_congr e, lintegral_lintegral_swap (f := fun γ β => M.jointDens γ β) hJ.aemeasurable]
  rfl

theorem block2_comp (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) : M.block2 ∘ₘ M.piBetaU = M.piGammaU := by
  obtain ⟨c, hct, hc⟩ := M.withDensity_jointDens hP0
  have hJ := M.measurable_jointDens hLC
  have hJs := M.measurable_jointDens_swap hLC
  ext s hs
  rw [Measure.bind_apply hs M.block2.measurable.aemeasurable, piBetaU,
    lintegral_withDensity_eq_lintegral_mul _ (M.measurable_betaDens hLC)
      (M.block2.measurable_coe hs), piGammaU, withDensity_apply _ hs]
  have e : ∀ β, (M.betaDens * fun β => M.block2 β s) β = ∫⁻ γ in s, M.jointDens γ β := by
    intro β
    have hprob : IsProbabilityMeasure (M.block2 β) := ⟨by
      rw [M.block2_apply, Measure.map_apply (measurable_const_add _) MeasurableSet.univ,
        preimage_univ]
      exact measure_univ⟩
    have hc' := hc β
    have h1 : M.betaDens β = M.jointDens (M.mean2 β) β * c := by
      have h := congrArg (fun m : Measure (Fin p → ℝ) => m univ) hc'
      rw [withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ, smul_apply,
        measure_univ, smul_eq_mul, mul_one] at h
      exact h
    have h2 : ∫⁻ γ in s, M.jointDens γ β = M.jointDens (M.mean2 β) β * c * M.block2 β s := by
      have h := congrArg (fun m : Measure (Fin p → ℝ) => m s) hc'
      rw [withDensity_apply _ hs, smul_apply, smul_eq_mul] at h
      exact h
    rw [Pi.mul_apply, h1, h2]
  rw [lintegral_congr e,
    lintegral_lintegral_swap (f := fun β γ => M.jointDens γ β) hJs.aemeasurable]
  exact lintegral_congr fun γ => M.lintegral_jointDens_beta hLC hLB γ

/-- **Invariance of `π_γ`** (up to a constant). -/
theorem gammaKernel_invariantU (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) : M.gammaKernel ∘ₘ M.piGammaU = M.piGammaU := by
  rw [gammaKernel, ← Measure.comp_assoc, M.block1_comp hLC hLB, M.block2_comp hLC hLB hP0]

/-- **The γ-chain leaves `π_γ` invariant.** -/
theorem gammaKernel_invariant (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) : M.gammaKernel ∘ₘ M.piGamma = M.piGamma := by
  rw [piGamma, Measure.comp_smul, M.gammaKernel_invariantU hLC hLB hP0]

end Model

end TwoBlockGibbs.LogConcaveGroups
