module

public import TwoBlockGibbs.LogConcaveGroups.AdmissibleSet

/-!
# Lemma A.8 and the ellipsoid form of Definition 2.14

With `m` the posterior mean of `γ` (`postMean`) and `f(c) = E_π‖γ̃ - c‖²_{P₀}`:

* `integral_quad_sub`: `f(c) = f(m) + ‖c - m‖²_{P₀}` (bias–variance), since
  `E_π[γ̃] = m` and `γ̃` has finite second moments (`postMoments`).
* `admissible_iff` (Definition 2.14, second form): `c` is admissible iff
  `‖c - m‖²_{P₀} ≤ p/(1 - ρ_hi) - E_π‖γ̃ - m‖²_{P₀}`, a closed ellipsoid
  centred at the posterior mean (`E_π‖γ̃ - m‖²_{P₀} = tr(P₀ Cov_π)`).
* `lemma_A8`: every point `m + s(γ⋆ - m)`, `0 ≤ s ≤ 1`, of the segment from the
  posterior mean to a mode `γ⋆` is admissible; in particular the mean
  (`mean_admissible`). From `mode_admissible` and `‖s d‖² ≤ ‖d‖²`.

Uses E1 as a hypothesis.
-/

@[expose] public section

open Real Matrix MeasureTheory ProbabilityTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

section General

variable {ι : Type*} [Fintype ι]

/-- `‖u - s d‖²_P = ‖u‖²_P - 2s (Pd)ᵀu + s²‖d‖²_P` for symmetric `P`. -/
theorem quad_sub_smul {P : Matrix ι ι ℝ} (hsym : Pᵀ = P) (u d : ι → ℝ) (s : ℝ) :
    (u - s • d) ⬝ᵥ (P *ᵥ (u - s • d))
      = u ⬝ᵥ (P *ᵥ u) - 2 * s * ((P *ᵥ d) ⬝ᵥ u) + s ^ 2 * (d ⬝ᵥ (P *ᵥ d)) := by
  have h1 : d ⬝ᵥ (P *ᵥ u) = (P *ᵥ d) ⬝ᵥ u := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hsym]
  have h2 : u ⬝ᵥ (P *ᵥ d) = (P *ᵥ d) ⬝ᵥ u := dotProduct_comm _ _
  simp only [mulVec_sub, mulVec_smul, dotProduct_sub, sub_dotProduct, dotProduct_smul,
    smul_dotProduct, smul_eq_mul, h1, h2]
  ring

/-- `‖u + v‖²_P ≤ 2‖u‖²_P + 2‖v‖²_P` for `P ⪰ 0`. -/
theorem quad_add_le {P : Matrix ι ι ℝ} (hP : P.PosSemidef) (u v : ι → ℝ) :
    (u + v) ⬝ᵥ (P *ᵥ (u + v)) ≤ 2 * (u ⬝ᵥ (P *ᵥ u)) + 2 * (v ⬝ᵥ (P *ᵥ v)) := by
  have h := hP.dotProduct_mulVec_nonneg (u - v)
  simp only [star_trivial, mulVec_sub, dotProduct_sub, sub_dotProduct] at h
  simp only [mulVec_add, dotProduct_add, add_dotProduct]
  linarith

end General

namespace Model

variable {J p q : ℕ} (M : Model J p q) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}

/-- **The posterior mean** `m = E_π[γ̃]`. -/
noncomputable def postMean : Fin p → ℝ := fun k => ∫ γ, γ k ∂M.piGamma

/-- **A posterior mode exists** (the potential `W` of Lemma A.7(2) is strongly convex). -/
theorem exists_mode (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) :
    ∃ γs, ∀ γ, M.margDens γ ≤ M.margDens γs := by
  obtain ⟨W, -, hW, hWf⟩ := M.lemma_A7_2 hE1 hLC hLB hP0 hR
  have hR' : M.rhoHi Cmin < 1 := hR
  have hK : ((1 - M.rhoHi Cmin) • M.P0).PosDef := hP0.smul (by linarith)
  have hZ0 := M.piGammaU_ne_zero hLC
  have hZt := M.piGammaU_ne_top hLC hLB hP0 hR
  obtain ⟨γs, hmin⟩ := hW.exists_isMin hK
  refine ⟨γs, fun γ => ?_⟩
  have hle : M.margDens γ * (M.piGammaU univ)⁻¹ ≤ M.margDens γs * (M.piGammaU univ)⁻¹ := by
    rw [hWf, hWf]
    exact ENNReal.ofReal_le_ofReal (Real.exp_le_exp.2 (by linarith [hmin γ]))
  calc M.margDens γ = M.margDens γ * (M.piGammaU univ)⁻¹ * M.piGammaU univ := by
        rw [mul_assoc, ENNReal.inv_mul_cancel hZ0 hZt, mul_one]
    _ ≤ M.margDens γs * (M.piGammaU univ)⁻¹ * M.piGammaU univ := by gcongr ?_ * _
    _ = M.margDens γs := by rw [mul_assoc, ENNReal.inv_mul_cancel hZ0 hZt, mul_one]

/-- **Moments of `π_γ`.** `π_γ` is a probability measure, linear functionals are
integrable, and `‖γ̃ - c‖²_{P₀}` is integrable for every `c`. -/
theorem postMoments (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) :
    IsProbabilityMeasure M.piGamma ∧ (∀ b : Fin p → ℝ, Integrable (fun x => b ⬝ᵥ x) M.piGamma) ∧
      ∀ c : Fin p → ℝ,
        Integrable (fun y => (y - c) ⬝ᵥ (M.P0 *ᵥ (y - c))) M.piGamma := by
  obtain ⟨W, -, hW, hWf⟩ := M.lemma_A7_2 hE1 hLC hLB hP0 hR
  have hR' : M.rhoHi Cmin < 1 := hR
  have hK : ((1 - M.rhoHi Cmin) • M.P0).PosDef := hP0.smul (by linarith)
  have hπ := M.isProbabilityMeasure_piGamma (M.piGammaU_ne_zero hLC)
    (M.piGammaU_ne_top hLC hLB hP0 hR)
  refine ⟨hπ, fun b => ?_, fun c => ?_⟩
  · -- `π_γ = gibbs W`, so `Transport.integrable_dot` applies
    have hπW := M.piGamma_eq hLC W hWf
    have hnorm : gibbsNorm W = 1 := by
      have h := measure_univ (μ := M.piGamma)
      rw [hπW, withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ] at h
      exact h
    have htp : tiltPot W 0 = W := funext fun x => by simp [tiltPot]
    have hg : M.piGamma = gibbs (tiltPot W 0) := by
      rw [htp, gibbs, hπW]
      congr 1
      funext x
      rw [gibbsDens_eq, hnorm, inv_one, mul_one]
    rw [hg]
    exact integrable_dot hK hW 0 b
  · obtain ⟨γs, hmode⟩ := M.exists_mode hE1 hLC hLB hP0 hR
    have hadm := M.mode_admissible hE1 hLC hLB hP0 hR hmode
    have hq : ∀ c : Fin p → ℝ, Continuous fun y : Fin p → ℝ => (y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)) :=
      fun c => (continuous_id.sub continuous_const).dotProduct
        (continuous_const.matrix_mulVec (continuous_id.sub continuous_const))
    have hq0 : ∀ y c : Fin p → ℝ, 0 ≤ (y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)) := fun y c => by
      have h := M.P0_posSemidef.dotProduct_mulVec_nonneg (y - c)
      simp only [star_trivial] at h
      exact h
    have hs : Integrable (fun y => (y - γs) ⬝ᵥ (M.P0 *ᵥ (y - γs))) M.piGamma :=
      ⟨(hq γs).measurable.aestronglyMeasurable,
        (hasFiniteIntegral_iff_ofReal (ae_of_all _ fun y => hq0 y γs)).2
          (lt_of_le_of_lt hadm ENNReal.ofReal_lt_top)⟩
    refine ((hs.const_mul 2).add (integrable_const
      (2 * ((γs - c) ⬝ᵥ (M.P0 *ᵥ (γs - c)))))).mono' (hq c).measurable.aestronglyMeasurable
      (ae_of_all _ fun y => ?_)
    rw [Real.norm_eq_abs, abs_of_nonneg (hq0 y c)]
    have h := quad_add_le M.P0_posSemidef (y - γs) (γs - c)
    rw [sub_add_sub_cancel] at h
    exact h

theorem P0_transpose : M.P0ᵀ = M.P0 := by
  simpa [conjTranspose_eq_transpose_of_trivial] using M.P0_posSemidef.isHermitian.eq

/-- **Bias–variance:** `E_π‖γ̃ - c‖²_{P₀} = E_π‖γ̃ - m‖²_{P₀} + ‖c - m‖²_{P₀}`. -/
theorem integral_quad_sub (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (c : Fin p → ℝ) :
    ∫ y, (y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)) ∂M.piGamma
      = ∫ y, (y - M.postMean) ⬝ᵥ (M.P0 *ᵥ (y - M.postMean)) ∂M.piGamma
        + (c - M.postMean) ⬝ᵥ (M.P0 *ᵥ (c - M.postMean)) := by
  obtain ⟨hπ, hlin, hqint⟩ := M.postMoments hE1 hLC hLB hP0 hR
  set m := M.postMean with hm
  set d := c - m with hd
  have hmean : ∀ b : Fin p → ℝ, ∫ x, b ⬝ᵥ x ∂M.piGamma = b ⬝ᵥ m := by
    intro b
    have hcoord : ∀ k, Integrable (fun x : Fin p → ℝ => x k) M.piGamma := fun k => by
      simpa using hlin (Pi.single k 1)
    simp only [dotProduct]
    rw [integral_finsetSum _ fun k _ => (hcoord k).const_mul (b k)]
    exact Finset.sum_congr rfl fun k _ => integral_const_mul (b k) _
  have hpt : ∀ y : Fin p → ℝ, (y - c) ⬝ᵥ (M.P0 *ᵥ (y - c))
      = (y - m) ⬝ᵥ (M.P0 *ᵥ (y - m)) + ((-2 : ℝ) * ((M.P0 *ᵥ d) ⬝ᵥ y)
        + (2 * ((M.P0 *ᵥ d) ⬝ᵥ m) + d ⬝ᵥ (M.P0 *ᵥ d))) := by
    intro y
    have e : y - c = (y - m) - (1 : ℝ) • d := by rw [one_smul, hd]; abel
    rw [e, quad_sub_smul M.P0_transpose, dotProduct_sub]
    ring
  have hI3 : Integrable (fun y : Fin p → ℝ => (-2 : ℝ) * ((M.P0 *ᵥ d) ⬝ᵥ y)) M.piGamma :=
    (hlin _).const_mul _
  have hI2 : Integrable (fun y : Fin p → ℝ => (-2 : ℝ) * ((M.P0 *ᵥ d) ⬝ᵥ y)
      + (2 * ((M.P0 *ᵥ d) ⬝ᵥ m) + d ⬝ᵥ (M.P0 *ᵥ d))) M.piGamma :=
    hI3.add (integrable_const _)
  rw [integral_congr_ae (ae_of_all _ hpt), integral_add (hqint m) hI2,
    integral_add hI3 (integrable_const _), integral_const_mul, hmean]
  have h1 : ∫ _y, (2 * ((M.P0 *ᵥ d) ⬝ᵥ m) + d ⬝ᵥ (M.P0 *ᵥ d)) ∂M.piGamma
      = 2 * ((M.P0 *ᵥ d) ⬝ᵥ m) + d ⬝ᵥ (M.P0 *ᵥ d) := by simp
  rw [h1]
  ring

/-- **Definition 2.14, ellipsoid form.** `c` is admissible iff
`‖c - m‖²_{P₀} ≤ p/(1 - ρ_hi) - E_π‖γ̃ - m‖²_{P₀}`: a closed `P₀`-ellipsoid
centred at the posterior mean. -/
theorem admissible_iff (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (c : Fin p → ℝ) :
    M.admissible Cmin c ↔
      (c - M.postMean) ⬝ᵥ (M.P0 *ᵥ (c - M.postMean))
        ≤ p / (1 - M.rhoHi Cmin)
          - ∫ y, (y - M.postMean) ⬝ᵥ (M.P0 *ᵥ (y - M.postMean)) ∂M.piGamma := by
  obtain ⟨hπ, -, hqint⟩ := M.postMoments hE1 hLC hLB hP0 hR
  have hR' : M.rhoHi Cmin < 1 := hR
  have hB : 0 ≤ (p : ℝ) / (1 - M.rhoHi Cmin) := div_nonneg (Nat.cast_nonneg p) (by linarith)
  have hq0 : ∀ y : Fin p → ℝ, 0 ≤ (y - c) ⬝ᵥ (M.P0 *ᵥ (y - c)) := fun y => by
    have h := M.P0_posSemidef.dotProduct_mulVec_nonneg (y - c)
    simp only [star_trivial] at h
    exact h
  unfold admissible
  rw [← ofReal_integral_eq_lintegral_ofReal (hqint c) (ae_of_all _ hq0),
    ENNReal.ofReal_le_ofReal_iff hB, M.integral_quad_sub hE1 hLC hLB hP0 hR c]
  constructor <;> intro h <;> linarith

/-- **Core 29, Lemma A.8.** Under LC, LB, `P₀ ≻ 0` and Condition R, with E1,
every point of the segment from the posterior mean `m` to a mode `γ⋆` of `π_γ`
is admissible. -/
theorem lemma_A8 (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) {γs : Fin p → ℝ}
    (hmode : ∀ γ, M.margDens γ ≤ M.margDens γs) {s : ℝ} (hs0 : 0 ≤ s) (hs1 : s ≤ 1) :
    M.admissible Cmin (M.postMean + s • (γs - M.postMean)) := by
  have hγs := (M.admissible_iff hE1 hLC hLB hP0 hR γs).1
    (M.mode_admissible hE1 hLC hLB hP0 hR hmode)
  rw [M.admissible_iff hE1 hLC hLB hP0 hR, add_sub_cancel_left, mulVec_smul, dotProduct_smul,
    smul_dotProduct, smul_eq_mul, smul_eq_mul]
  have hd0 : 0 ≤ (γs - M.postMean) ⬝ᵥ (M.P0 *ᵥ (γs - M.postMean)) := by
    have h := M.P0_posSemidef.dotProduct_mulVec_nonneg (γs - M.postMean)
    simp only [star_trivial] at h
    exact h
  have hss : s * s ≤ 1 := by nlinarith
  have : s * (s * ((γs - M.postMean) ⬝ᵥ (M.P0 *ᵥ (γs - M.postMean))))
      ≤ (γs - M.postMean) ⬝ᵥ (M.P0 *ᵥ (γs - M.postMean)) := by
    rw [← mul_assoc]
    exact mul_le_of_le_one_left hd0 hss
  linarith

/-- The posterior mean is admissible (Lemma A.8 at `s = 0`). -/
theorem mean_admissible (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) :
    M.admissible Cmin M.postMean := by
  obtain ⟨γs, hmode⟩ := M.exists_mode hE1 hLC hLB hP0 hR
  have h := M.lemma_A8 hE1 hLC hLB hP0 hR hmode le_rfl zero_le_one
  rwa [zero_smul, add_zero] at h

end Model

end TwoBlockGibbs.LogConcaveGroups
