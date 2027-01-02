module

public import TwoBlockGibbs.LogConcaveGroups.Certificate

/-!
# The joint mode (Core 29, Lemma F.1) and the start at it

* `lemmaF1`: under LC, LB, `P₀ ≻ 0` and Condition R the joint posterior of
  `(γ, β)` has a mode `(γ̂, β̂)`; at it each `β̂ᵢ` is the mode of `fᵢ(· | γ̂)`
  and the `γ`-equation holds, `r(γ̂, β̂) = 0`. The joint potential is
  `Q`-strongly convex with `Q ≻ 0` (`JointSLC.lean`), so a minimizer exists;
  changing one `βᵢ` changes the potential by the group's tilted potential
  (`jointExp_update`); the `γ`-gradient of the joint log density is the
  residual (`hasFDerivAt_jointExp`) and vanishes at a minimizer.
  (Core 29 states Lemma F.1 under PP, strong LB with FD, or ML; here the
  joint precision is positive definite by Condition R, which the
  convergence results assume anyway. ICM convergence is not formalized.)
* `corollary4_7_jointMode`: from the joint mode,
  `TV ≤ 2Φ(½ρ_hi^k t(Ḡ)/√(1 - ρ_hi)) - 1`, `Ḡ = √(ρ_hi J q/(1 - ρ_hi))`
  (Proposition F.2 with Corollary 4.6).

Uses E1–E4 as hypotheses for the total-variation bound only.
-/

@[expose] public section

open Real Matrix MeasureTheory ProbabilityTheory Set StatFoundations Filter
open scoped Topology

namespace TwoBlockGibbs.LogConcaveGroups

theorem dotL_zero {ι : Type*} [Fintype ι] : dotL (0 : ι → ℝ) = 0 :=
  ContinuousLinearMap.ext fun v => by simp [dotL_apply]

namespace Model

variable {J p q : ℕ} (M : Model J p q) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}

/-- The joint vector with blocks `γ` and `β`. -/
def joint (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) : JIdx J p q → ℝ :=
  Sum.elim γ fun ij => β ij.1 ij.2

theorem gam_joint (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) : gam (joint γ β) = γ := rfl

theorem bet_joint (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) : bet (joint γ β) = β := rfl

/-- Changing `βᵢ` to `b` changes the joint log density by
`Tᵢ(βᵢ) - Tᵢ(b)`, `Tᵢ` the tilted potential of group `i`. -/
theorem jointExp_update (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) (i : Fin J) (b : Fin q → ℝ) :
    M.jointExp γ (Function.update β i b)
      = M.jointExp γ β
        + (tiltPot (M.Vpot i) (M.A i *ᵥ γ) (β i) - tiltPot (M.Vpot i) (M.A i *ᵥ γ) b) := by
  have key : ∀ f : Fin J → ℝ, ∑ j, f j = f i + ∑ j ∈ Finset.univ.erase i, f j :=
    fun f => (Finset.add_sum_erase _ _ (Finset.mem_univ i)).symm
  unfold jointExp
  rw [key, key]
  have hs : ∑ j ∈ Finset.univ.erase i, (-(1 / 2) * ((M.H j *ᵥ γ) ⬝ᵥ ((M.Psi j)⁻¹ *ᵥ (M.H j *ᵥ γ)))
        + ((M.A j *ᵥ γ) ⬝ᵥ Function.update β i b j - M.Vpot j (Function.update β i b j)))
      = ∑ j ∈ Finset.univ.erase i, (-(1 / 2) * ((M.H j *ᵥ γ) ⬝ᵥ ((M.Psi j)⁻¹ *ᵥ (M.H j *ᵥ γ)))
        + ((M.A j *ᵥ γ) ⬝ᵥ β j - M.Vpot j (β j))) :=
    Finset.sum_congr rfl fun j hj => by rw [Function.update_of_ne (Finset.ne_of_mem_erase hj)]
  rw [hs, Function.update_self]
  unfold tiltPot
  ring

/-- **The `γ`-gradient of the joint log density is the residual**:
`∇_γ log π(γ, β) = -Λ(γ - μ_γ) + Σᵢ Aᵢᵀ(βᵢ - Hᵢγ)`. -/
theorem hasFDerivAt_jointExp (β : Fin J → Fin q → ℝ) (c : Fin p → ℝ) :
    HasFDerivAt (fun γ => M.jointExp γ β) (dotL (M.residual c β)) c := by
  have hq0 : HasFDerivAt (fun γ : Fin p → ℝ => (γ - M.muGamma) ⬝ᵥ (M.Lam *ᵥ (γ - M.muGamma)))
      (dotL (M.Lam *ᵥ (c - M.muGamma) + M.Lamᵀ *ᵥ (c - M.muGamma))) c := by
    have h := (hasFDerivAt_quad M.Lam (c - M.muGamma)).comp c
      ((hasFDerivAt_id c).sub_const M.muGamma)
    rw [ContinuousLinearMap.comp_id] at h
    exact h
  have hqi : ∀ i, HasFDerivAt
      (fun γ : Fin p → ℝ => (M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))
      (dotL ((M.H i)ᵀ *ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ c) + ((M.Psi i)⁻¹)ᵀ *ᵥ (M.H i *ᵥ c)))) c :=
    fun i => by
      have h := (hasFDerivAt_quad (M.Psi i)⁻¹ (M.H i *ᵥ c)).comp c (hasFDerivAt_mulVec (M.H i) c)
      rw [dotL_comp_mulVecL] at h
      exact h
  have hlin : ∀ i, HasFDerivAt (fun γ : Fin p → ℝ => (M.A i *ᵥ γ) ⬝ᵥ β i)
      (dotL ((M.A i)ᵀ *ᵥ β i)) c := fun i =>
    (dotL ((M.A i)ᵀ *ᵥ β i)).hasFDerivAt.congr_of_eventuallyEq
      (Eventually.of_forall fun γ => by
        rw [dotL_apply, mulVec_transpose, ← dotProduct_mulVec, dotProduct_comm])
  have hsum := HasFDerivAt.sum (u := Finset.univ) fun i (_ : i ∈ Finset.univ) =>
    ((hqi i).const_mul (-(1 / 2))).add ((hlin i).sub_const (M.Vpot i (β i)))
  have htot := (hq0.const_mul (-(1 / 2))).add hsum
  refine (htot.congr_fderiv ?_).congr_of_eventuallyEq (Eventually.of_forall fun γ => ?_)
  · have hΛ : M.Lamᵀ = M.Lam := by
      simpa [conjTranspose_eq_transpose_of_trivial] using M.Lam_posSemidef.isHermitian.eq
    have e1 : (-(1 / 2) : ℝ) • (M.Lam *ᵥ (c - M.muGamma) + M.Lamᵀ *ᵥ (c - M.muGamma))
        = -(M.Lam *ᵥ (c - M.muGamma)) := by
      rw [hΛ, ← two_smul ℝ (M.Lam *ᵥ (c - M.muGamma)), smul_smul,
        show (-(1 / 2) : ℝ) * 2 = -1 by norm_num, neg_one_smul]
    have e2 : ∀ i, (-(1 / 2) : ℝ) • ((M.H i)ᵀ *ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ c)
        + ((M.Psi i)⁻¹)ᵀ *ᵥ (M.H i *ᵥ c))) = -((M.A i)ᵀ *ᵥ (M.H i *ᵥ c)) := fun i => by
      rw [M.Psi_inv_transpose i, ← two_smul ℝ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ c)), mulVec_smul,
        smul_smul, show (-(1 / 2) : ℝ) * 2 = -1 by norm_num, neg_one_smul, A, transpose_mul,
        M.Psi_inv_transpose i, mulVec_mulVec]
    simp only [← dotL_smul, ← dotL_sum, ← dotL_add]
    congr 1
    simp only [e1, e2]
    rw [residual]
    congr 1
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [mulVec_sub]
    abel
  · simp only [jointExp, Pi.add_apply, Finset.sum_apply]

/-- **Core 29, Lemma F.1 (the joint mode).** Under LC, LB, `P₀ ≻ 0` and
Condition R, the joint posterior has a mode `(γ̂, β̂)`; at it each `β̂ᵢ` is the
mode of `fᵢ(· | γ̂)` and the residual of the `γ`-equation vanishes. -/
theorem lemmaF1 (hLC : M.LC) (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) :
    ∃ (γh : Fin p → ℝ) (βh : Fin J → Fin q → ℝ),
      (∀ i b, tiltPot (M.Vpot i) (M.A i *ᵥ γh) (βh i) ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γh) b) ∧
        M.residual γh βh = 0 := by
  have hQ := M.jointPrec_posDef hP0 hLB hR
  have hU := M.strongConvexWith_jointPot hLC hLB hQ.posSemidef
  obtain ⟨z, hz⟩ := hU.exists_isMin hQ
  refine ⟨gam z, bet z, fun i b => ?_, ?_⟩
  · have h := hz (joint (gam z) (Function.update (bet z) i b))
    simp only [jointPot, gam_joint, bet_joint] at h
    rw [M.jointExp_update] at h
    linarith
  · have hmin : IsLocalMin (fun γ => -M.jointExp γ (bet z)) (gam z) :=
      Eventually.of_forall fun γ => by
        have h := hz (joint γ (bet z))
        simpa only [jointPot, gam_joint, bet_joint] using h
    have hd := (M.hasFDerivAt_jointExp (bet z) (gam z)).neg
    have h0 := hmin.hasFDerivAt_eq_zero hd
    have h1 : dotL (-M.residual (gam z) (bet z)) = dotL 0 := by
      rw [dotL_neg, h0, dotL_zero]
    simpa using dotL_injective h1

/-- **The start at the joint mode** (Corollary 4.7 with `r = 0`): with
`Ḡ = √(ρ_hi J q)/√(1 - ρ_hi)`, `TV(L(γ⁽ᵏ⁾), π_γ) ≤ 2Φ(½ρ_hi^k t(Ḡ)/√(1 - ρ_hi)) - 1`. -/
theorem corollary4_7_jointMode (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) {γh : Fin p → ℝ} {βh : Fin J → Fin q → ℝ}
    (hmode : ∀ i b, tiltPot (M.Vpot i) (M.A i *ᵥ γh) (βh i) ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γh) b)
    (hr : M.residual γh βh = 0) {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γh) k) M.piGamma
      ≤ tvShape (M.rhoHi Cmin ^ k
          * (tfun p (√(M.rhoHi Cmin * (J * q)) / √(1 - M.rhoHi Cmin)) / √(1 - M.rhoHi Cmin))) := by
  have h := M.corollary4_7 hE1 hE2 hE3 hE4 hLC hLB hP0 hR hmode hk
  simpa only [Gbar, hr, zero_dotProduct, Real.sqrt_zero, zero_add] using h

end Model

end TwoBlockGibbs.LogConcaveGroups
