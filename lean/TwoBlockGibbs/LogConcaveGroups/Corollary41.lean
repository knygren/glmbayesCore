module

public import TwoBlockGibbs.LogConcaveGroups.LemmaA8
public import StatFoundations.Probability.TotalVariation.StatlibBridge

/-!
# The rest of Theorem 3.1(2) and Corollary 4.1

* `theorem3_1_2_bounded`: the bounded form
  `TV(L(γ⁽ᵏ⁾), π_γ) ≤ 2Φ(½ρ_hi^k D) - 1`, `D = ‖γ⁽⁰⁾ - c‖_{P₀} + √(p/(1 - ρ_hi))`.
* `theorem3_1_2_joint`: the same bounds hold for the joint law of
  `(γ⁽ᵏ⁾, β⁽ᵏ⁺¹⁾)`, which is `L(γ⁽ᵏ⁾) ⊗ block1` against `π_γ ⊗ block1`: a common
  Markov kernel leaves TV unchanged (`tv_compProd_left`, from Statlib).
* `corollary4_1_1`: the bound with `‖γ⁽⁰⁾ - c‖_{P₀}` replaced by the
  `P₀`-distance from `γ⁽⁰⁾` to the admissible set (`distAdm`).
* `corollary4_1_3` (run length): from an admissible start, if `2Φ(z/2) - 1 ≤ τ`
  (for instance `z = z_τ = 2Φ⁻¹((1 + τ)/2)`) and
  `k ≥ max{1, log(√(p/(1 - ρ_hi))/z)/log(1/ρ_hi)}`, then the TV is at most `τ`.

Uses E1–E4 as hypotheses.
-/

@[expose] public section

open Real Matrix MeasureTheory ProbabilityTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

/-- `ρ^k D ≤ z` once `k ≥ log(D/z)/log(1/ρ)` (`0 < ρ < 1`, `D, z > 0`). -/
theorem pow_mul_le_of_log {ρ D z : ℝ} (hρ0 : 0 < ρ) (hρ1 : ρ < 1) (hD : 0 < D) (hz : 0 < z)
    {k : ℕ} (hk : Real.log (D / z) / Real.log (1 / ρ) ≤ k) : ρ ^ k * D ≤ z := by
  have hl : 0 < Real.log (1 / ρ) := Real.log_pos (by rw [one_div]; exact one_lt_inv₀ hρ0 |>.2 hρ1)
  have h1 : Real.log (D / z) ≤ k * Real.log (1 / ρ) := (div_le_iff₀ hl).1 hk
  rw [Real.log_div hD.ne' hz.ne', one_div, Real.log_inv] at h1
  have h2 : Real.log (ρ ^ k * D) ≤ Real.log z := by
    rw [Real.log_mul (pow_pos hρ0 k).ne' hD.ne', Real.log_pow]
    linarith
  exact (Real.log_le_log_iff (by positivity) hz).1 h2

namespace Model

variable {J p q : ℕ} (M : Model J p q) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}

/-- **Core 29, Theorem 3.1(2), bounded form.** -/
theorem theorem3_1_2_bounded (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (γ0 c : Fin p → ℝ) (hc : M.admissible Cmin c)
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma
      ≤ tvShape (M.rhoHi Cmin ^ k
          * (√((γ0 - c) ⬝ᵥ (M.P0 *ᵥ (γ0 - c))) + √(p / (1 - M.rhoHi Cmin)))) :=
  M.theorem3_1_2_bounded_of_le hE1 hE2 hE3 hE4 hLC hLB hP0 (M.piGammaU_ne_zero hLC)
    (M.piGammaU_ne_top hLC hLB hP0 hR) γ0 c
    (div_nonneg (Nat.cast_nonneg p) (sub_nonneg.2 (le_of_lt hR))) hc hk

theorem isMarkovKernel_block1 (hLC : M.LC) (hLB : M.LB Cmin) : IsMarkovKernel M.block1 :=
  ⟨fun γ => by
    have : ∀ i γ, IsProbabilityMeasure (M.condLaw i γ) := M.condLaw_isProb hLC hLB
    rw [M.block1_eq_pi hLC hLB γ]
    infer_instance⟩

/-- **Theorem 3.1(2) for the joint law of `(γ⁽ᵏ⁾, β⁽ᵏ⁺¹⁾)`**: its TV distance to
the stationary joint law `π_γ ⊗ block1` equals `TV(L(γ⁽ᵏ⁾), π_γ)`, so both bounds of
Theorem 3.1(2) apply to it. -/
theorem theorem3_1_2_joint (hLC : M.LC) (hLB : M.LB Cmin) (hP0 : M.P0.PosDef)
    (hR : M.ConditionR Cmin) (γ0 : Fin p → ℝ) (k : ℕ) :
    tv (M.chainLaw (Measure.dirac γ0) k ⊗ₘ M.block1) (M.piGamma ⊗ₘ M.block1)
      = tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma := by
  have h1 := M.isMarkovKernel_block1 hLC hLB
  have h2 := M.isMarkovKernel_block2
  have hπ := M.isProbabilityMeasure_piGamma (M.piGammaU_ne_zero hLC)
    (M.piGammaU_ne_top hLC hLB hP0 hR)
  have hK : IsMarkovKernel M.gammaKernel := by
    unfold gammaKernel
    infer_instance
  have hL : IsProbabilityMeasure (M.chainLaw (Measure.dirac γ0) k) :=
    isProbabilityMeasure_iterComp M.gammaKernel (Measure.dirac γ0) k
  exact tv_compProd_left _ _ _

/-- The `P₀`-distance from `γ⁽⁰⁾` to the admissible set (Definition 2.14). -/
noncomputable def distAdm (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) (γ0 : Fin p → ℝ) : ℝ :=
  sInf ((fun c => √((γ0 - c) ⬝ᵥ (M.P0 *ᵥ (γ0 - c)))) '' {c | M.admissible Cmin c})

/-- **Core 29, Corollary 4.1(1).** For any start, the bound of Theorem 3.1(2)
holds with `‖γ⁽⁰⁾ - c‖_{P₀}` replaced by the distance to the admissible set. -/
theorem corollary4_1_1 (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (γ0 : Fin p → ℝ) {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma
      ≤ M.rhoHi Cmin ^ k / √(2 * π) * (M.distAdm Cmin γ0 + √(p / (1 - M.rhoHi Cmin))) := by
  have hρ0 : 0 ≤ M.rhoHi Cmin := M.rhoG_nonneg Cmin
  have hA : 0 ≤ M.rhoHi Cmin ^ k / √(2 * π) := div_nonneg (pow_nonneg hρ0 _) (Real.sqrt_nonneg _)
  have hall := fun c (hc : M.admissible Cmin c) =>
    M.theorem3_1_2 hE1 hE2 hE3 hE4 hLC hLB hP0 hR γ0 c hc hk
  have hm := M.mean_admissible hE1 hLC hLB hP0 hR
  rcases hA.eq_or_lt with h0 | hApos
  · have h := hall _ hm
    rw [← h0, zero_mul] at h ⊢
    exact h
  · have key : tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma / (M.rhoHi Cmin ^ k / √(2 * π))
        - √(p / (1 - M.rhoHi Cmin)) ≤ M.distAdm Cmin γ0 := by
      refine le_csInf ⟨_, M.postMean, hm, rfl⟩ ?_
      rintro _ ⟨c, hc, rfl⟩
      have h := hall c hc
      have h' := (div_le_iff₀ hApos).2 (by linarith [h] :
        tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma
          ≤ (√((γ0 - c) ⬝ᵥ (M.P0 *ᵥ (γ0 - c))) + √(p / (1 - M.rhoHi Cmin)))
            * (M.rhoHi Cmin ^ k / √(2 * π)))
      linarith
    have h2 := (div_le_iff₀ hApos).1 (by linarith [key] :
      tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma / (M.rhoHi Cmin ^ k / √(2 * π))
        ≤ M.distAdm Cmin γ0 + √(p / (1 - M.rhoHi Cmin)))
    linarith

/-- **Core 29, Corollary 4.1(3) (run length).** From an admissible start, if
`2Φ(z/2) - 1 ≤ τ` with `z > 0` and `k ≥ log(√(p/(1 - ρ_hi))/z)/log(1/ρ_hi)`,
`k ≥ 1`, then `TV(L(γ⁽ᵏ⁾), π_γ) ≤ τ`. (The paper takes `z = z_τ = 2Φ⁻¹((1 + τ)/2)`,
for which `2Φ(z/2) - 1 = τ`.) -/
theorem corollary4_1_3 (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (γ0 : Fin p → ℝ) (hγ0 : M.admissible Cmin γ0)
    {τ z : ℝ} (hz : 0 < z) (hzτ : tvShape z ≤ τ) {k : ℕ} (hk1 : 1 ≤ k)
    (hk : Real.log (√(p / (1 - M.rhoHi Cmin)) / z) / Real.log (1 / M.rhoHi Cmin) ≤ k) :
    tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma ≤ τ := by
  have h := M.theorem3_1_2_bounded hE1 hE2 hE3 hE4 hLC hLB hP0 hR γ0 γ0 hγ0 hk1
  rw [sub_self, zero_dotProduct, Real.sqrt_zero, zero_add] at h
  refine h.trans ((tvShape_mono ?_).trans hzτ)
  have hρ0 : 0 ≤ M.rhoHi Cmin := M.rhoG_nonneg Cmin
  have hR' : M.rhoHi Cmin < 1 := hR
  rcases hρ0.eq_or_lt with h0 | hρpos
  · rw [← h0, zero_pow (by omega), zero_mul]
    exact hz.le
  rcases (Real.sqrt_nonneg (p / (1 - M.rhoHi Cmin))).eq_or_lt with hD0 | hDpos
  · rw [← hD0, mul_zero]
    exact hz.le
  exact pow_mul_le_of_log hρpos hR' hDpos hz hk

end Model

end TwoBlockGibbs.LogConcaveGroups
