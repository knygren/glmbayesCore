module

public import TwoBlockGibbs.GaussianTarget.Theorem3
public import TwoBlockGibbs.GaussianTarget.Envelope

/-!
# Core 27, Layer 4: Corollary 1 (as implemented)

**Corollary 1.** For `l ≥ 1`,

    TV ≤ (λ*)ˡ √(D₀/(2π))
         + Σᵢ [ aᵢ^{2l} / (√(1−aᵢ²) √(1−aᵢ₋₁²)) ] √((n+1−i)/2) c_{n+1−i}.

This is the form `two_block_tv_bound(method = "corollary1")` evaluates: the
mean term uses Remark 2 at index 1 (`remark18`), and the variance term
includes Remark 5's factor `√((n+1−i)/2)` (`ASSUMPTIONS.md` §4). Indices are
shifted by one as in Theorem 3: term `i < n` uses `ã_{i+1}` and `ãᵢ`
(`chainA`, with `ã₀ = 0`), dimension `n − i`, and `c_m = erfConst m`.

* `dTerm_chain_le`: one variance term, by `remark5` and Remark 17
  (`remark17_identity`, `remark17`); a term with `rᵢ⁽ˡ⁾ = 1` is `0`;
* `theorem3_envelope`: Theorem 3's right side is at most the envelope;
* `corollary1`: Theorem 3 with the envelope, under Theorem 3's hypotheses;
* `corollary1_core`: the same in Core 27's own terms (from `theorem3_core`);
* `geomErgodic_core`: **Definition 7**, the x₁-chain is geometrically
  ergodic, with rate `t = max(λ*, 1/2)` (any `t ∈ [λ*, 1)`, `t > 0`, works;
  `t = λ*` itself when `λ* > 0`), from `aᵢ^{2l} ≤ aᵢˡ ≤ tˡ`.

No cited assumption.
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Matrix WithLp Finset
open StatFoundations

namespace TwoBlockGibbs.GaussianTarget

/-- `c_m ≥ 0`. -/
lemma erfConst_nonneg {m : ℕ} (hm : 1 ≤ m) : 0 ≤ erfConst m := by
  unfold erfConst erfMax
  have h1 : (0 : ℝ) ≤ ((m : ℝ) - 1) / 2 := by
    have := one_le_natCast hm
    linarith
  exact div_nonneg (mul_nonneg (Real.rpow_nonneg h1 _) (Real.exp_pos _).le) (erfDen_pos hm).le

lemma chainA_nonneg {n : ℕ} {a : Fin n → ℝ} (ha0 : ∀ j, 0 ≤ a j) (i : ℕ) : 0 ≤ chainA a i := by
  cases i with
  | zero => exact le_rfl
  | succ i =>
    simp only [chainA]
    split_ifs
    · exact ha0 _
    · exact le_rfl

lemma chainA_lt_one {n : ℕ} {a : Fin n → ℝ} (ha1 : ∀ j, a j < 1) (i : ℕ) : chainA a i < 1 := by
  cases i with
  | zero => exact zero_lt_one
  | succ i =>
    simp only [chainA]
    split_ifs
    · exact ha1 _
    · exact zero_lt_one

lemma chainA_mono {n : ℕ} {a : Fin n → ℝ} (hmono : Monotone a) (ha0 : ∀ j, 0 ≤ a j) {i : ℕ}
    (hi : i < n) : chainA a i ≤ chainA a (i + 1) := by
  cases i with
  | zero => exact chainA_nonneg ha0 (0 + 1)
  | succ j =>
    have hj : j < n := by omega
    simp only [chainA, dite_eq_left hj, dite_eq_left hi]
    exact hmono (Fin.mk_le_mk.2 (Nat.le_succ j))

/-- **One variance term.** For `0 ≤ b ≤ c < 1`, `m ≥ 1` and `l ≥ 1`,
`dTerm m ((1 − b^{2l})/(1 − c^{2l})) ≤ c^{2l}/(√(1−c²)√(1−b²)) · √(m/2) · c_m`. -/
lemma dTerm_chain_le {m : ℕ} (hm : 1 ≤ m) {b c : ℝ} (hb0 : 0 ≤ b) (hbc : b ≤ c) (hc1 : c < 1)
    {l : ℕ} (hl : 1 ≤ l) :
    dTerm m ((1 - b ^ (2 * l)) / (1 - c ^ (2 * l)))
      ≤ c ^ (2 * l) / (√(1 - c ^ 2) * √(1 - b ^ 2)) * √((m : ℝ) / 2) * erfConst m := by
  have hc0 : 0 ≤ c := hb0.trans hbc
  have hcl : c ^ (2 * l) < 1 := pow_lt_one₀ hc0 hc1 (by omega)
  have hbcl : b ^ (2 * l) ≤ c ^ (2 * l) := pow_le_pow_left₀ hb0 hbc _
  have hK : 0 ≤ √((m : ℝ) / 2) * erfConst m :=
    mul_nonneg (Real.sqrt_nonneg _) (erfConst_nonneg hm)
  have hrhs : 0 ≤ c ^ (2 * l) / (√(1 - c ^ 2) * √(1 - b ^ 2)) :=
    div_nonneg (pow_nonneg hc0 _) (mul_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _))
  rcases eq_or_lt_of_le hbcl with heq | hlt
  · have h1 : (1 - b ^ (2 * l)) / (1 - c ^ (2 * l)) = 1 := by
      rw [heq]
      exact div_self (by linarith)
    rw [h1, dTerm, ite_eq_right (lt_irrefl (1 : ℝ))]
    exact mul_nonneg (mul_nonneg hrhs (Real.sqrt_nonneg _)) (erfConst_nonneg hm)
  · have hr : 1 < (1 - b ^ (2 * l)) / (1 - c ^ (2 * l)) := by
      rw [one_lt_div (by linarith)]
      linarith
    calc dTerm m ((1 - b ^ (2 * l)) / (1 - c ^ (2 * l)))
        ≤ (√((1 - b ^ (2 * l)) / (1 - c ^ (2 * l)))
            - 1 / √((1 - b ^ (2 * l)) / (1 - c ^ (2 * l)))) * √((m : ℝ) / 2) * erfConst m :=
          remark5 hm hr
      _ = (c ^ (2 * l) - b ^ (2 * l)) / (√(1 - c ^ (2 * l)) * √(1 - b ^ (2 * l)))
            * √((m : ℝ) / 2) * erfConst m := by
          rw [remark17_identity hbcl hcl]
      _ ≤ c ^ (2 * l) / (√(1 - c ^ 2) * √(1 - b ^ 2)) * √((m : ℝ) / 2) * erfConst m := by
          rw [mul_assoc, mul_assoc]
          exact mul_le_mul_of_nonneg_right (remark17 hb0 hbc hc1 hl) hK

/-- **Theorem 3's right side is at most Corollary 1's envelope.** -/
theorem theorem3_envelope {n : ℕ} {a : Fin n → ℝ} (hmono : Monotone a) (ha0 : ∀ j, 0 ≤ a j)
    (ha1 : ∀ j, a j < 1) {lam D₀ : ℝ} (hlam0 : 0 ≤ lam) {l : ℕ} (hl : 1 ≤ l) :
    (∑ i ∈ range n, dTerm (n - i)
        ((1 - chainA a i ^ (2 * l)) / (1 - chainA a (i + 1) ^ (2 * l))))
      + erfN 1 (1 / 2 * lam ^ l * √D₀ / √2)
      ≤ lam ^ l * √(D₀ / (2 * π))
        + ∑ i ∈ range n, chainA a (i + 1) ^ (2 * l)
            / (√(1 - chainA a (i + 1) ^ 2) * √(1 - chainA a i ^ 2))
            * √(((n - i : ℕ) : ℝ) / 2) * erfConst (n - i) := by
  refine (add_comm _ _).trans_le (add_le_add (remark18 hlam0 l)
    (Finset.sum_le_sum fun i hi => ?_))
  have hi' := Finset.mem_range.1 hi
  exact dTerm_chain_le (by omega) (chainA_nonneg ha0 i) (chainA_mono hmono ha0 hi')
    (chainA_lt_one ha1 (i + 1)) hl

/-- **Corollary 1**, under Theorem 3's hypotheses. -/
theorem corollary1 {n : ℕ} (μ₁ x₀ : EuclideanSpace ℝ (Fin n))
    {P11 M : Matrix (Fin n) (Fin n) ℝ} (hP11 : P11.PosDef) (hM : M.PosSemidef)
    (hS : (P11 - M).PosDef) {R : Matrix (Fin n) (Fin n) ℝ} (hR : Rᴴ * P11 * R = 1)
    (hRu : IsUnit R.det) {U : Matrix (Fin n) (Fin n) ℝ} {a : Fin n → ℝ}
    (hU1 : Uᴴ * U = 1) (hU2 : U * Uᴴ = 1) (hUA : Uᴴ * (Rᴴ * M * R) * U = diagonal a)
    (ha0 : ∀ j, 0 ≤ a j) (ha1 : ∀ j, a j < 1) (hmono : Monotone a)
    (hA : (Rᴴ * M * R).IsHermitian) {lam : ℝ} (hlam0 : 0 ≤ lam)
    (hspec : ∀ i, 0 ≤ hA.eigenvalues i ∧ hA.eigenvalues i ≤ lam ∧ hA.eigenvalues i ≤ 1)
    {l : ℕ} (hl : 1 ≤ l) :
    tv (lawX1 μ₁ P11 M x₀ l) (multivariateGaussian μ₁ (P11 - M)⁻¹)
      ≤ lam ^ l * √((ofLp (x₀ - μ₁) ⬝ᵥ (P11 - M) *ᵥ ofLp (x₀ - μ₁)) / (2 * π))
        + ∑ i ∈ range n, chainA a (i + 1) ^ (2 * l)
            / (√(1 - chainA a (i + 1) ^ 2) * √(1 - chainA a i ^ 2))
            * √(((n - i : ℕ) : ℝ) / 2) * erfConst (n - i) :=
  (theorem3 μ₁ x₀ hP11 hM hS hR hRu hU1 hU2 hUA ha0 ha1 hmono hA hlam0 hspec hl).trans
    (theorem3_envelope hmono ha0 ha1 hlam0 hl)

open Polynomial in
/-- **Corollary 1 (Core 27's statement).** For the sampler with precision
`P ≻ 0` and `M = P₁₂ P₂₂⁻¹ P₁₂ᴴ`, there are `0 ≤ a₁ ≤ … ≤ aₙ < 1`, the
eigenvalues of `P₁₁⁻¹ M`, such that for every `l ≥ 1`,
`TV(·, N(μ₁, Σ₁₁)) ≤ (λ*)ˡ √(D₀/(2π)) + Σᵢ aᵢ^{2l}/(√(1−aᵢ²)√(1−aᵢ₋₁²)) √((n−i)/2) c_{n−i}`,
with `λ* = max aⱼ`. -/
theorem corollary1_core {n : ℕ} {κ : Type*} [Fintype κ] [DecidableEq κ]
    (μ₁ : EuclideanSpace ℝ (Fin n)) {P11 : Matrix (Fin n) (Fin n) ℝ}
    {P12 : Matrix (Fin n) κ ℝ} {P22 : Matrix κ κ ℝ}
    (hP : (fromBlocks P11 P12 P12ᴴ P22).PosDef) :
    ∃ a : Fin n → ℝ, Monotone a ∧ (∀ j, 0 ≤ a j ∧ a j < 1) ∧
      (P11⁻¹ * (P12 * P22⁻¹ * P12ᴴ)).charpoly = ∏ j, (X - C (a j)) ∧
      ∀ x₀ : EuclideanSpace ℝ (Fin n), ∀ l, 1 ≤ l →
        tv (lawX1 μ₁ P11 (P12 * P22⁻¹ * P12ᴴ) x₀ l)
            (multivariateGaussian μ₁ (P11 - P12 * P22⁻¹ * P12ᴴ)⁻¹)
          ≤ (⨆ j, a j) ^ l
              * √((ofLp (x₀ - μ₁) ⬝ᵥ (P11 - P12 * P22⁻¹ * P12ᴴ) *ᵥ ofLp (x₀ - μ₁)) / (2 * π))
            + ∑ i ∈ range n, chainA a (i + 1) ^ (2 * l)
                / (√(1 - chainA a (i + 1) ^ 2) * √(1 - chainA a i ^ 2))
                * √(((n - i : ℕ) : ℝ) / 2) * erfConst (n - i) := by
  obtain ⟨a, hmono, hab, hchar, hT3⟩ := theorem3_core μ₁ hP
  have ha0 : ∀ j, 0 ≤ a j := fun j => (hab j).1
  exact ⟨a, hmono, hab, hchar, fun x₀ l hl =>
    (hT3 x₀ l hl).trans (theorem3_envelope hmono ha0 (fun j => (hab j).2)
      (Real.iSup_nonneg ha0) hl)⟩

/-- **Definition 7: geometric ergodicity.** For `P ≻ 0`, the x₁-chain of the
two-block sampler is geometrically ergodic: for every start `x₀` and `l ≥ 1`,
`TV(lawX1 x₀ l, N(μ₁, Σ₁₁)) ≤ g(x₀) tˡ` with `t = max(λ*, 1/2) < 1` and
`g(x₀) = √(D₀/(2π)) + Σᵢ √((n−i)/2) c_{n−i} / (√(1−ã_{i+1}²) √(1−ãᵢ²))`.
Any `t ∈ [λ*, 1)` with `t > 0` works the same way; `max(λ*, 1/2)` covers
`λ* = 0` too. -/
theorem geomErgodic_core {n : ℕ} {κ : Type*} [Fintype κ] [DecidableEq κ]
    (μ₁ : EuclideanSpace ℝ (Fin n)) {P11 : Matrix (Fin n) (Fin n) ℝ}
    {P12 : Matrix (Fin n) κ ℝ} {P22 : Matrix κ κ ℝ}
    (hP : (fromBlocks P11 P12 P12ᴴ P22).PosDef) :
    GeomErgodic (fun l (x₀ : EuclideanSpace ℝ (Fin n)) =>
      tv (lawX1 μ₁ P11 (P12 * P22⁻¹ * P12ᴴ) x₀ l)
        (multivariateGaussian μ₁ (P11 - P12 * P22⁻¹ * P12ᴴ)⁻¹)) := by
  obtain ⟨a, -, hab, -, hC⟩ := corollary1_core μ₁ hP
  have ha0 : ∀ j, 0 ≤ a j := fun j => (hab j).1
  have hbdd : BddAbove (Set.range a) := (Set.finite_range a).bddAbove
  set lam := ⨆ j, a j with hlam
  have hlam0 : 0 ≤ lam := Real.iSup_nonneg ha0
  have hlam1 : lam < 1 := by
    rcases isEmpty_or_nonempty (Fin n) with h | h
    · rw [hlam, Real.iSup_of_isEmpty]
      exact zero_lt_one
    · obtain ⟨j, hj⟩ := exists_eq_ciSup_of_finite (f := a)
      rw [hlam, ← hj]
      exact (hab j).2
  set t : ℝ := max lam (1 / 2) with ht
  have ht0 : 0 < t := lt_max_of_lt_right (by norm_num)
  have ht1 : t < 1 := max_lt hlam1 (by norm_num)
  have hlt : lam ≤ t := le_max_left _ _
  have hc0 : ∀ i, 0 ≤ chainA a i := chainA_nonneg ha0
  have hcl : ∀ i, chainA a i ≤ lam := by
    intro i
    cases i with
    | zero => exact hlam0
    | succ i =>
      simp only [chainA]
      split_ifs with h
      · exact le_ciSup hbdd _
      · exact hlam0
  set coef : ℕ → ℝ := fun i => 1 / (√(1 - chainA a (i + 1) ^ 2) * √(1 - chainA a i ^ 2))
      * √(((n - i : ℕ) : ℝ) / 2) * erfConst (n - i) with hcoef
  refine ⟨fun x₀ =>
      √((ofLp (x₀ - μ₁) ⬝ᵥ (P11 - P12 * P22⁻¹ * P12ᴴ) *ᵥ ofLp (x₀ - μ₁)) / (2 * π))
        + ∑ i ∈ range n, coef i, t, ht0, ht1, fun x₀ l hl => (hC x₀ l hl).trans ?_⟩
  have hpow : ∀ i, chainA a i ^ (2 * l) ≤ t ^ l := fun i =>
    calc chainA a i ^ (2 * l) ≤ chainA a i ^ l :=
          pow_le_pow_of_le_one (hc0 i) ((hcl i).trans hlam1.le) (by omega)
      _ ≤ t ^ l := pow_le_pow_left₀ (hc0 i) ((hcl i).trans hlt) l
  have hterm : ∀ i ∈ range n, chainA a (i + 1) ^ (2 * l)
      / (√(1 - chainA a (i + 1) ^ 2) * √(1 - chainA a i ^ 2))
      * √(((n - i : ℕ) : ℝ) / 2) * erfConst (n - i) ≤ t ^ l * coef i := by
    intro i hi
    have hi' := Finset.mem_range.1 hi
    have hcoef0 : 0 ≤ coef i :=
      mul_nonneg (mul_nonneg (div_nonneg zero_le_one
        (mul_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _))) (Real.sqrt_nonneg _))
        (erfConst_nonneg (by omega))
    calc _ = chainA a (i + 1) ^ (2 * l) * coef i := by
          rw [hcoef]
          ring
      _ ≤ t ^ l * coef i := mul_le_mul_of_nonneg_right (hpow (i + 1)) hcoef0
  have hsum := Finset.sum_le_sum hterm
  rw [← Finset.mul_sum] at hsum
  have hS := Real.sqrt_nonneg
    ((ofLp (x₀ - μ₁) ⬝ᵥ (P11 - P12 * P22⁻¹ * P12ᴴ) *ᵥ ofLp (x₀ - μ₁)) / (2 * π))
  have hlampow : lam ^ l ≤ t ^ l := pow_le_pow_left₀ hlam0 hlt l
  beta_reduce
  calc _ ≤ t ^ l * √((ofLp (x₀ - μ₁) ⬝ᵥ (P11 - P12 * P22⁻¹ * P12ᴴ) *ᵥ ofLp (x₀ - μ₁))
          / (2 * π)) + t ^ l * ∑ i ∈ range n, coef i :=
        add_le_add (mul_le_mul_of_nonneg_right hlampow hS) hsum
    _ = _ := by ring

end TwoBlockGibbs.GaussianTarget
