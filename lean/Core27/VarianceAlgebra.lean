import Core27.RateMatrix

/-!
# Core 27, Layer 2: the variance recursion as algebra (Claim 3, Remark 11)

Plan items 2.4 and 2.5. The probability part (that the chain's covariance
satisfies Remark 13's recursion) is Layer 4. Here the recursion is a
definition, and Claim 3 is proved for it by induction, as in Core 27.

With `W = P₁₁⁻¹` and `M = P₁₂ P₂₂⁻¹ P₂₁`, Remark 13 reads

    S₀ = 0,   S_{l+1} = W + W M W + W M S_l M W.

(With `S₀ = 0` the first step gives Claim 3's base case
`S₁ = W + W M W`.)

* `covSeq_eq`: for a whitening `R` (`W = R Rᴴ`, `A = Rᴴ M R`),
  `S_l = R (Σ_{i<2l} Aⁱ) Rᴴ`. This is Claim 3's first display.
* `claim3_ratio`: `S_l Σ₁₁⁻¹ = R (I - A^{2l}) R⁻¹`, where
  `Σ₁₁⁻¹ = P₁₁ - M` (Remark 12). This is Claim 3's second display,
  `Σ₁₁^{-1/2} S_l Σ₁₁^{-1/2} = I - A^{2l}`, stated without square roots: the
  two sides are similar.
* `remark11_eigen`: if `A v = a v`, then `(I - A^{2l}) v = (1 - a^{2l}) v`.
  So the eigenvalues of the covariance ratio are `1 - aᵢ^{2l}`, and
  `kᵢ⁽ˡ⁾ = 1/(1 - aᵢ^{2l})` as in Remark 11.
-/

open Matrix Finset

namespace Core27

variable {m : Type*} [Fintype m] [DecidableEq m]

/-- Remark 13's recursion, with `S₀ = 0`. -/
def covSeq (W M : Matrix m m ℝ) : ℕ → Matrix m m ℝ
  | 0 => 0
  | l + 1 => W + W * M * W + W * M * covSeq W M l * M * W

/-- **Claim 3** (first display): `S_l = R (Σ_{i<2l} Aⁱ) Rᴴ`, with
`A = Rᴴ M R`. -/
theorem covSeq_eq (R M : Matrix m m ℝ) (l : ℕ) :
    covSeq (R * Rᴴ) M l = R * (∑ i ∈ range (2 * l), (Rᴴ * M * R) ^ i) * Rᴴ := by
  induction l with
  | zero => simp [covSeq]
  | succ l ih =>
    simp only [covSeq, ih]
    rw [show 2 * (l + 1) = 2 * l + 1 + 1 by ring, Finset.sum_range_succ',
      Finset.sum_range_succ']
    have hsum : (∑ i ∈ range (2 * l), (Rᴴ * M * R) ^ (i + 1 + 1))
        = (Rᴴ * M * R) * (∑ i ∈ range (2 * l), (Rᴴ * M * R) ^ i) * (Rᴴ * M * R) := by
      rw [Finset.mul_sum, Finset.sum_mul]
      refine Finset.sum_congr rfl (fun i _ => ?_)
      rw [pow_succ, pow_succ']
    rw [hsum]
    simp only [pow_zero, zero_add, pow_one, Matrix.mul_add, Matrix.add_mul, Matrix.mul_one,
      Matrix.mul_assoc]
    abel

/-- **Claim 3** (second display, without square roots):
`S_l (P₁₁ - M) = R (I - A^{2l}) R⁻¹`, where `P₁₁ - M = Σ₁₁⁻¹` and
`A = Rᴴ M R` for a whitening `R` of `P₁₁`. -/
theorem claim3_ratio {P11 M R : Matrix m m ℝ} (hR : Rᴴ * P11 * R = 1) (hRu : IsUnit R.det)
    (l : ℕ) :
    covSeq P11⁻¹ M l * (P11 - M) = R * (1 - (Rᴴ * M * R) ^ (2 * l)) * R⁻¹ := by
  rw [inv_eq_of_whitening hR hRu, covSeq_eq]
  set A := Rᴴ * M * R with hA
  -- Rᴴ (P₁₁ - M) = (I - A) R⁻¹
  have hP : Rᴴ * P11 = R⁻¹ := by
    have := congrArg (fun X => X * R⁻¹) hR
    simpa [Matrix.mul_assoc, Matrix.mul_nonsing_inv _ hRu] using this
  have hM : Rᴴ * M = A * R⁻¹ := by
    rw [hA, Matrix.mul_assoc (Rᴴ * M), Matrix.mul_nonsing_inv _ hRu, Matrix.mul_one]
  have hK : Rᴴ * (P11 - M) = (1 - A) * R⁻¹ := by
    rw [Matrix.mul_sub, hP, hM, Matrix.sub_mul, Matrix.one_mul]
  -- the geometric sum: S (I - A) = I - A^{2l}
  have hg : (∑ i ∈ range (2 * l), A ^ i) * (1 - A) = 1 - A ^ (2 * l) := by
    have := geom_sum_mul A (2 * l)
    rw [← neg_sub A 1, Matrix.mul_neg, this, neg_sub]
  calc R * (∑ i ∈ range (2 * l), A ^ i) * Rᴴ * (P11 - M)
        = R * (∑ i ∈ range (2 * l), A ^ i) * (Rᴴ * (P11 - M)) := by
        simp only [Matrix.mul_assoc]
    _ = R * ((∑ i ∈ range (2 * l), A ^ i) * (1 - A)) * R⁻¹ := by
        rw [hK]; simp only [Matrix.mul_assoc]
    _ = R * (1 - A ^ (2 * l)) * R⁻¹ := by rw [hg]

/-- `Aᵏ v = aᵏ v` for an eigenvector `v` of `A`. -/
lemma pow_mulVec_eigen {A : Matrix m m ℝ} {a : ℝ} {v : m → ℝ} (hv : A *ᵥ v = a • v) (k : ℕ) :
    (A ^ k) *ᵥ v = a ^ k • v := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ', ← Matrix.mulVec_mulVec, ih, Matrix.mulVec_smul, hv, smul_smul, pow_succ]

/-- **Remark 11**: if `A v = a v`, then `(I - A^{2l}) v = (1 - a^{2l}) v`.
With `kᵢ⁽ˡ⁾ = 1/(1 - aᵢ^{2l})` this gives
`rᵢ⁽ˡ⁾ = kᵢ⁽ˡ⁾/kᵢ₋₁⁽ˡ⁾ = (1 - aᵢ₋₁^{2l})/(1 - aᵢ^{2l})`. -/
theorem remark11_eigen {A : Matrix m m ℝ} {a : ℝ} {v : m → ℝ} (hv : A *ᵥ v = a • v) (l : ℕ) :
    (1 - A ^ (2 * l)) *ᵥ v = (1 - a ^ (2 * l)) • v := by
  rw [Matrix.sub_mulVec, Matrix.one_mulVec, pow_mulVec_eigen hv, sub_smul, one_smul]

end Core27
