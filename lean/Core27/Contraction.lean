import Core27.VarianceAlgebra

/-!
# Core 27, Layer 2: Claim 2's contraction

Plan item 2.6. Claim 2 bounds the mean error after `l` sweeps:

    (Tˡ e)ᵀ Σ₁₁⁻¹ (Tˡ e) ≤ (λ*)^{2l} eᵀ Σ₁₁⁻¹ e,

with `T = P₁₁⁻¹ M`, `M = P₁₂ P₂₂⁻¹ P₂₁`, `Σ₁₁⁻¹ = P₁₁ - M` (Remark 12), and
`λ*` the largest eigenvalue of `A`.

* `claim2_contraction`: in whitened coordinates. For a symmetric `A` with
  eigenvalues `aᵢ ∈ [0, 1]` and `aᵢ ≤ λ`,
  `(Aˡ w)ᵀ (I - A) (Aˡ w) ≤ λ^{2l} wᵀ (I - A) w`. The proof expands both
  sides in an orthonormal eigenbasis of `A` (Parseval), giving
  `Σᵢ aᵢ^{2l}(1 - aᵢ)cᵢ² ≤ λ^{2l} Σᵢ (1 - aᵢ)cᵢ²` term by term.
* `claim2_mean`: the same bound in Core 27's coordinates, through a
  whitening `R` of `P₁₁` (`A = Rᴴ M R`, `T = R A R⁻¹`,
  `Rᴴ (P₁₁ - M) R = I - A`).

Any `λ` bounding all eigenvalues works. `λ* = max aᵢ` is the smallest such
`λ`, and with it this is Claim 2.
-/

open Matrix Finset

namespace Core27

variable {m : Type*} [Fintype m] [DecidableEq m]

omit [DecidableEq m] in
/-- For a symmetric `M` and an eigenvector `u` (`M u = μ u`),
`(M y) · u = μ (y · u)`. -/
lemma dot_mulVec_eigen {M : Matrix m m ℝ} (hM : Mᵀ = M) {u : m → ℝ} {μ : ℝ}
    (hu : M *ᵥ u = μ • u) (y : m → ℝ) : (M *ᵥ y) ⬝ᵥ u = μ * (y ⬝ᵥ u) := by
  rw [dotProduct_comm, Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, hM, hu,
    smul_dotProduct, smul_eq_mul, dotProduct_comm u y]

/-- Parseval in an orthonormal eigenbasis of a symmetric `A`:
`x · y = Σᵢ (x · uᵢ)(y · uᵢ)`. -/
lemma dot_eq_sum_eigen {A : Matrix m m ℝ} (hA : A.IsHermitian) (x y : m → ℝ) :
    x ⬝ᵥ y = ∑ i, (x ⬝ᵥ ⇑(hA.eigenvectorBasis i)) * (y ⬝ᵥ ⇑(hA.eigenvectorBasis i)) := by
  have h := (hA.eigenvectorBasis).sum_inner_mul_inner (WithLp.toLp 2 x) (WithLp.toLp 2 y)
  simp only [EuclideanSpace.inner_eq_star_dotProduct, star_trivial] at h
  rw [dotProduct_comm x y, ← h]
  refine Finset.sum_congr rfl (fun i _ => ?_)
  rw [dotProduct_comm x]

/-- **Claim 2, whitened**: for a symmetric `A` whose eigenvalues satisfy
`0 ≤ aᵢ ≤ λ` and `aᵢ ≤ 1`,
`(Aˡ w)ᵀ (I - A) (Aˡ w) ≤ λ^{2l} · wᵀ (I - A) w`. -/
theorem claim2_contraction {A : Matrix m m ℝ} (hA : A.IsHermitian) {lam : ℝ}
    (hspec : ∀ i, 0 ≤ hA.eigenvalues i ∧ hA.eigenvalues i ≤ lam ∧ hA.eigenvalues i ≤ 1)
    (w : m → ℝ) (l : ℕ) :
    (A ^ l *ᵥ w) ⬝ᵥ ((1 - A) *ᵥ (A ^ l *ᵥ w)) ≤ lam ^ (2 * l) * (w ⬝ᵥ ((1 - A) *ᵥ w)) := by
  have hAT : Aᵀ = A := by
    rw [← conjTranspose_eq_transpose_of_trivial]
    exact hA
  have hev : ∀ i, A *ᵥ ⇑(hA.eigenvectorBasis i)
      = hA.eigenvalues i • ⇑(hA.eigenvectorBasis i) :=
    fun i => hA.mulVec_eigenvectorBasis i
  have hpowT : (A ^ l)ᵀ = A ^ l := by rw [transpose_pow, hAT]
  have hsubT : (1 - A)ᵀ = 1 - A := by rw [transpose_sub, transpose_one, hAT]
  have key1 : ∀ i, (A ^ l *ᵥ w) ⬝ᵥ ⇑(hA.eigenvectorBasis i)
      = hA.eigenvalues i ^ l * (w ⬝ᵥ ⇑(hA.eigenvectorBasis i)) :=
    fun i => dot_mulVec_eigen hpowT (pow_mulVec_eigen (hev i) l) w
  have hsubev : ∀ i, (1 - A) *ᵥ ⇑(hA.eigenvectorBasis i)
      = (1 - hA.eigenvalues i) • ⇑(hA.eigenvectorBasis i) := fun i => by
    rw [Matrix.sub_mulVec, Matrix.one_mulVec, hev i, sub_smul, one_smul]
  have key2 : ∀ (z : m → ℝ) i, ((1 - A) *ᵥ z) ⬝ᵥ ⇑(hA.eigenvectorBasis i)
      = (1 - hA.eigenvalues i) * (z ⬝ᵥ ⇑(hA.eigenvectorBasis i)) :=
    fun z i => dot_mulVec_eigen hsubT (hsubev i) z
  rw [dot_eq_sum_eigen hA (A ^ l *ᵥ w), dot_eq_sum_eigen hA w]
  simp only [key1, key2]
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  obtain ⟨h0, hl, h1⟩ := hspec i
  have hp : hA.eigenvalues i ^ l * hA.eigenvalues i ^ l ≤ lam ^ (2 * l) := by
    rw [← pow_add, ← two_mul]
    exact pow_le_pow_left₀ h0 hl (2 * l)
  have hc : 0 ≤ (1 - hA.eigenvalues i) * (w ⬝ᵥ ⇑(hA.eigenvectorBasis i)) ^ 2 :=
    mul_nonneg (by linarith) (sq_nonneg _)
  nlinarith [mul_le_mul_of_nonneg_right hp hc]

omit [DecidableEq m] in
/-- `(R x) · (S (R x)) = x · ((Rᵀ S R) x)`. -/
lemma quad_conj (R S : Matrix m m ℝ) (y : m → ℝ) :
    (R *ᵥ y) ⬝ᵥ (S *ᵥ (R *ᵥ y)) = y ⬝ᵥ ((Rᵀ * S * R) *ᵥ y) := by
  rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec y Rᵀ,
    Matrix.vecMul_transpose]

/-- `(R A R⁻¹)ˡ = R Aˡ R⁻¹`. -/
lemma conj_pow (R A : Matrix m m ℝ) (hRu : IsUnit R.det) (l : ℕ) :
    (R * A * R⁻¹) ^ l = R * A ^ l * R⁻¹ := by
  induction l with
  | zero => simp [Matrix.mul_nonsing_inv _ hRu]
  | succ l ih =>
    rw [pow_succ, ih, pow_succ]
    simp only [Matrix.mul_assoc]
    rw [← Matrix.mul_assoc R⁻¹ R, Matrix.nonsing_inv_mul _ hRu, Matrix.one_mul]

/-- **Claim 2**, in Core 27's coordinates: with `T = P₁₁⁻¹ M` and
`Σ₁₁⁻¹ = P₁₁ - M`,
`(Tˡ e)ᵀ Σ₁₁⁻¹ (Tˡ e) ≤ λ^{2l} · eᵀ Σ₁₁⁻¹ e`, for any `λ` bounding the
eigenvalues of `A = Rᴴ M R` (`R` a whitening of `P₁₁`). With `λ = λ*` and
`D₀ = eᵀ Σ₁₁⁻¹ e`, this is the bound `(λ*)^{2l} D₀` of Claim 2 and
Theorem 3. -/
theorem claim2_mean {P11 M R : Matrix m m ℝ} (hR : Rᴴ * P11 * R = 1) (hRu : IsUnit R.det)
    (hA : (Rᴴ * M * R).IsHermitian) {lam : ℝ}
    (hspec : ∀ i, 0 ≤ hA.eigenvalues i ∧ hA.eigenvalues i ≤ lam ∧ hA.eigenvalues i ≤ 1)
    (e : m → ℝ) (l : ℕ) :
    ((P11⁻¹ * M) ^ l *ᵥ e) ⬝ᵥ ((P11 - M) *ᵥ ((P11⁻¹ * M) ^ l *ᵥ e))
      ≤ lam ^ (2 * l) * (e ⬝ᵥ ((P11 - M) *ᵥ e)) := by
  have hT : P11⁻¹ * M = R * (Rᴴ * M * R) * R⁻¹ := by
    rw [inv_eq_of_whitening hR hRu]
    simp only [Matrix.mul_assoc, Matrix.mul_nonsing_inv _ hRu, Matrix.mul_one]
  have he : e = R *ᵥ (R⁻¹ *ᵥ e) := by
    rw [Matrix.mulVec_mulVec, Matrix.mul_nonsing_inv _ hRu, Matrix.one_mulVec]
  have hTe : (P11⁻¹ * M) ^ l *ᵥ e = R *ᵥ ((Rᴴ * M * R) ^ l *ᵥ (R⁻¹ *ᵥ e)) := by
    rw [hT, conj_pow R _ hRu, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec]
  have hS1 : Rᵀ * (P11 - M) * R = 1 - Rᴴ * M * R := by
    rw [← conjTranspose_eq_transpose_of_trivial, Matrix.mul_sub, Matrix.sub_mul, hR]
  have hc := claim2_contraction hA hspec (R⁻¹ *ᵥ e) l
  calc ((P11⁻¹ * M) ^ l *ᵥ e) ⬝ᵥ ((P11 - M) *ᵥ ((P11⁻¹ * M) ^ l *ᵥ e))
      = ((Rᴴ * M * R) ^ l *ᵥ (R⁻¹ *ᵥ e))
          ⬝ᵥ ((1 - Rᴴ * M * R) *ᵥ ((Rᴴ * M * R) ^ l *ᵥ (R⁻¹ *ᵥ e))) := by
        rw [hTe, quad_conj, hS1]
    _ ≤ lam ^ (2 * l) * ((R⁻¹ *ᵥ e) ⬝ᵥ ((1 - Rᴴ * M * R) *ᵥ (R⁻¹ *ᵥ e))) := hc
    _ = lam ^ (2 * l) * (e ⬝ᵥ ((P11 - M) *ᵥ e)) := by
        rw [← hS1, ← quad_conj, ← he]

end Core27
