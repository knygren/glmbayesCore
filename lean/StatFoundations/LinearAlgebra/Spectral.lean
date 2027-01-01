module

public import Mathlib

/-!
# Eigenvectors, eigenbases and conjugation

Moved from `Core27/VarianceAlgebra.lean` and `Core27/Contraction.lean`
(31 Dec 2026).

* `pow_mulVec_eigen`: `Aᵏ v = aᵏ v` for an eigenvector `v`;
* `dot_mulVec_eigen`: `(M y) · u = μ (y · u)` for symmetric `M`, `M u = μ u`;
* `dot_eq_sum_eigen`: Parseval in an orthonormal eigenbasis;
* `quad_conj`: `(R y) · (S (R y)) = y · ((Rᵀ S R) y)`;
* `conj_pow`: `(R A R⁻¹)ˡ = R Aˡ R⁻¹`.
-/

@[expose] public section

open Matrix Finset

namespace StatFoundations

variable {m : Type*} [Fintype m] [DecidableEq m]

/-- `Aᵏ v = aᵏ v` for an eigenvector `v` of `A`. -/
lemma pow_mulVec_eigen {A : Matrix m m ℝ} {a : ℝ} {v : m → ℝ} (hv : A *ᵥ v = a • v) (k : ℕ) :
    (A ^ k) *ᵥ v = a ^ k • v := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ', ← Matrix.mulVec_mulVec, ih, Matrix.mulVec_smul, hv, smul_smul, pow_succ]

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

end StatFoundations
