module

public import Core27.GibbsKernel
public import Core27.Theorem2
public import Core27.Contraction
public import StatFoundations.Misc

/-!
# Core 27, Layer 4: Theorem 3

**Theorem 3.** After `l ≥ 1` sweeps from `x₁⁽⁰⁾`,

    ‖Q^{(l)}_{X₁}(x₁⁽⁰⁾, ·), N(μ₁, Σ₁₁)‖_TV ≤ Σᵢ dᵢ⁽ˡ⁾ + erf₁(½ (λ*)ˡ √D₀ / √2),

with `rᵢ⁽ˡ⁾ = (1 − aᵢ₋₁^{2l}) / (1 − aᵢ^{2l})`, `a₀ = 0`, where `a₁ ≤ … ≤ aₙ` are
the eigenvalues of `A = P₁₁^{-1/2} P₁₂ P₂₂⁻¹ P₂₁ P₁₁^{-1/2}` and
`D₀ = (x₁⁽⁰⁾ − μ₁)ᵀ Σ₁₁⁻¹ (x₁⁽⁰⁾ − μ₁)`.

## Route (`PLAN.md` §2c, 4.5a and 4.5)

* The law after `l` sweeps is `N(μ₁ + Tˡ(x₀ − μ₁), S_l)` (`remark7`).
* With `R` a whitening of `P₁₁` (`Rᴴ P₁₁ R = I`, standing in for `P₁₁^{-1/2}`)
  and `Uᴴ A U = diag(a)` for `A = Rᴴ M R`, the matrix
  `W = diag(√(1 − aⱼ)) Uᴴ R⁻¹` satisfies `W Σ₁₁ Wᴴ = I` (`Σ₁₁ = (P₁₁ − M)⁻¹`) and
  `W S_l Wᴴ = diag(1 − aⱼ^{2l})`. This is Claim 3 with an explicit
  diagonalizing matrix.
* `theorem2` with `kⱼ = 1/(1 − aⱼ^{2l})` (monotone because `a` is sorted)
  gives the variance terms with Core 27's `rᵢ⁽ˡ⁾`; `claim2_mean` bounds the
  mean term by `(λ*)ˡ √D₀`.

Here `U`, `a` (sorted ascending, in `[0, 1)`) and the spectral bound `λ` are
hypotheses, as `W` and `k` are in `theorem2`; a `_core` version constructing
them is planned. `M` is any positive semidefinite matrix with `P₁₁ − M ≻ 0`
(Core 27: `M = P₁₂ P₂₂⁻¹ P₂₁`, and `P₁₁ − M = Σ₁₁⁻¹` by Remark 12). No cited
assumption.
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Matrix WithLp Finset
open StatFoundations

namespace Core27

/-- Core 27's convention for the eigenvalues: `ã₀ = 0` and `ã_{i+1} = aᵢ`. -/
noncomputable def chainA {n : ℕ} (a : Fin n → ℝ) : ℕ → ℝ
  | 0 => 0
  | i + 1 => if h : i < n then a ⟨i, h⟩ else 0

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- Conjugating a power by an orthogonal matrix: `Uᴴ Aⁱ U = (Uᴴ A U)ⁱ`. -/
lemma conj_pow_orth {U : Matrix ι ι ℝ} (hU1 : Uᴴ * U = 1) (hU2 : U * Uᴴ = 1)
    (A : Matrix ι ι ℝ) (i : ℕ) : Uᴴ * A ^ i * U = (Uᴴ * A * U) ^ i := by
  induction i with
  | zero => rw [pow_zero, pow_zero, Matrix.mul_one, hU1]
  | succ i ih =>
    rw [pow_succ, pow_succ, ← ih]
    simp only [Matrix.mul_assoc]
    rw [← Matrix.mul_assoc U Uᴴ, hU2, Matrix.one_mul]

/-- **Theorem 3.** Let `P₁₁ ≻ 0`, `M ⪰ 0` with `P₁₁ − M ≻ 0`, let `R` be a
whitening of `P₁₁`, and let `Uᴴ (Rᴴ M R) U = diag(a)` with `U` orthogonal and
`0 ≤ a₁ ≤ … ≤ aₙ < 1`; let `λ ≥ 0` bound the eigenvalues of `Rᴴ M R`. Then for
`l ≥ 1`, the law of x₁ after `l` sweeps from `x₀` satisfies
`TV(·, N(μ₁, (P₁₁ − M)⁻¹)) ≤ Σ_{i<n} dTerm (n − i) rᵢ⁽ˡ⁾ + erf₁(½ λˡ √D₀ / √2)`,
`rᵢ⁽ˡ⁾ = (1 − ãᵢ^{2l}) / (1 − ã_{i+1}^{2l})` (`chainA`). -/
theorem theorem3 {n : ℕ} (μ₁ x₀ : EuclideanSpace ℝ (Fin n))
    {P11 M : Matrix (Fin n) (Fin n) ℝ} (hP11 : P11.PosDef) (hM : M.PosSemidef)
    (hS : (P11 - M).PosDef) {R : Matrix (Fin n) (Fin n) ℝ} (hR : Rᴴ * P11 * R = 1)
    (hRu : IsUnit R.det) {U : Matrix (Fin n) (Fin n) ℝ} {a : Fin n → ℝ}
    (hU1 : Uᴴ * U = 1) (hU2 : U * Uᴴ = 1) (hUA : Uᴴ * (Rᴴ * M * R) * U = diagonal a)
    (ha0 : ∀ j, 0 ≤ a j) (ha1 : ∀ j, a j < 1) (hmono : Monotone a)
    (hA : (Rᴴ * M * R).IsHermitian) {lam : ℝ} (hlam0 : 0 ≤ lam)
    (hspec : ∀ i, 0 ≤ hA.eigenvalues i ∧ hA.eigenvalues i ≤ lam ∧ hA.eigenvalues i ≤ 1)
    {l : ℕ} (hl : 1 ≤ l) :
    tv (lawX1 μ₁ P11 M x₀ l) (multivariateGaussian μ₁ (P11 - M)⁻¹)
      ≤ (∑ i ∈ range n, dTerm (n - i)
            ((1 - chainA a i ^ (2 * l)) / (1 - chainA a (i + 1) ^ (2 * l))))
        + erfN 1 (1 / 2 * lam ^ l * √(ofLp (x₀ - μ₁) ⬝ᵥ (P11 - M) *ᵥ ofLp (x₀ - μ₁)) / √2) := by
  have hW : (P11⁻¹).PosSemidef := hP11.inv.posSemidef
  have hSl : (covSeq P11⁻¹ M l).PosSemidef := covSeq_posSemidef hW hM l
  have hSig : ((P11 - M)⁻¹).PosSemidef := hS.inv.posSemidef
  have hRR : R * R⁻¹ = 1 := Matrix.mul_nonsing_inv _ hRu
  have hRiR : R⁻¹ * R = 1 := Matrix.nonsing_inv_mul _ hRu
  have hRh : Rᴴ * (R⁻¹)ᴴ = 1 := by rw [← conjTranspose_mul, hRiR, conjTranspose_one]
  have hRh' : (R⁻¹)ᴴ * Rᴴ = 1 := by rw [← conjTranspose_mul, hRR, conjTranspose_one]
  have hd : ∀ j, 0 < 1 - a j := fun j => by linarith [ha1 j]
  -- the diagonalizing matrix `W = D Uᴴ R⁻¹` and its left inverse `V = R U D⁻¹`
  set D : Matrix (Fin n) (Fin n) ℝ := diagonal fun j => √(1 - a j) with hD
  set Di : Matrix (Fin n) (Fin n) ℝ := diagonal fun j => (√(1 - a j))⁻¹ with hDi
  have hDiD : Di * D = 1 := by
    rw [hD, hDi, diagonal_mul_diagonal, ← diagonal_one]
    congr 1
    funext j
    exact inv_mul_cancel₀ (Real.sqrt_pos.2 (hd j)).ne'
  have hDD : D * D = diagonal fun j => 1 - a j := by
    rw [hD, diagonal_mul_diagonal]
    congr 1
    funext j
    exact Real.mul_self_sqrt (hd j).le
  have hDh : Dᴴ = D := by
    rw [hD, diagonal_conjTranspose]
    congr 1
  set W : Matrix (Fin n) (Fin n) ℝ := D * Uᴴ * R⁻¹ with hWdef
  set V : Matrix (Fin n) (Fin n) ℝ := R * U * Di with hVdef
  have hVW : V * W = 1 := by
    calc R * U * Di * (D * Uᴴ * R⁻¹) = R * U * (Di * D) * Uᴴ * R⁻¹ := by
          simp only [Matrix.mul_assoc]
      _ = R * (U * Uᴴ) * R⁻¹ := by
          rw [hDiD, Matrix.mul_one]
          simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hU2, Matrix.mul_one, hRR]
  have hWV : W * V = 1 := mul_eq_one_comm.1 hVW
  have hWh : Wᴴ = (R⁻¹)ᴴ * U * D := by
    rw [hWdef, conjTranspose_mul, conjTranspose_mul, conjTranspose_conjTranspose, hDh,
      Matrix.mul_assoc]
  -- `W S_l Wᴴ = diag(1 − aⱼ^{2l})` (Claim 3)
  have hconj : ∀ i, Uᴴ * (Rᴴ * M * R) ^ i * U = diagonal fun j => a j ^ i := by
    intro i
    rw [conj_pow_orth hU1 hU2, hUA, diagonal_pow]
    rfl
  have hmid : Uᴴ * (∑ i ∈ range (2 * l), (Rᴴ * M * R) ^ i) * U
      = diagonal fun j => ∑ i ∈ range (2 * l), a j ^ i := by
    rw [Finset.mul_sum, Finset.sum_mul]
    simp only [hconj]
    have h := map_sum (diagonalAddMonoidHom (Fin n) ℝ) (fun i j => a j ^ i) (range (2 * l))
    simp only [diagonalAddMonoidHom_apply] at h
    rw [← h]
    congr 1
    funext j
    rw [Finset.sum_apply]
  have hWS : W * covSeq P11⁻¹ M l * Wᴴ = diagonal fun j => 1 - a j ^ (2 * l) := by
    rw [inv_eq_of_whitening hR hRu, covSeq_eq, hWh, hWdef]
    calc D * Uᴴ * R⁻¹ * (R * (∑ i ∈ range (2 * l), (Rᴴ * M * R) ^ i) * Rᴴ) * ((R⁻¹)ᴴ * U * D)
        = D * Uᴴ * (R⁻¹ * R) * (∑ i ∈ range (2 * l), (Rᴴ * M * R) ^ i) * (Rᴴ * (R⁻¹)ᴴ)
            * U * D := by simp only [Matrix.mul_assoc]
      _ = D * (Uᴴ * (∑ i ∈ range (2 * l), (Rᴴ * M * R) ^ i) * U) * D := by
          rw [hRiR, hRh, Matrix.mul_one, Matrix.mul_one]
          simp only [Matrix.mul_assoc]
      _ = diagonal fun j => 1 - a j ^ (2 * l) := by
          rw [hmid, hD, diagonal_mul_diagonal, diagonal_mul_diagonal]
          congr 1
          funext j
          have h1 := Real.mul_self_sqrt (hd j).le
          have h2 := geom_sum_mul (a j) (2 * l)
          calc √(1 - a j) * (∑ i ∈ range (2 * l), a j ^ i) * √(1 - a j)
              = (√(1 - a j) * √(1 - a j)) * ∑ i ∈ range (2 * l), a j ^ i := by ring
            _ = 1 - a j ^ (2 * l) := by
                rw [h1]
                linear_combination (-1 : ℝ) * h2
  -- `W Σ₁₁ Wᴴ = I`, from `Wᴴ W = P₁₁ − M`
  have hUdU : U * diagonal a * Uᴴ = Rᴴ * M * R := by
    rw [← hUA]
    simp only [Matrix.mul_assoc]
    rw [hU2, Matrix.mul_one, ← Matrix.mul_assoc U Uᴴ, hU2, Matrix.one_mul]
  have hdiag1 : (diagonal fun j => 1 - a j) = 1 - diagonal a := by
    rw [← diagonal_one, ← diagonal_sub]
  have hmidW : U * (D * D) * Uᴴ = 1 - Rᴴ * M * R := by
    rw [hDD, hdiag1, Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one, hU2, hUdU]
  have hP : (R⁻¹)ᴴ * R⁻¹ = P11 := by
    calc (R⁻¹)ᴴ * R⁻¹ = (R⁻¹)ᴴ * (Rᴴ * P11 * R) * R⁻¹ := by rw [hR, Matrix.mul_one]
      _ = ((R⁻¹)ᴴ * Rᴴ) * P11 * (R * R⁻¹) := by simp only [Matrix.mul_assoc]
      _ = P11 := by rw [hRh', hRR, Matrix.one_mul, Matrix.mul_one]
  have hWW : Wᴴ * W = P11 - M := by
    calc Wᴴ * W = (R⁻¹)ᴴ * (U * (D * D) * Uᴴ) * R⁻¹ := by
          rw [hWh, hWdef]
          simp only [Matrix.mul_assoc]
      _ = (R⁻¹)ᴴ * (1 - Rᴴ * M * R) * R⁻¹ := by rw [hmidW]
      _ = (R⁻¹)ᴴ * R⁻¹ - (R⁻¹)ᴴ * Rᴴ * M * (R * R⁻¹) := by
          rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one]
          simp only [Matrix.mul_assoc]
      _ = P11 - M := by rw [hP, hRh', hRR, Matrix.one_mul, Matrix.mul_one]
  have hSigEq : (P11 - M)⁻¹ = V * Vᴴ := by
    rw [← hWW]
    apply Matrix.inv_eq_left_inv
    calc V * Vᴴ * (Wᴴ * W) = V * (W * V)ᴴ * W := by
          rw [conjTranspose_mul W V]
          simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hWV, conjTranspose_one, Matrix.mul_one, hVW]
  have hWSig : W * (P11 - M)⁻¹ * Wᴴ = 1 := by
    rw [hSigEq]
    calc W * (V * Vᴴ) * Wᴴ = (W * V) * (W * V)ᴴ := by
          rw [conjTranspose_mul W V]
          simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hWV, conjTranspose_one, Matrix.mul_one]
  -- `kⱼ = 1/(1 − aⱼ^{2l})`, extended to `ℕ` with `k 0 = 1` by a running maximum
  have hpow : ∀ j, 0 < 1 - a j ^ (2 * l) := fun j => by
    have := pow_lt_one₀ (ha0 j) (ha1 j) (show 2 * l ≠ 0 by omega)
    linarith
  set g : ℕ → ℝ := fun i => if h : i < n then (1 - a ⟨i, h⟩ ^ (2 * l))⁻¹ else 1 with hg
  have hg1 : ∀ i < n, 1 ≤ g i := by
    intro i hi
    simp only [hg, dite_eq_left hi]
    rw [one_le_inv₀ (hpow _)]
    have := pow_nonneg (ha0 ⟨i, hi⟩) (2 * l)
    linarith
  have hgmono : ∀ i j, i ≤ j → j < n → g i ≤ g j := by
    intro i j hij hj
    simp only [hg, dite_eq_left hj, dite_eq_left (lt_of_le_of_lt hij hj)]
    rw [inv_le_inv₀ (hpow _) (hpow _)]
    have hij' : (⟨i, lt_of_le_of_lt hij hj⟩ : Fin n) ≤ ⟨j, hj⟩ := Fin.mk_le_mk.2 hij
    have := pow_le_pow_left₀ (ha0 ⟨i, lt_of_le_of_lt hij hj⟩) (hmono hij') (2 * l)
    linarith
  set k := runMax g with hk
  have hkj : ∀ j : Fin n, k ((j : ℕ) + 1) = (1 - a j ^ (2 * l))⁻¹ := by
    intro j
    rw [hk, runMax_eq g n hg1 hgmono j j.2]
    simp only [hg, dite_eq_left j.2, Fin.eta]
  have hW₁ : W * covSeq P11⁻¹ M l * Wᴴ = diagonal fun j : Fin n => (k ((j : ℕ) + 1))⁻¹ := by
    rw [hWS]
    congr 1
    funext j
    rw [hkj j, inv_inv]
  -- Theorem 2 for the law after `l` sweeps
  have hT2 := theorem2 (μ₁ + toEuclideanCLM (𝕜 := ℝ) ((P11⁻¹ * M) ^ l) (x₀ - μ₁)) μ₁
    hSl hSig hVW hWSig hW₁ (show k 0 = 1 from rfl) (runMax_mono g)
  rw [remark7 μ₁ x₀ hP11 hM l]
  -- the variance terms in Core 27's form
  have hsum : ∑ i ∈ range n, dTerm (n - i) (k (i + 1) / k i)
      = ∑ i ∈ range n, dTerm (n - i)
          ((1 - chainA a i ^ (2 * l)) / (1 - chainA a (i + 1) ^ (2 * l))) := by
    refine Finset.sum_congr rfl fun i hi => ?_
    have hi' := Finset.mem_range.1 hi
    have hk1 : k (i + 1) = (1 - chainA a (i + 1) ^ (2 * l))⁻¹ := by
      have h := hkj ⟨i, hi'⟩
      rw [h]
      simp only [chainA, dite_eq_left hi']
    have hk0 : k i = (1 - chainA a i ^ (2 * l))⁻¹ := by
      cases i with
      | zero =>
        rw [show k 0 = 1 from rfl, show chainA a 0 = 0 from rfl,
          zero_pow (show 2 * l ≠ 0 by omega), sub_zero, inv_one]
      | succ j =>
        have hj : j < n := by omega
        have h := hkj ⟨j, hj⟩
          rw [h]
        simp only [chainA, dite_eq_left hj]
    rw [hk1, hk0, inv_div_inv]
  -- the mean term: `claim2_mean`, then `erf₁` is increasing
  have hdet : IsUnit (P11 - M).det := hS.det_pos.ne'.isUnit
  have hneg : μ₁ - (μ₁ + toEuclideanCLM (𝕜 := ℝ) ((P11⁻¹ * M) ^ l) (x₀ - μ₁))
      = -(toEuclideanCLM (𝕜 := ℝ) ((P11⁻¹ * M) ^ l) (x₀ - μ₁)) := by abel
  have hq : ofLp (μ₁ - (μ₁ + toEuclideanCLM (𝕜 := ℝ) ((P11⁻¹ * M) ^ l) (x₀ - μ₁)))
        ⬝ᵥ ((P11 - M)⁻¹)⁻¹ *ᵥ ofLp (μ₁ - (μ₁ + toEuclideanCLM (𝕜 := ℝ) ((P11⁻¹ * M) ^ l) (x₀ - μ₁)))
      ≤ lam ^ (2 * l) * (ofLp (x₀ - μ₁) ⬝ᵥ (P11 - M) *ᵥ ofLp (x₀ - μ₁)) := by
    rw [hneg, ofLp_neg, ofLp_toEuclideanCLM, Matrix.nonsing_inv_nonsing_inv _ hdet,
      neg_dotProduct, mulVec_neg, dotProduct_neg, neg_neg]
    exact claim2_mean hR hRu hA hspec (ofLp (x₀ - μ₁)) l
  have hsq : √(ofLp (μ₁ - (μ₁ + toEuclideanCLM (𝕜 := ℝ) ((P11⁻¹ * M) ^ l) (x₀ - μ₁)))
        ⬝ᵥ ((P11 - M)⁻¹)⁻¹ *ᵥ ofLp (μ₁ - (μ₁ + toEuclideanCLM (𝕜 := ℝ) ((P11⁻¹ * M) ^ l) (x₀ - μ₁))))
      ≤ lam ^ l * √(ofLp (x₀ - μ₁) ⬝ᵥ (P11 - M) *ᵥ ofLp (x₀ - μ₁)) := by
    calc _ ≤ √(lam ^ (2 * l) * (ofLp (x₀ - μ₁) ⬝ᵥ (P11 - M) *ᵥ ofLp (x₀ - μ₁))) :=
          Real.sqrt_le_sqrt hq
      _ = lam ^ l * √(ofLp (x₀ - μ₁) ⬝ᵥ (P11 - M) *ᵥ ofLp (x₀ - μ₁)) := by
          rw [Real.sqrt_mul (pow_nonneg hlam0 _), show lam ^ (2 * l) = (lam ^ l) ^ 2 by ring,
            Real.sqrt_sq (pow_nonneg hlam0 l)]
  have herf : erfN 1 (√(ofLp (μ₁ - (μ₁ + toEuclideanCLM (𝕜 := ℝ) ((P11⁻¹ * M) ^ l) (x₀ - μ₁)))
        ⬝ᵥ ((P11 - M)⁻¹)⁻¹ *ᵥ ofLp (μ₁ - (μ₁ + toEuclideanCLM (𝕜 := ℝ) ((P11⁻¹ * M) ^ l)
          (x₀ - μ₁)))) / 2 / √2)
      ≤ erfN 1 (1 / 2 * lam ^ l * √(ofLp (x₀ - μ₁) ⬝ᵥ (P11 - M) *ᵥ ofLp (x₀ - μ₁)) / √2) := by
    apply erfN_mono le_rfl (by positivity)
    calc _ ≤ lam ^ l * √(ofLp (x₀ - μ₁) ⬝ᵥ (P11 - M) *ᵥ ofLp (x₀ - μ₁)) / 2 / √2 := by
          gcongr
      _ = _ := by ring
  rw [← hsum]
  exact hT2.trans (add_le_add le_rfl herf)

end Core27
