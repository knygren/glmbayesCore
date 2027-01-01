import Core27.Lemma2
import Core27.Theorem2

/-!
# Core 27, Layer 3: simultaneous diagonalization for Lemma 2 (F8)

`lemma2` and `theorem2` take a `W` and `k` as hypotheses. Here they are
constructed from `Σ₁, Σ₂ ≻ 0` with `Σ₁⁻¹ − Σ₂⁻¹ ⪰ 0`, giving Lemma 2 and
Theorem 2 in Core 27's own terms (`lemma2_core`, `theorem2_core`).

## Construction (`lemma2_eigen`)

1. **Whitening `Σ₂`** (`exists_whitening`): with `Σ₂ = U₂ diag(μ) U₂ᴴ`
   (Mathlib's spectral theorem, F8), `R = diag(μ^{-1/2}) U₂ᴴ` has
   `R Σ₂ Rᴴ = I` and left inverse `U₂ diag(μ^{1/2})`.
2. **Diagonalizing `R Σ₁ Rᴴ`** (`exists_simultaneous_diag`): with
   `R Σ₁ Rᴴ = U diag(λ) Uᴴ`, `W = Uᴴ R` gives `W Σ₂ Wᴴ = I` and
   `W Σ₁ Wᴴ = diag(λ)`.
3. **`0 < λⱼ ≤ 1`**: `λ > 0` because `Σ₁ ≻ 0` and `W` is invertible;
   `λ ≤ 1` because `Vᴴ(Σ₁⁻¹ − Σ₂⁻¹)V = diag(1/λ) − I ⪰ 0` (`simul_le_one`).
4. **Sorting**: permute the rows of `W` (Mathlib's `Tuple.sort`) so that
   `kⱼ = 1/λ_{σ(j)}` is ascending, and extend `k` to `ℕ` with `k 0 = 1` by
   a running maximum, which is monotone and equals `kⱼ` on `1..n`.
5. **Identifying `k`**: `(Σ₁⁻¹ Σ₂).charpoly = ∏ⱼ (X − kⱼ)`
   (`simul_charpoly`), so the `kⱼ` are the eigenvalues of `Σ₁⁻¹Σ₂`, which is
   similar to Core 27's `Σ₂^{1/2} Σ₁⁻¹ Σ₂^{1/2}`.

Every result is proved; nothing is assumed (F8 is Mathlib's spectral
theorem). `lemma2_core` and `theorem2_core` still use F7 through Lemma 2.
-/

open Real MeasureTheory ProbabilityTheory Matrix WithLp Polynomial

open StatFoundations

namespace Core27

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-! ### Diagonal helpers -/

lemma diag_sqrt_mul_inv (μ : ι → ℝ) (hμ : ∀ i, 0 < μ i) :
    diagonal (fun i => √(μ i)) * diagonal (fun i => (√(μ i))⁻¹) = 1 := by
  rw [diagonal_mul_diagonal, ← diagonal_one]
  congr 1
  funext i
  exact mul_inv_cancel₀ (Real.sqrt_pos.2 (hμ i)).ne'

lemma diag_inv_sqrt_mul (μ : ι → ℝ) (hμ : ∀ i, 0 < μ i) :
    diagonal (fun i => (√(μ i))⁻¹) * diagonal μ * diagonal (fun i => (√(μ i))⁻¹) = 1 := by
  rw [diagonal_mul_diagonal, diagonal_mul_diagonal, ← diagonal_one]
  congr 1
  funext i
  show (√(μ i))⁻¹ * μ i * (√(μ i))⁻¹ = 1
  rw [mul_comm ((√(μ i))⁻¹) (μ i), mul_assoc, ← mul_inv, Real.mul_self_sqrt (hμ i).le,
    mul_inv_cancel₀ (hμ i).ne']

lemma diag_inv_mul (d : ι → ℝ) (hd : ∀ i, d i ≠ 0) :
    diagonal (fun i => (d i)⁻¹) * diagonal d = 1 := by
  rw [diagonal_mul_diagonal, ← diagonal_one]
  congr 1
  funext i
  exact inv_mul_cancel₀ (hd i)

/-! ### Steps 1–2: whitening and simultaneous diagonalization -/

/-- **Spectral theorem (F8), real form.** A symmetric `A` has an orthogonal
`U` with `Uᴴ A U = diag(eigenvalues)`. -/
theorem herm_diag {A : Matrix ι ι ℝ} (hA : A.IsHermitian) :
    ∃ U : Matrix ι ι ℝ, Uᴴ * U = 1 ∧ U * Uᴴ = 1 ∧ Uᴴ * A * U = diagonal hA.eigenvalues := by
  refine ⟨(hA.eigenvectorUnitary : Matrix ι ι ℝ), ?_, ?_, ?_⟩
  · rw [← star_eq_conjTranspose]
    exact Unitary.coe_star_mul_self _
  · rw [← star_eq_conjTranspose]
    exact Unitary.coe_mul_star_self _
  · have h := hA.conjStarAlgAut_star_eigenvectorUnitary
    rw [Unitary.conjStarAlgAut_star_apply] at h
    rw [← star_eq_conjTranspose, h]
    congr 1

/-- **Step 1: whitening.** For `S ≻ 0` there are `R`, `Ri` with `Ri R = 1`
and `R S Rᴴ = 1`. -/
theorem exists_whitening {S : Matrix ι ι ℝ} (hS : S.PosDef) :
    ∃ R Ri : Matrix ι ι ℝ, Ri * R = 1 ∧ R * S * Rᴴ = 1 := by
  obtain ⟨U, hUa, hUb, hUc⟩ := herm_diag hS.1
  have hpos := hS.eigenvalues_pos
  generalize hS.1.eigenvalues = μ at hUc hpos
  refine ⟨diagonal (fun i => (√(μ i))⁻¹) * Uᴴ, U * diagonal (fun i => √(μ i)), ?_, ?_⟩
  · calc U * diagonal (fun i => √(μ i)) * (diagonal (fun i => (√(μ i))⁻¹) * Uᴴ)
        = U * (diagonal (fun i => √(μ i)) * diagonal (fun i => (√(μ i))⁻¹)) * Uᴴ := by
          simp only [Matrix.mul_assoc]
      _ = 1 := by rw [diag_sqrt_mul_inv μ hpos, Matrix.mul_one, hUb]
  · calc diagonal (fun i => (√(μ i))⁻¹) * Uᴴ * S * (diagonal (fun i => (√(μ i))⁻¹) * Uᴴ)ᴴ
        = diagonal (fun i => (√(μ i))⁻¹) * (Uᴴ * S * U) * diagonal (fun i => (√(μ i))⁻¹) := by
          rw [conjTranspose_mul, conjTranspose_conjTranspose, diagonal_conjTranspose,
            star_trivial]
          simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hUc, diag_inv_sqrt_mul μ hpos]

/-- **Step 2: simultaneous diagonalization.** For `S₁ ⪰ 0`, `S₂ ≻ 0` there
are `W`, `V`, `λ` with `V W = 1`, `W S₂ Wᴴ = 1`, `W S₁ Wᴴ = diag(λ)`. -/
theorem exists_simultaneous_diag {S₁ S₂ : Matrix ι ι ℝ} (h₁ : S₁.PosSemidef) (h₂ : S₂.PosDef) :
    ∃ (W V : Matrix ι ι ℝ) (lam : ι → ℝ),
      V * W = 1 ∧ W * S₂ * Wᴴ = 1 ∧ W * S₁ * Wᴴ = diagonal lam := by
  obtain ⟨R, Ri, hRi, hR⟩ := exists_whitening h₂
  have hM := (h₁.mul_mul_conjTranspose_same R).isHermitian
  obtain ⟨U, hUa, hUb, hUc⟩ := herm_diag hM
  refine ⟨Uᴴ * R, Ri * U, hM.eigenvalues, ?_, ?_, ?_⟩
  · calc Ri * U * (Uᴴ * R) = Ri * (U * Uᴴ) * R := by simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hUb, Matrix.mul_one, hRi]
  · calc Uᴴ * R * S₂ * (Uᴴ * R)ᴴ = Uᴴ * (R * S₂ * Rᴴ) * U := by
          rw [conjTranspose_mul, conjTranspose_conjTranspose]
          simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hR, Matrix.mul_one, hUa]
  · calc Uᴴ * R * S₁ * (Uᴴ * R)ᴴ = Uᴴ * (R * S₁ * Rᴴ) * U := by
          rw [conjTranspose_mul, conjTranspose_conjTranspose]
          simp only [Matrix.mul_assoc]
      _ = diagonal hM.eigenvalues := hUc

/-! ### Consequences of a simultaneous diagonalization -/

section Simul

variable {S₁ S₂ W V : Matrix ι ι ℝ} {d : ι → ℝ}

lemma simul_S2 (hVW : V * W = 1) (hW2 : W * S₂ * Wᴴ = 1) : S₂ = V * Vᴴ := by
  calc S₂ = (V * W) * S₂ * (V * W)ᴴ := by
        rw [hVW, conjTranspose_one, Matrix.one_mul, Matrix.mul_one]
    _ = V * (W * S₂ * Wᴴ) * Vᴴ := by
        rw [conjTranspose_mul]
        simp only [Matrix.mul_assoc]
    _ = V * Vᴴ := by rw [hW2, Matrix.mul_one]

lemma simul_S1 (hVW : V * W = 1) (hW1 : W * S₁ * Wᴴ = diagonal d) :
    S₁ = V * diagonal d * Vᴴ := by
  calc S₁ = (V * W) * S₁ * (V * W)ᴴ := by
        rw [hVW, conjTranspose_one, Matrix.one_mul, Matrix.mul_one]
    _ = V * (W * S₁ * Wᴴ) * Vᴴ := by
        rw [conjTranspose_mul]
        simp only [Matrix.mul_assoc]
    _ = V * diagonal d * Vᴴ := by rw [hW1]

lemma simul_S2inv (hVW : V * W = 1) (hW2 : W * S₂ * Wᴴ = 1) : S₂⁻¹ = Wᴴ * W := by
  have hWV : W * V = 1 := mul_eq_one_comm.1 hVW
  apply Matrix.inv_eq_left_inv
  rw [simul_S2 hVW hW2, Matrix.mul_assoc, ← Matrix.mul_assoc W, hWV, Matrix.one_mul,
    ← conjTranspose_mul, hVW, conjTranspose_one]

lemma simul_S1inv (hVW : V * W = 1) (hW1 : W * S₁ * Wᴴ = diagonal d) (hd : ∀ j, d j ≠ 0) :
    S₁⁻¹ = Wᴴ * diagonal (fun j => (d j)⁻¹) * W := by
  have hWV : W * V = 1 := mul_eq_one_comm.1 hVW
  apply Matrix.inv_eq_left_inv
  rw [simul_S1 hVW hW1]
  calc Wᴴ * diagonal (fun j => (d j)⁻¹) * W * (V * diagonal d * Vᴴ)
      = Wᴴ * diagonal (fun j => (d j)⁻¹) * (W * V) * diagonal d * Vᴴ := by
        simp only [Matrix.mul_assoc]
    _ = Wᴴ * (diagonal (fun j => (d j)⁻¹) * diagonal d) * Vᴴ := by
        rw [hWV, Matrix.mul_one]
        simp only [Matrix.mul_assoc]
    _ = 1 := by
        rw [diag_inv_mul d hd, Matrix.mul_one, ← conjTranspose_mul, hVW, conjTranspose_one]

/-- **Step 3, `λ ≤ 1`.** If `Σ₁⁻¹ − Σ₂⁻¹ ⪰ 0`, every `dⱼ ≤ 1`. -/
lemma simul_le_one (hVW : V * W = 1) (hW2 : W * S₂ * Wᴴ = 1) (hW1 : W * S₁ * Wᴴ = diagonal d)
    (hd : ∀ j, 0 < d j) (hle : (S₁⁻¹ - S₂⁻¹).PosSemidef) (j : ι) : d j ≤ 1 := by
  have hWV : W * V = 1 := mul_eq_one_comm.1 hVW
  have hc := hle.conjTranspose_mul_mul_same V
  have e1 : Vᴴ * (Wᴴ * diagonal (fun j => (d j)⁻¹) * W) * V = diagonal (fun j => (d j)⁻¹) := by
    calc Vᴴ * (Wᴴ * diagonal (fun j => (d j)⁻¹) * W) * V
        = (W * V)ᴴ * diagonal (fun j => (d j)⁻¹) * (W * V) := by
          rw [conjTranspose_mul]
          simp only [Matrix.mul_assoc]
      _ = diagonal (fun j => (d j)⁻¹) := by
          rw [hWV, conjTranspose_one, Matrix.one_mul, Matrix.mul_one]
  have e2 : Vᴴ * (Wᴴ * W) * V = 1 := by
    calc Vᴴ * (Wᴴ * W) * V = (W * V)ᴴ * (W * V) := by
          rw [conjTranspose_mul]
          simp only [Matrix.mul_assoc]
      _ = 1 := by rw [hWV, conjTranspose_one, Matrix.one_mul]
  rw [simul_S1inv hVW hW1 fun j => (hd j).ne', simul_S2inv hVW hW2, Matrix.mul_sub,
    Matrix.sub_mul, e1, e2, ← diagonal_one, diagonal_sub, posSemidef_diagonal_iff] at hc
  have := hc j
  simp only [sub_nonneg] at this
  exact (one_le_inv₀ (hd j)).1 this

/-- **Step 5: the `1/dⱼ` are the eigenvalues of `Σ₁⁻¹Σ₂`.** -/
lemma simul_charpoly (hVW : V * W = 1) (hW2 : W * S₂ * Wᴴ = 1)
    (hW1 : W * S₁ * Wᴴ = diagonal d) (hd : ∀ j, d j ≠ 0) :
    (S₁⁻¹ * S₂).charpoly = ∏ j, (X - C ((d j)⁻¹)) := by
  have hWV : W * V = 1 := mul_eq_one_comm.1 hVW
  rw [simul_S1inv hVW hW1 hd, simul_S2 hVW hW2]
  have e : Wᴴ * diagonal (fun j => (d j)⁻¹) * W * (V * Vᴴ)
      = Wᴴ * (diagonal (fun j => (d j)⁻¹) * Vᴴ) := by
    calc Wᴴ * diagonal (fun j => (d j)⁻¹) * W * (V * Vᴴ)
        = Wᴴ * diagonal (fun j => (d j)⁻¹) * (W * V) * Vᴴ := by simp only [Matrix.mul_assoc]
      _ = Wᴴ * (diagonal (fun j => (d j)⁻¹) * Vᴴ) := by
          rw [hWV, Matrix.mul_one, Matrix.mul_assoc]
  rw [e, charpoly_mul_comm, Matrix.mul_assoc, ← conjTranspose_mul, hWV, conjTranspose_one,
    Matrix.mul_one, charpoly_diagonal]

end Simul

/-! ### Step 4: sorting -/

omit [DecidableEq ι] in
lemma submatrix_conj (W S : Matrix ι ι ℝ) (σ : Equiv.Perm ι) :
    W.submatrix σ id * S * (W.submatrix σ id)ᴴ = (W * S * Wᴴ).submatrix σ σ := by
  rw [submatrix_mul (W * S) Wᴴ σ id σ Function.bijective_id,
    submatrix_mul W S σ id id Function.bijective_id, submatrix_id_id, conjTranspose_submatrix]

lemma submatrix_left_inv {W V : Matrix ι ι ℝ} (hVW : V * W = 1) (σ : Equiv.Perm ι) :
    V.submatrix id σ * W.submatrix σ id = 1 := by
  rw [← submatrix_mul V W id σ id σ.bijective, hVW, submatrix_id_id]

/-- The running maximum `k 0 = 1`, `k (i+1) = max (k i) (a i)`. -/
noncomputable def runMax (a : ℕ → ℝ) : ℕ → ℝ
  | 0 => 1
  | i + 1 => max (runMax a i) (a i)

lemma runMax_mono (a : ℕ → ℝ) : Monotone (runMax a) :=
  monotone_nat_of_le_succ fun _ => le_max_left _ _

lemma runMax_eq (a : ℕ → ℝ) (m : ℕ) (ha1 : ∀ i < m, 1 ≤ a i)
    (hmono : ∀ i j, i ≤ j → j < m → a i ≤ a j) : ∀ i < m, runMax a (i + 1) = a i := by
  intro i
  induction i with
  | zero =>
    intro h
    show max 1 (a 0) = a 0
    exact max_eq_right (ha1 0 h)
  | succ i ih =>
    intro h
    show max (runMax a (i + 1)) (a (i + 1)) = a (i + 1)
    rw [ih (by omega)]
    exact max_eq_right (hmono i (i + 1) (Nat.le_succ i) h)

/-! ### `lemma2_eigen`, and Lemma 2 and Theorem 2 in Core 27's terms -/

/-- **F8 for Lemma 2.** For `Σ₁, Σ₂ ≻ 0` with `Σ₁⁻¹ − Σ₂⁻¹ ⪰ 0` there are
`W`, `V` and `k : ℕ → ℝ` satisfying the hypotheses of `lemma2`, with the
`k (j+1)` the eigenvalues of `Σ₁⁻¹Σ₂` in ascending order. -/
theorem lemma2_eigen {n : ℕ} {S₁ S₂ : Matrix (Fin n) (Fin n) ℝ} (h₁ : S₁.PosDef)
    (h₂ : S₂.PosDef) (hle : (S₁⁻¹ - S₂⁻¹).PosSemidef) :
    ∃ (W V : Matrix (Fin n) (Fin n) ℝ) (k : ℕ → ℝ),
      V * W = 1 ∧ W * S₂ * Wᴴ = 1 ∧
      W * S₁ * Wᴴ = diagonal (fun j : Fin n => (k ((j : ℕ) + 1))⁻¹) ∧
      k 0 = 1 ∧ Monotone k ∧
      (S₁⁻¹ * S₂).charpoly = ∏ j : Fin n, (X - C (k ((j : ℕ) + 1))) := by
  obtain ⟨W, V, lam, hVW, hW2, hW1⟩ := exists_simultaneous_diag h₁.posSemidef h₂
  have hWV : W * V = 1 := mul_eq_one_comm.1 hVW
  -- `λ > 0`
  have hinj : Function.Injective W.vecMul := by
    intro x y h
    have := congrArg (fun z => z ᵥ* V) h
    simpa [vecMul_vecMul, hWV] using this
  have hpd : (diagonal lam).PosDef := hW1 ▸ h₁.mul_mul_conjTranspose_same hinj
  have hlam : ∀ j, 0 < lam j := fun j => by simpa using hpd.diag_pos (i := j)
  have hle1 : ∀ j, lam j ≤ 1 := simul_le_one hVW hW2 hW1 hlam hle
  -- sort `g = 1/λ` ascending
  set g : Fin n → ℝ := fun j => (lam j)⁻¹ with hg
  set σ := Tuple.sort g
  have hσ : Monotone (g ∘ σ) := Tuple.monotone_sort g
  set a : ℕ → ℝ := fun m => if h : m < n then g (σ ⟨m, h⟩) else 1 with ha
  have ha1 : ∀ i < n, 1 ≤ a i := by
    intro i hi
    simp only [ha, dite_eq_left hi, hg]
    exact (one_le_inv₀ (hlam _)).2 (hle1 _)
  have hamono : ∀ i j, i ≤ j → j < n → a i ≤ a j := by
    intro i j hij hj
    simp only [ha, dite_eq_left hj, dite_eq_left (lt_of_le_of_lt hij hj)]
    exact hσ (Fin.mk_le_mk.2 hij)
  have hk : ∀ j : Fin n, runMax a ((j : ℕ) + 1) = (lam (σ j))⁻¹ := by
    intro j
    rw [runMax_eq a n ha1 hamono j j.2]
    simp only [ha, dite_eq_left j.2, hg, Fin.eta]
  -- the permuted diagonalization
  have hW1' : W.submatrix σ id * S₁ * (W.submatrix σ id)ᴴ
      = diagonal (fun j : Fin n => (runMax a ((j : ℕ) + 1))⁻¹) := by
    rw [submatrix_conj, hW1, submatrix_diagonal_equiv]
    congr 1
    funext j
    simp only [Function.comp_apply, hk j, inv_inv]
  have hW2' : W.submatrix σ id * S₂ * (W.submatrix σ id)ᴴ = 1 := by
    rw [submatrix_conj, hW2, submatrix_one_equiv]
  have hVW' := submatrix_left_inv hVW σ
  refine ⟨W.submatrix σ id, V.submatrix id σ, runMax a, hVW', hW2', hW1', rfl, runMax_mono a, ?_⟩
  rw [simul_charpoly hVW' hW2' hW1' fun j => by simp only [hk j, inv_inv]; exact (hlam _).ne']
  simp only [inv_inv]

/-- **Lemma 2 (Core 27's statement).** Under F7, for `Σ₁, Σ₂ ≻ 0` with
`Σ₁⁻¹ − Σ₂⁻¹ ⪰ 0`, let `1 = k₀ ≤ k₁ ≤ … ≤ kₙ` with `k₁, …, kₙ` the
eigenvalues of `Σ₁⁻¹Σ₂` (equivalently of `Σ₂^{1/2}Σ₁⁻¹Σ₂^{1/2}`). Then
`TV(N(μ, Σ₁), N(μ, Σ₂)) ≤ Σ_{i<n} dTerm (n − i) (k_{i+1}/kᵢ)`. -/
theorem lemma2_core (hF7 : ChiNormLawAll) {n : ℕ} (μ : EuclideanSpace ℝ (Fin n))
    {S₁ S₂ : Matrix (Fin n) (Fin n) ℝ} (h₁ : S₁.PosDef) (h₂ : S₂.PosDef)
    (hle : (S₁⁻¹ - S₂⁻¹).PosSemidef) :
    ∃ k : ℕ → ℝ, k 0 = 1 ∧ Monotone k ∧
      (S₁⁻¹ * S₂).charpoly = ∏ j : Fin n, (X - C (k ((j : ℕ) + 1))) ∧
      tv (multivariateGaussian μ S₁) (multivariateGaussian μ S₂)
        ≤ ∑ i ∈ Finset.range n, dTerm (n - i) (k (i + 1) / k i) := by
  obtain ⟨W, V, k, hVW, hW2, hW1, hk0, hmono, hchar⟩ := lemma2_eigen h₁ h₂ hle
  exact ⟨k, hk0, hmono, hchar,
    lemma2 hF7 μ h₁.posSemidef h₂.posSemidef hVW hW2 hW1 hk0 hmono⟩

/-- **Theorem 2 (Core 27's statement).** Under F7, for `Σ₁, Σ₂ ≻ 0` with
`Σ₁⁻¹ − Σ₂⁻¹ ⪰ 0`, with `k` as in `lemma2_core`,
`TV(N(μ₁, Σ₁), N(μ₂, Σ₂)) ≤ Σᵢ dᵢ + erf₁(½ √((μ₂−μ₁)ᵀΣ₂⁻¹(μ₂−μ₁)) / √2)`. -/
theorem theorem2_core (hF7 : ChiNormLawAll) {n : ℕ} (μ₁ μ₂ : EuclideanSpace ℝ (Fin n))
    {S₁ S₂ : Matrix (Fin n) (Fin n) ℝ} (h₁ : S₁.PosDef) (h₂ : S₂.PosDef)
    (hle : (S₁⁻¹ - S₂⁻¹).PosSemidef) :
    ∃ k : ℕ → ℝ, k 0 = 1 ∧ Monotone k ∧
      (S₁⁻¹ * S₂).charpoly = ∏ j : Fin n, (X - C (k ((j : ℕ) + 1))) ∧
      tv (multivariateGaussian μ₁ S₁) (multivariateGaussian μ₂ S₂)
        ≤ (∑ i ∈ Finset.range n, dTerm (n - i) (k (i + 1) / k i))
          + erfN 1 (√(ofLp (μ₂ - μ₁) ⬝ᵥ S₂⁻¹ *ᵥ ofLp (μ₂ - μ₁)) / 2 / √2) := by
  obtain ⟨W, V, k, hVW, hW2, hW1, hk0, hmono, hchar⟩ := lemma2_eigen h₁ h₂ hle
  exact ⟨k, hk0, hmono, hchar,
    theorem2 hF7 μ₁ μ₂ h₁.posSemidef h₂.posSemidef hVW hW2 hW1 hk0 hmono⟩

end Core27
