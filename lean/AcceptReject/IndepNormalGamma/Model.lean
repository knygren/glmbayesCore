module

public import AcceptReject.IndepNormalGamma.Components
public import StatFoundations.LinearAlgebra.SimultaneousDiag
public import Mathlib.LinearAlgebra.Matrix.PosDef
public import Mathlib.Tactic.LinearCombination

/-!
# Core 05, Section 2 (algebraic part): from the model to the scalars

The model of Core 05, Section 1: `n` observations with weights `wᵢ > 0`,
responses minus offsets `y - o`, design `X` (`n × p`), prior
`β ~ N(μ₀, P₀⁻¹)` with `P₀ ≻ 0`, and `τ ~ Gamma(a₀, b₀)`. Write
`W = diag(w)`, `A = XᵀWX`, `r₀ = y - o - Xμ₀`, `RSS(β) = (y - o - Xβ)ᵀW(·)`
and `Q(τ) = τA + P₀`.

**Prior-whitened coordinates (Section 2.1).** There is an invertible `H`
with `HᵀP₀H = I` and `HᵀAH = diag(λ)` (`exists_whitening`), from the
simultaneous diagonalization in `StatFoundations`. In `β = μ₀ + Hz` put
`tⱼ = (HᵀXᵀW r₀)ⱼ`. Then:

* `lam_eq_sum`, `lam_nonneg`: `λⱼ = Σᵢ wᵢ (XH)ᵢⱼ² ≥ 0`;
* `t_eq_zero`: `λⱼ = 0 ⇒ tⱼ = 0` (Core 05's proof of Lemma 1);
* **Lemma 1(1)** (`lemma1_det`): `|Q(τ)| = |P₀| Πⱼ (1 + τλⱼ)`;
* `prior_whitened`, `rss_whitened`: `(β - μ₀)ᵀP₀(β - μ₀) = Σ zⱼ²` and
  `RSS(β) = r₀ᵀWr₀ - 2 z·t + Σ λⱼ zⱼ²`;
* **Proposition 1 / Lemma 1(2)** (`complete_square`): for `τ ≥ 0`,
  `τ RSS(β) + (β - μ₀)ᵀP₀(β - μ₀) = Σⱼ (1 + τλⱼ)(zⱼ - zⱼ*)² + S(τ)`, with
  `zⱼ* = τtⱼ/(1 + τλⱼ)` and `S(τ) = τ r₀ᵀWr₀ - Σⱼ τ²tⱼ²/(1 + τλⱼ)`: given
  `τ`, the whitened coordinates are independent normals
  `N(zⱼ*, (1 + τλⱼ)⁻¹)`, and `S(τ)` is the minimum over `β`;
* **Lemma 1(3)** (`S_eq`): `S(τ) = R₀τ + S₊(τ)` with
  `R₀ = r₀ᵀWr₀ - Σ_{λⱼ>0} tⱼ²/λⱼ`, and `R₀ ≥ 0` (`R0_nonneg`: `S ≥ 0` and
  `S₊` is bounded);
* `toData`: the scalars of `AcceptReject.IndepNormalGamma.Data` built from the model, and
  `ell_eq` (Section 3.1): `ℓ(ψ) = (a₀ + n_w/2)ψ - b₀e^ψ - ½Σ log(1 + λⱼe^ψ)
  - ½S(e^ψ)`, the log-marginal of Proposition 2 on the `ψ` scale.

So every result of Part I applies to the model. The measure-theoretic part
of Propositions 1–2 and Theorem 1 is in `AcceptReject/IndepNormalGamma/Composition.lean`.
Nothing is assumed.
-/

@[expose] public section

open Matrix Real

namespace AcceptReject.IndepNormalGamma

variable {m k : Type*} [Fintype m] [Fintype k]

/-- `(M x)·y = x·(Mᵀ y)` over `ℝ`. -/
lemma dot_mulVec_left (M : Matrix m k ℝ) (x : k → ℝ) (y : m → ℝ) :
    (M *ᵥ x) ⬝ᵥ y = x ⬝ᵥ (Mᴴ *ᵥ y) := by
  rw [conjTranspose_eq_transpose_of_trivial, dotProduct_mulVec, vecMul_transpose]

/-- A quadratic form after a linear change of variables. -/
lemma quad_mulVec (M : Matrix m k ℝ) (S : Matrix m m ℝ) (x : k → ℝ) :
    (M *ᵥ x) ⬝ᵥ (S *ᵥ (M *ᵥ x)) = x ⬝ᵥ ((Mᴴ * S * M) *ᵥ x) := by
  rw [dot_mulVec_left, mulVec_mulVec, mulVec_mulVec, Matrix.mul_assoc]

/-- A symmetric bilinear form is symmetric. -/
lemma dot_mulVec_symm {S : Matrix m m ℝ} (hS : Sᴴ = S) (x y : m → ℝ) :
    x ⬝ᵥ (S *ᵥ y) = y ⬝ᵥ (S *ᵥ x) := by
  rw [dotProduct_comm, dot_mulVec_left, hS]

lemma dot_diagonal [DecidableEq k] (l x : k → ℝ) :
    x ⬝ᵥ (diagonal l *ᵥ x) = ∑ j, l j * x j ^ 2 := by
  simp only [dotProduct, mulVec_diagonal]
  exact Finset.sum_congr rfl fun j _ => by ring

/-- The model of Core 05, Section 1. -/
structure Model (n p : ℕ) where
  /-- The design matrix. -/
  X : Matrix (Fin n) (Fin p) ℝ
  /-- The observation weights. -/
  wt : Fin n → ℝ
  /-- The responses minus the offsets, `y - o`. -/
  yo : Fin n → ℝ
  /-- The prior mean of `β`. -/
  mu0 : Fin p → ℝ
  /-- The prior precision of `β`, `P₀ = Σ₀⁻¹`. -/
  P0 : Matrix (Fin p) (Fin p) ℝ
  a0 : ℝ
  b0 : ℝ
  nw : ℝ
  wt_pos : ∀ i, 0 < wt i
  P0_posDef : P0.PosDef
  b0_pos : 0 < b0

namespace Model

variable {n p : ℕ} (M : Model n p)

/-- `A = XᵀWX`. -/
noncomputable def A : Matrix (Fin p) (Fin p) ℝ := M.Xᴴ * diagonal M.wt * M.X

/-- `r₀ = y - o - Xμ₀`. -/
noncomputable def r0 : Fin n → ℝ := M.yo - M.X *ᵥ M.mu0

/-- The weighted residual sum of squares. -/
noncomputable def RSS (β : Fin p → ℝ) : ℝ :=
  (M.yo - M.X *ᵥ β) ⬝ᵥ (diagonal M.wt *ᵥ (M.yo - M.X *ᵥ β))

/-- `Q(τ) = τA + P₀`. -/
noncomputable def Q (τ : ℝ) : Matrix (Fin p) (Fin p) ℝ := τ • M.A + M.P0

theorem wdiag_symm : (diagonal M.wt)ᴴ = diagonal M.wt := by
  rw [diagonal_conjTranspose, star_trivial]

theorem RSS_nonneg (β : Fin p → ℝ) : 0 ≤ M.RSS β := by
  unfold RSS
  simp only [dotProduct, mulVec_diagonal]
  exact Finset.sum_nonneg fun i _ => by
    nlinarith [mul_nonneg (M.wt_pos i).le (sq_nonneg ((M.yo - M.X *ᵥ β) i))]

theorem A_posSemidef : M.A.PosSemidef :=
  (posSemidef_diagonal_iff.2 fun i => (M.wt_pos i).le).conjTranspose_mul_mul_same M.X

/-- **Prior-whitened coordinates (Section 2.1).** There is an invertible `H`
with `HᵀP₀H = I` and `HᵀAH = diag(λ)`. -/
theorem exists_whitening :
    ∃ (H : Matrix (Fin p) (Fin p) ℝ) (lam : Fin p → ℝ),
      Hᴴ * M.P0 * H = 1 ∧ Hᴴ * M.A * H = diagonal lam ∧ IsUnit H.det := by
  obtain ⟨W, V, lam, hVW, hW2, hW1⟩ :=
    StatFoundations.exists_simultaneous_diag M.A_posSemidef M.P0_posDef
  refine ⟨Wᴴ, lam, ?_, ?_, ?_⟩
  · rw [conjTranspose_conjTranspose]
    exact hW2
  · rw [conjTranspose_conjTranspose]
    exact hW1
  · rw [det_conjTranspose, star_trivial]
    exact isUnit_det_of_left_inverse hVW

section whitened

variable {H : Matrix (Fin p) (Fin p) ℝ} {lam : Fin p → ℝ}

/-- The whitened scores `t = HᵀXᵀW r₀`. -/
noncomputable def tvec (H : Matrix (Fin p) (Fin p) ℝ) : Fin p → ℝ :=
  Hᴴ *ᵥ (M.Xᴴ *ᵥ (diagonal M.wt *ᵥ M.r0))

theorem HAH_eq (H : Matrix (Fin p) (Fin p) ℝ) :
    Hᴴ * M.A * H = (M.X * H)ᴴ * diagonal M.wt * (M.X * H) := by
  unfold A
  rw [conjTranspose_mul]
  simp only [Matrix.mul_assoc]

theorem lam_eq_sum (h2 : Hᴴ * M.A * H = diagonal lam) (j : Fin p) :
    lam j = ∑ i, M.wt i * (M.X * H) i j ^ 2 := by
  have e := congrFun (congrFun h2 j) j
  rw [diagonal_apply_eq, M.HAH_eq] at e
  rw [← e, Matrix.mul_apply]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [mul_diagonal, conjTranspose_apply, star_trivial]
  ring

theorem lam_nonneg (h2 : Hᴴ * M.A * H = diagonal lam) (j : Fin p) : 0 ≤ lam j := by
  rw [M.lam_eq_sum h2 j]
  exact Finset.sum_nonneg fun i _ => mul_nonneg (M.wt_pos i).le (sq_nonneg _)

theorem tvec_eq (H : Matrix (Fin p) (Fin p) ℝ) (j : Fin p) :
    M.tvec H j = ∑ i, (M.X * H) i j * (M.wt i * M.r0 i) := by
  unfold tvec
  rw [mulVec_mulVec, ← conjTranspose_mul]
  show ∑ i, (M.X * H)ᴴ j i * (diagonal M.wt *ᵥ M.r0) i = _
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [conjTranspose_apply, star_trivial, mulVec_diagonal]

/-- `λⱼ = 0 ⇒ tⱼ = 0`. -/
theorem t_eq_zero (h2 : Hᴴ * M.A * H = diagonal lam) {j : Fin p} (hj : lam j = 0) :
    M.tvec H j = 0 := by
  have hsum := M.lam_eq_sum h2 j
  rw [hj] at hsum
  have hz : ∀ i ∈ Finset.univ, M.wt i * (M.X * H) i j ^ 2 = 0 :=
    (Finset.sum_eq_zero_iff_of_nonneg fun i _ =>
      mul_nonneg (M.wt_pos i).le (sq_nonneg _)).1 hsum.symm
  rw [M.tvec_eq H j]
  refine Finset.sum_eq_zero fun i hi => ?_
  have h := hz i hi
  have hB : (M.X * H) i j = 0 := by
    rcases mul_eq_zero.1 h with h' | h'
    · exact absurd h' (M.wt_pos i).ne'
    · exact pow_eq_zero_iff (two_ne_zero) |>.1 h'
  rw [hB, zero_mul]

/-- **Lemma 1(1).** `|Q(τ)| = |P₀| Πⱼ (1 + τλⱼ)`. -/
theorem lemma1_det (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam) (τ : ℝ) :
    (M.Q τ).det = M.P0.det * ∏ j, (1 + τ * lam j) := by
  have hQ : Hᴴ * M.Q τ * H = diagonal fun j => 1 + τ * lam j := by
    unfold Q
    rw [Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul, h2, h1]
    ext i j
    by_cases hij : i = j
    · subst hij
      simp [add_comm]
    · simp [hij]
  have e1 : H.det * H.det * M.P0.det = 1 := by
    have := congrArg det h1
    rw [det_mul, det_mul, det_conjTranspose, star_trivial, det_one] at this
    linear_combination this
  have e2 : H.det * H.det * (M.Q τ).det = ∏ j, (1 + τ * lam j) := by
    have := congrArg det hQ
    rw [det_mul, det_mul, det_conjTranspose, star_trivial, det_diagonal] at this
    linear_combination this
  linear_combination (-(M.Q τ).det) * e1 + M.P0.det * e2

/-- The prior quadratic form in whitened coordinates. -/
theorem prior_whitened (h1 : Hᴴ * M.P0 * H = 1) (z : Fin p → ℝ) :
    (H *ᵥ z) ⬝ᵥ (M.P0 *ᵥ (H *ᵥ z)) = ∑ j, z j ^ 2 := by
  rw [quad_mulVec, h1, one_mulVec]
  simp only [dotProduct, sq]

/-- The residual sum of squares in whitened coordinates. -/
theorem rss_whitened (h2 : Hᴴ * M.A * H = diagonal lam) (z : Fin p → ℝ) :
    M.RSS (M.mu0 + H *ᵥ z)
      = M.r0 ⬝ᵥ (diagonal M.wt *ᵥ M.r0) - 2 * (z ⬝ᵥ M.tvec H) + ∑ j, lam j * z j ^ 2 := by
  have hr : M.yo - M.X *ᵥ (M.mu0 + H *ᵥ z) = M.r0 - (M.X * H) *ᵥ z := by
    unfold r0
    rw [mulVec_add, mulVec_mulVec]
    abel
  have hcross : ((M.X * H) *ᵥ z) ⬝ᵥ (diagonal M.wt *ᵥ M.r0) = z ⬝ᵥ M.tvec H := by
    rw [dot_mulVec_left, conjTranspose_mul, ← mulVec_mulVec]
    rfl
  have hquad : ((M.X * H) *ᵥ z) ⬝ᵥ (diagonal M.wt *ᵥ ((M.X * H) *ᵥ z))
      = ∑ j, lam j * z j ^ 2 := by
    rw [quad_mulVec, ← M.HAH_eq, h2, dot_diagonal]
  have hsym := dot_mulVec_symm M.wdiag_symm M.r0 ((M.X * H) *ᵥ z)
  unfold RSS
  rw [hr, mulVec_sub, sub_dotProduct, dotProduct_sub, dotProduct_sub, hsym, hcross, hquad]
  ring

/-- `S(τ) = τ r₀ᵀWr₀ - Σⱼ τ²tⱼ²/(1 + τλⱼ)`, the minimum over `β`. -/
noncomputable def S (H : Matrix (Fin p) (Fin p) ℝ) (lam : Fin p → ℝ) (τ : ℝ) : ℝ :=
  τ * (M.r0 ⬝ᵥ (diagonal M.wt *ᵥ M.r0))
    - ∑ j, τ ^ 2 * M.tvec H j ^ 2 / (1 + lam j * τ)

/-- The conditional mean of `z` given `τ`: `zⱼ* = τtⱼ/(1 + τλⱼ)`. -/
noncomputable def zstar (H : Matrix (Fin p) (Fin p) ℝ) (lam : Fin p → ℝ) (τ : ℝ) (j : Fin p) : ℝ :=
  τ * M.tvec H j / (1 + lam j * τ)

/-- **Proposition 1 / Lemma 1(2): completing the square.** For `τ ≥ 0` and
`β = μ₀ + Hz`, `τ RSS(β) + (β - μ₀)ᵀP₀(β - μ₀)
= Σⱼ (1 + τλⱼ)(zⱼ - zⱼ*)² + S(τ)`. -/
theorem complete_square (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam)
    {τ : ℝ} (hτ : 0 ≤ τ) (z : Fin p → ℝ) :
    τ * M.RSS (M.mu0 + H *ᵥ z) + (H *ᵥ z) ⬝ᵥ (M.P0 *ᵥ (H *ᵥ z))
      = ∑ j, (1 + lam j * τ) * (z j - M.zstar H lam τ j) ^ 2 + M.S H lam τ := by
  rw [M.rss_whitened h2, M.prior_whitened h1]
  have key : ∀ j, τ * (-2 * (z j * M.tvec H j) + lam j * z j ^ 2) + z j ^ 2
      = (1 + lam j * τ) * (z j - M.zstar H lam τ j) ^ 2
        - τ ^ 2 * M.tvec H j ^ 2 / (1 + lam j * τ) := by
    intro j
    have hpos : 0 < 1 + lam j * τ := by
      have := mul_nonneg (M.lam_nonneg h2 j) hτ
      linarith
    have hinv : (1 + lam j * τ) * (1 + lam j * τ)⁻¹ = 1 := mul_inv_cancel₀ hpos.ne'
    unfold zstar
    linear_combination
      (2 * z j * τ * M.tvec H j - τ ^ 2 * M.tvec H j ^ 2 * (1 + lam j * τ)⁻¹) * hinv
  have hs1 : ∑ j, (τ * (-2 * (z j * M.tvec H j) + lam j * z j ^ 2) + z j ^ 2)
      = τ * ∑ j, (-2 * (z j * M.tvec H j) + lam j * z j ^ 2) + ∑ j, z j ^ 2 := by
    rw [Finset.sum_add_distrib, Finset.mul_sum]
  have hs2 : ∑ j, (-2 * (z j * M.tvec H j) + lam j * z j ^ 2)
      = -2 * ∑ j, z j * M.tvec H j + ∑ j, lam j * z j ^ 2 := by
    rw [Finset.sum_add_distrib, Finset.mul_sum]
  have hs3 : ∑ j, (τ * (-2 * (z j * M.tvec H j) + lam j * z j ^ 2) + z j ^ 2)
      = ∑ j, (1 + lam j * τ) * (z j - M.zstar H lam τ j) ^ 2
        - ∑ j, τ ^ 2 * M.tvec H j ^ 2 / (1 + lam j * τ) := by
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun j _ => key j
  have hs12 : ∑ j, (τ * (-2 * (z j * M.tvec H j) + lam j * z j ^ 2) + z j ^ 2)
      = τ * (-2 * ∑ j, z j * M.tvec H j + ∑ j, lam j * z j ^ 2) + ∑ j, z j ^ 2 := by
    rw [hs1, hs2]
  unfold S
  simp only [dotProduct]
  linarith [hs12, hs3]

/-! ### The scalars of Section 3 -/

/-- The scalars with a placeholder `R₀ = 0`; `S₊` and `‖ẑ‖²` do not depend
on `R₀`. -/
noncomputable def preData (h2 : Hᴴ * M.A * H = diagonal lam) : Data where
  p := p
  lam := lam
  t := M.tvec H
  R0 := 0
  a0 := M.a0
  b0 := M.b0
  nw := M.nw
  lam_nonneg := M.lam_nonneg h2
  R0_nonneg := le_rfl
  b0_pos := M.b0_pos

/-- `preData`'s weights, read at `j : Fin p`. -/
theorem preData_w (h2 : Hᴴ * M.A * H = diagonal lam) (j : Fin p) :
    (M.preData h2).w j = if 0 < lam j then M.tvec H j ^ 2 / lam j else 0 := rfl

/-- `R₀ = r₀ᵀWr₀ - Σ_{λⱼ>0} tⱼ²/λⱼ`, the least-squares residual sum of
squares. -/
noncomputable def R0 (h2 : Hᴴ * M.A * H = diagonal lam) : ℝ :=
  M.r0 ⬝ᵥ (diagonal M.wt *ᵥ M.r0) - ∑ j, (M.preData h2).w j

/-- **Lemma 1(3).** `S(τ) = R₀τ + S₊(τ)` for `τ ≥ 0`. -/
theorem S_eq (h2 : Hᴴ * M.A * H = diagonal lam) {τ : ℝ} (hτ : 0 ≤ τ) :
    M.S H lam τ = M.R0 h2 * τ + (M.preData h2).Splus τ := by
  have hterm : ∀ j, τ ^ 2 * M.tvec H j ^ 2 / (1 + lam j * τ)
      = τ * (M.preData h2).w j - (M.preData h2).w j * (τ / (1 + lam j * τ)) := by
    intro j
    rw [M.preData_w h2 j]
    split_ifs with hl
    · have hpos : 0 < 1 + lam j * τ := by
        have := mul_nonneg hl.le hτ
        linarith
      have hd : (1 + lam j * τ) * (1 + lam j * τ)⁻¹ = 1 := mul_inv_cancel₀ hpos.ne'
      have hlam : lam j * (lam j)⁻¹ = 1 := mul_inv_cancel₀ hl.ne'
      linear_combination (τ * M.tvec H j ^ 2 * (lam j)⁻¹) * hd
        + (-(τ ^ 2 * M.tvec H j ^ 2 * (1 + lam j * τ)⁻¹)) * hlam
    · have h0 : lam j = 0 := le_antisymm (not_lt.1 hl) (M.lam_nonneg h2 j)
      rw [M.t_eq_zero h2 h0]
      ring
  have hsum : ∑ j, τ ^ 2 * M.tvec H j ^ 2 / (1 + lam j * τ)
      = τ * ∑ j, (M.preData h2).w j - ∑ j, (M.preData h2).w j * (τ / (1 + lam j * τ)) := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun j _ => hterm j
  have hSp : (M.preData h2).Splus τ = ∑ j, (M.preData h2).w j * (τ / (1 + lam j * τ)) := by
    rfl
  unfold S R0
  rw [hSp, hsum]
  ring

/-- `S(τ) ≥ 0`: it is the minimum of a nonnegative function. -/
theorem S_nonneg (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam) {τ : ℝ}
    (hτ : 0 ≤ τ) : 0 ≤ M.S H lam τ := by
  have h := M.complete_square h1 h2 hτ (M.zstar H lam τ)
  simp only [sub_self, zero_pow two_ne_zero, mul_zero, Finset.sum_const_zero, zero_add] at h
  rw [← h, M.prior_whitened h1]
  exact add_nonneg (mul_nonneg hτ (M.RSS_nonneg _)) (Finset.sum_nonneg fun j _ => sq_nonneg _)

/-- **`R₀ ≥ 0`.** -/
theorem R0_nonneg (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam) :
    0 ≤ M.R0 h2 := by
  by_contra hR
  rw [not_le] at hR
  have hzh : 0 ≤ (M.preData h2).zhat2 := le_trans ((M.preData h2).Splus_nonneg le_rfl)
    ((M.preData h2).Splus_le_zhat2 le_rfl)
  set τ := ((M.preData h2).zhat2 + 1) / -M.R0 h2 with hτ_def
  have hτ : 0 ≤ τ := div_nonneg (by linarith) (by linarith)
  have hRτ : M.R0 h2 * τ = -((M.preData h2).zhat2 + 1) := by
    rw [hτ_def, mul_div_assoc', div_eq_iff (neg_ne_zero.2 hR.ne)]
    ring
  have hS := M.S_nonneg h1 h2 hτ
  rw [M.S_eq h2 hτ, hRτ] at hS
  have := (M.preData h2).Splus_le_zhat2 hτ
  linarith

/-- The scalars of `AcceptReject.IndepNormalGamma.Data` built from the model. -/
noncomputable def toData (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam) : Data where
  p := p
  lam := lam
  t := M.tvec H
  R0 := M.R0 h2
  a0 := M.a0
  b0 := M.b0
  nw := M.nw
  lam_nonneg := M.lam_nonneg h2
  R0_nonneg := M.R0_nonneg h1 h2
  b0_pos := M.b0_pos

/-- **Section 3.1.** The log-marginal of `ψ = log τ` in Part I is that of
Proposition 2:
`ℓ(ψ) = (a₀ + n_w/2)ψ - b₀e^ψ - ½Σⱼ log(1 + λⱼe^ψ) - ½S(e^ψ)`. -/
theorem ell_eq (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam) (ψ : ℝ) :
    (M.toData h1 h2).ell ψ
      = (M.a0 + M.nw / 2) * ψ - M.b0 * Real.exp ψ
        - 1 / 2 * ∑ j, Real.log (1 + lam j * Real.exp ψ) - 1 / 2 * M.S H lam (Real.exp ψ) := by
  have hℓ : (M.toData h1 h2).ell ψ
      = (M.a0 + M.nw / 2) * ψ - 1 / 2 * ∑ j, Real.log (1 + lam j * Real.exp ψ)
        - (M.b0 + M.R0 h2 / 2) * Real.exp ψ
        + -(1 / 2) * (M.preData h2).Splus (Real.exp ψ) := rfl
  rw [hℓ, M.S_eq h2 (Real.exp_pos ψ).le]
  ring

end whitened

end Model

end AcceptReject.IndepNormalGamma
