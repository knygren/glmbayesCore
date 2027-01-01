import Core27.Defs
import StatFoundations.Probability.Gaussian.TVSpherical
import StatFoundations.Probability.Gaussian.TVSameCovariance
import StatFoundations.Misc
import StatFoundations.LinearAlgebra.SimultaneousDiag

/-!
# Core 27, Layer 3: Lemma 2

**Lemma 2.** Suppose `Σ₁⁻¹ − Σ₂⁻¹ ⪰ 0`, let `1 ≤ k₁ ≤ … ≤ kₙ` be the
eigenvalues of `Σ₂^{1/2} Σ₁⁻¹ Σ₂^{1/2}`, `k₀ = 1`, and `rᵢ = kᵢ / kᵢ₋₁`. Then

    ‖N(μ, Σ₁), N(μ, Σ₂)‖_TV ≤ Σᵢ dᵢ,   dᵢ = dTerm (n + 1 − i) rᵢ.

Here indices are shifted by one (`i ↦ i + 1`), so the sum is
`Σ_{i < n} dTerm (n − i) (k (i+1) / k i)`, with `k : ℕ → ℝ`, `k 0 = 1`.

## Route (`PLAN.md` §2b)

* **Diagonal case** (`lemma2_diag`). The chain `Aᵢ⁻¹ = diag(vᵢ)`, with
  `vᵢ j = 1/k_{j+1}` for `j < i` and `1/kᵢ` otherwise, runs from
  `A₀⁻¹ = I` to `Aₙ⁻¹ = diag(1/k_{j+1})`.
  * 2.2 `tv_telescope` (StatFoundations `TotalVariation/Basic.lean`): the
    triangle inequality along the chain.
  * 2.3 (StatFoundations `Gaussian/Diagonal.lean`): consecutive laws agree
    for `j < i`, so each step is the TV of the spherical block `j ≥ i`, of
    size `m = n − i`.
  * 2.5–2.7 `tv_block`: the TV between spherical normals, proved in
    StatFoundations `Gaussian/TVSpherical.lean` (`tv_pi_gaussianReal`, with
    `sphericalTV`, which is Core 27's `dTerm`).
* **General case** (`lemma2`): map by a `W` with `W Σ₂ Wᴴ = 1`,
  `W Σ₁ Wᴴ = diag(1/k_{j+1})`, and remove the common mean by a translation.
  Such a `W` and `k` exist (`lemma2_eigen`, from StatFoundations
  `LinearAlgebra/SimultaneousDiag.lean`, F8 from Mathlib's spectral theorem),
  which gives `lemma2_core`, Lemma 2 in Core 27's own terms.

**Assumptions.** F7 only, as the hypothesis `ChiNormLawAll` (the χ law in
every block dimension, StatFoundations `Gaussian/ChiLaw.lean`). Everything
else is proved. (Rounds 2c and 2d moved the general results to
StatFoundations; round 2d merged `Lemma2Eigen.lean` into this file and
`Theorem2.lean`.)
-/

open Real MeasureTheory ProbabilityTheory Set Matrix WithLp
open scoped RealInnerProductSpace ENNReal

open StatFoundations

namespace Core27

/-- Core 27's `dTerm` is the library's `sphericalTV`. -/
lemma dTerm_eq_sphericalTV (m : ℕ) (r : ℝ) : dTerm m r = sphericalTV m r := rfl

/-- **The spherical block (2.5–2.7)** (`StatFoundations.tv_pi_gaussianReal`).
Under F7, for `0 < s < s'`,
`TV(Π_J N(0, s), Π_J N(0, s')) = dTerm m (s'/s)`, `m = card J ≥ 1`. -/
theorem tv_block {J : Type} [Fintype J] [DecidableEq J] (hF7 : ChiNormLaw J)
    (hm : 1 ≤ Fintype.card J) {s s' : ℝ} (hs : 0 < s) (hss : s < s') :
    tv (Measure.pi fun _ : J => gaussianReal 0 s.toNNReal)
        (Measure.pi fun _ : J => gaussianReal 0 s'.toNNReal)
      = dTerm (Fintype.card J) (s' / s) := by
  rw [dTerm_eq_sphericalTV]
  exact tv_pi_gaussianReal hF7 hm hs hss

/-! ### Lemma 2, diagonal case -/

/-- The variances of the chain: `vᵢ j = 1/k_{j+1}` for `j < i`, else `1/kᵢ`. -/
noncomputable def chainVar {n : ℕ} (k : ℕ → ℝ) (i : ℕ) (j : Fin n) : ℝ :=
  if (j : ℕ) < i then (k ((j : ℕ) + 1))⁻¹ else (k i)⁻¹

lemma chainVar_pos {n : ℕ} {k : ℕ → ℝ} (hk : ∀ i, 1 ≤ k i) (i : ℕ) (j : Fin n) :
    0 < chainVar k i j := by
  unfold chainVar
  split_ifs
  · exact inv_pos.2 (by linarith [hk ((j : ℕ) + 1)])
  · exact inv_pos.2 (by linarith [hk i])

/-- **One step of the chain.** Under F7, for `i < n`,
`TV(N(0, diag v_{i+1}), N(0, diag vᵢ)) = dTerm (n − i) (k_{i+1}/kᵢ)`. -/
theorem tv_chain_step (hF7 : ChiNormLawAll) {n : ℕ} {k : ℕ → ℝ} (hk : ∀ i, 1 ≤ k i)
    (hmono : Monotone k) {i : ℕ} (hi : i < n) :
    tv (multivariateGaussian (0 : EuclideanSpace ℝ (Fin n)) (diagonal (chainVar k (i + 1))))
        (multivariateGaussian 0 (diagonal (chainVar k i)))
      = dTerm (n - i) (k (i + 1) / k i) := by
  have hk0 : ∀ i, 0 < k i := fun i => by linarith [hk i]
  rw [tv_diagonal_block (fun j => (chainVar_pos hk _ j).le) (fun j => (chainVar_pos hk _ j).le)
    (fun j : Fin n => i ≤ (j : ℕ)) (fun j hj => by
      push Not at hj
      unfold chainVar
      rw [ite_eq_left (show (j : ℕ) < i + 1 by omega), ite_eq_left hj])]
  have hb1 : (fun j : {j : Fin n // i ≤ (j : ℕ)} => gaussianReal 0 (chainVar k (i + 1) (j : Fin n)).toNNReal)
      = fun _ => gaussianReal 0 ((k (i + 1))⁻¹).toNNReal := by
    funext j
    have h1 := j.2
    unfold chainVar
    split_ifs with h
    · have : ((j : Fin n) : ℕ) = i := by omega
      rw [this]
    · rfl
  have hb0 : (fun j : {j : Fin n // i ≤ (j : ℕ)} => gaussianReal 0 (chainVar k i (j : Fin n)).toNNReal)
      = fun _ => gaussianReal 0 ((k i)⁻¹).toNNReal := by
    funext j
    have h1 := j.2
    unfold chainVar
    rw [ite_eq_right (show ¬ (((j : Fin n) : ℕ) < i) by omega)]
  rw [hb1, hb0]
  have hcard := card_block n i
  have hm : 1 ≤ Fintype.card {j : Fin n // i ≤ (j : ℕ)} := by rw [hcard]; omega
  rcases (hmono (Nat.le_add_right i 1)).eq_or_lt with heq | hlt
  · -- `k i = k (i+1)`: the two laws coincide and `dTerm m 1 = 0`
    rw [← heq, tv_self, div_self (hk0 i).ne']
    simp [dTerm]
  · have hlt' : (k (i + 1))⁻¹ < (k i)⁻¹ := inv_strictAnti₀ (hk0 i) hlt
    rw [tv_block (hF7 _ hm) hm (inv_pos.2 (hk0 (i + 1))) hlt', hcard, inv_div_inv]

/-- **Lemma 2, diagonal case.** Under F7, for `k : ℕ → ℝ` monotone with
`k 0 = 1`,
`TV(N(0, diag(1/k_{j+1})), N(0, I)) ≤ Σ_{i<n} dTerm (n − i) (k_{i+1}/kᵢ)`. -/
theorem lemma2_diag (hF7 : ChiNormLawAll) {n : ℕ} {k : ℕ → ℝ} (hk0 : k 0 = 1)
    (hmono : Monotone k) :
    tv (multivariateGaussian (0 : EuclideanSpace ℝ (Fin n))
          (diagonal fun j : Fin n => (k ((j : ℕ) + 1))⁻¹))
        (multivariateGaussian 0 1)
      ≤ ∑ i ∈ Finset.range n, dTerm (n - i) (k (i + 1) / k i) := by
  have hk : ∀ i, 1 ≤ k i := fun i => hk0 ▸ hmono (Nat.zero_le i)
  have hn : diagonal (chainVar k n) = diagonal fun j : Fin n => (k ((j : ℕ) + 1))⁻¹ := by
    congr 1
    funext j
    unfold chainVar
    rw [ite_eq_left j.2]
  have h0 : diagonal (chainVar (n := n) k 0) = 1 := by
    rw [← diagonal_one]
    congr 1
    funext j
    unfold chainVar
    rw [ite_eq_right (show ¬ ((j : ℕ) < 0) by omega), hk0, inv_one]
  rw [← hn, ← h0]
  calc _ ≤ ∑ i ∈ Finset.range n, tv
          (multivariateGaussian (0 : EuclideanSpace ℝ (Fin n)) (diagonal (chainVar k (i + 1))))
          (multivariateGaussian 0 (diagonal (chainVar k i))) :=
        tv_telescope (fun i => multivariateGaussian (0 : EuclideanSpace ℝ (Fin n))
          (diagonal (chainVar k i))) n
    _ = ∑ i ∈ Finset.range n, dTerm (n - i) (k (i + 1) / k i) :=
        Finset.sum_congr rfl fun i hi =>
          tv_chain_step hF7 hk hmono (Finset.mem_range.1 hi)

/-! ### Lemma 2, general case -/

/-- **Lemma 2.** Under F7, let `Σ₁, Σ₂ ⪰ 0`, and let `W`, `V` with `V W = 1`,
`W Σ₂ Wᴴ = 1` and `W Σ₁ Wᴴ = diag(1/k_{j+1})`, where `k` is monotone with
`k 0 = 1` (Core 27: `k` are the sorted eigenvalues of `Σ₂^{1/2}Σ₁⁻¹Σ₂^{1/2}`,
prepended with `k₀ = 1`). Then
`TV(N(μ, Σ₁), N(μ, Σ₂)) ≤ Σ_{i<n} dTerm (n − i) (k_{i+1}/kᵢ)`. -/
theorem lemma2 (hF7 : ChiNormLawAll) {n : ℕ} (μ : EuclideanSpace ℝ (Fin n))
    {S₁ S₂ : Matrix (Fin n) (Fin n) ℝ} (h₁ : S₁.PosSemidef) (h₂ : S₂.PosSemidef)
    {W V : Matrix (Fin n) (Fin n) ℝ} (hVW : V * W = 1) (hW₂ : W * S₂ * Wᴴ = 1)
    {k : ℕ → ℝ} (hW₁ : W * S₁ * Wᴴ = diagonal fun j : Fin n => (k ((j : ℕ) + 1))⁻¹)
    (hk0 : k 0 = 1) (hmono : Monotone k) :
    tv (multivariateGaussian μ S₁) (multivariateGaussian μ S₂)
      ≤ ∑ i ∈ Finset.range n, dTerm (n - i) (k (i + 1) / k i) := by
  rw [← tv_map_linear_eq _ _ hVW, multivariateGaussian_map_linear μ h₁ W,
    multivariateGaussian_map_linear μ h₂ W, hW₁, hW₂]
  have e1 : multivariateGaussian (toEuclideanCLM (𝕜 := ℝ) W μ)
        (diagonal fun j : Fin n => (k ((j : ℕ) + 1))⁻¹)
      = (multivariateGaussian 0 (diagonal fun j : Fin n => (k ((j : ℕ) + 1))⁻¹)).map
          (fun x => toEuclideanCLM (𝕜 := ℝ) W μ + x) := by
    rw [multivariateGaussian_map_const_add, add_zero]
  have e2 : multivariateGaussian (toEuclideanCLM (𝕜 := ℝ) W μ) (1 : Matrix (Fin n) (Fin n) ℝ)
      = (multivariateGaussian 0 1).map (fun x => toEuclideanCLM (𝕜 := ℝ) W μ + x) := by
    rw [multivariateGaussian_map_const_add, add_zero]
  rw [e1, e2]
  exact (tv_map_le _ _ (measurable_const_add _)).trans (lemma2_diag hF7 hk0 hmono)

/-! ### Lemma 2 in Core 27's terms -/

open Polynomial in
/-- **F8 for Lemma 2** (`StatFoundations.exists_sorted_simultaneous_diag`).
For `Σ₁, Σ₂ ≻ 0` with `Σ₁⁻¹ − Σ₂⁻¹ ⪰ 0` there are `W`, `V` and `k : ℕ → ℝ`
satisfying the hypotheses of `lemma2`, with the `k (j+1)` the eigenvalues of
`Σ₁⁻¹Σ₂` in ascending order. -/
theorem lemma2_eigen {n : ℕ} {S₁ S₂ : Matrix (Fin n) (Fin n) ℝ} (h₁ : S₁.PosDef)
    (h₂ : S₂.PosDef) (hle : (S₁⁻¹ - S₂⁻¹).PosSemidef) :
    ∃ (W V : Matrix (Fin n) (Fin n) ℝ) (k : ℕ → ℝ),
      V * W = 1 ∧ W * S₂ * Wᴴ = 1 ∧
      W * S₁ * Wᴴ = diagonal (fun j : Fin n => (k ((j : ℕ) + 1))⁻¹) ∧
      k 0 = 1 ∧ Monotone k ∧
      (S₁⁻¹ * S₂).charpoly = ∏ j : Fin n, (X - C (k ((j : ℕ) + 1))) :=
  exists_sorted_simultaneous_diag h₁ h₂ hle

open Polynomial in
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

end Core27
