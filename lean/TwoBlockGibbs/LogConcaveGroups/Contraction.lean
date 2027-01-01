module

public import TwoBlockGibbs.LogConcaveGroups.Moments
public import StatFoundations.Analysis.TiltQuantile

/-!
# Core 29, Lemma A.3 and the contraction of Theorem 3.1(1) (rank-one case)

Round 4a.

**Lemma A.3 (quantile Lipschitz bound).** For `g_s ∝ e^{sw - U(w)}` on `ℝ`
with `U - (κ/2)w²` convex, `κ > 0`, and `w_u(s)` its `u`-quantile,
`0 < u < 1`:

* `lemma_A3`: `w_u(s) ≤ w_u(s') ≤ w_u(s) + (s' - s)/κ` for `s ≤ s'`, the
  form the coupling uses;
* `lemma_A3_deriv`: `0 ≤ ∂_s w_u ≤ 1/κ` wherever the derivative exists,
  Core 29's statement.

Both are proved in `StatFoundations/Analysis/TiltQuantile.lean`, by
stochastic order instead of differentiating under the integral.

**The pathwise contraction (Theorem 3.1(1), rank-one `Aᵢ = aᵢvᵢᵀ`).** The
deterministic step of Core 29's proof (§A.6). If the block-1 draws of two
copies differ along `aᵢ` by `aᵢᵀΔβᵢ = Dᵢ vᵢᵀΔγ` with
`0 ≤ Dᵢ ≤ aᵢᵀ(K_i^lo)⁻¹aᵢ` (what Lemmas A.1 and A.3 give for the quantile
coupling), then the block-2 means, and so the γ-updates with common noise,
satisfy

`‖Δγ'‖²_{P₀} ≤ ρ_hi² ‖Δγ‖²_{P₀}` (`rankOne_step`).

Block 2 sees `βᵢ` only through `Aᵢᵀβᵢ = (aᵢᵀβᵢ)vᵢ`, so only the
one-dimensional projections need coupling.

*Proof.* `P₀Δγ' = Σ Dᵢ(vᵢᵀΔγ)vᵢ`, so
`‖Δγ'‖²_{P₀} = Σ Dᵢ(vᵢᵀΔγ)(vᵢᵀΔγ')`. By Cauchy–Schwarz with weights `Dᵢ`
this is at most `(Σ Dᵢ(vᵢᵀΔγ)²)^{1/2}(Σ Dᵢ(vᵢᵀΔγ')²)^{1/2}`, and
`Σ Dᵢ(vᵢᵀz)² ≤ zᵀM(C_min)z ≤ ρ zᵀP₀z` for every admissible `ρ`
(`quad_Mmat_rankOne`). So `‖Δγ'‖⁴ ≤ ρ²‖Δγ‖²‖Δγ'‖²`; take the infimum over
`ρ` (`rankOne_contraction`). No matrix square roots are needed.

The coupling itself (inversion with a common uniform, and the coupled
Markov kernel) is round 4b–4c.

E1 is not used here.
-/

@[expose] public section

open Matrix StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

/-- **Core 29, Lemma A.3 (quantile Lipschitz bound)**, increment form. -/
theorem lemma_A3 {U : ℝ → ℝ} {κ : ℝ} (hκ : 0 < κ)
    (hU : ConvexOn ℝ Set.univ fun w => U w - κ / 2 * w ^ 2) {u : ℝ} (hu0 : 0 < u) (hu1 : u < 1)
    {s s' : ℝ} (hss : s ≤ s') :
    tiltQuantile U s u ≤ tiltQuantile U s' u ∧
      tiltQuantile U s' u ≤ tiltQuantile U s u + (s' - s) / κ :=
  tiltQuantile_mono_lipschitz hκ hU hu0 hu1 hss

/-- **Core 29, Lemma A.3**, derivative form: `0 ≤ ∂_s w_u ≤ 1/κ`. -/
theorem lemma_A3_deriv {U : ℝ → ℝ} {κ : ℝ} (hκ : 0 < κ)
    (hU : ConvexOn ℝ Set.univ fun w => U w - κ / 2 * w ^ 2) {u : ℝ} (hu0 : 0 < u) (hu1 : u < 1)
    {s D : ℝ} (hd : HasDerivAt (fun r => tiltQuantile U r u) D s) : 0 ≤ D ∧ D ≤ 1 / κ :=
  tiltQuantile_deriv hκ hU hu0 hu1 hd

/-- `(avᵀ)ᵀb = (aᵀb)v`. -/
lemma vecMulVec_transpose_mulVec {m n : Type*} [Fintype m] (a : m → ℝ) (v : n → ℝ)
    (b : m → ℝ) : (vecMulVec a v)ᵀ *ᵥ b = (a ⬝ᵥ b) • v := by
  ext k
  simp only [mulVec, dotProduct, transpose_apply, vecMulVec_apply, Pi.smul_apply, smul_eq_mul,
    Finset.sum_mul]
  exact Finset.sum_congr rfl fun j _ => by ring

/-- `(avᵀ)x = (vᵀx)a`. -/
lemma vecMulVec_mulVec' {m n : Type*} [Fintype n] (a : m → ℝ) (v x : n → ℝ) :
    vecMulVec a v *ᵥ x = (v ⬝ᵥ x) • a := by
  ext j
  simp only [mulVec, dotProduct, vecMulVec_apply, Pi.smul_apply, smul_eq_mul, Finset.sum_mul]
  exact Finset.sum_congr rfl fun k _ => by ring

namespace Model

variable {J p q : ℕ} (M : Model J p q)

/-- In the rank-one case `Aᵢ = aᵢvᵢᵀ`,
`zᵀM(C)z = Σᵢ aᵢᵀ(Cᵢ + Ψᵢ⁻¹)⁻¹aᵢ (vᵢᵀz)²`. -/
lemma quad_Mmat_rankOne (C : Fin J → Matrix (Fin q) (Fin q) ℝ) {a : Fin J → Fin q → ℝ}
    {v : Fin J → Fin p → ℝ} (hA : ∀ i, M.A i = vecMulVec (a i) (v i)) (z : Fin p → ℝ) :
    z ⬝ᵥ (M.Mmat C *ᵥ z)
      = ∑ i, (a i ⬝ᵥ ((C i + (M.Psi i)⁻¹)⁻¹ *ᵥ a i)) * (v i ⬝ᵥ z) ^ 2 := by
  rw [Mmat, sum_mulVec, dotProduct_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← StatFoundations.quad_rect, hA i, vecMulVec_mulVec', mulVec_smul, smul_dotProduct,
    dotProduct_smul, smul_eq_mul, smul_eq_mul]
  ring

/-- **The contraction inequality, rank-one case.** If
`P₀y = Σᵢ Dᵢ(vᵢᵀx)vᵢ` with `0 ≤ Dᵢ ≤ aᵢᵀ(K_i^lo)⁻¹aᵢ`, then
`yᵀP₀y ≤ ρ_hi² xᵀP₀x`. -/
theorem rankOne_contraction (hP0 : M.P0.PosDef) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hC : ∀ i, (Cmin i).PosSemidef) {a : Fin J → Fin q → ℝ} {v : Fin J → Fin p → ℝ}
    (hA : ∀ i, M.A i = vecMulVec (a i) (v i)) {x y : Fin p → ℝ} {D : Fin J → ℝ}
    (hD0 : ∀ i, 0 ≤ D i) (hD1 : ∀ i, D i ≤ a i ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a i))
    (hPy : M.P0 *ᵥ y = ∑ i, (D i * (v i ⬝ᵥ x)) • v i) :
    y ⬝ᵥ (M.P0 *ᵥ y) ≤ M.rhoHi Cmin ^ 2 * (x ⬝ᵥ (M.P0 *ᵥ x)) := by
  have hX0 : 0 ≤ x ⬝ᵥ (M.P0 *ᵥ x) := by
    simpa using hP0.posSemidef.dotProduct_mulVec_nonneg x
  have hQ0 : 0 ≤ y ⬝ᵥ (M.P0 *ᵥ y) := by
    simpa using hP0.posSemidef.dotProduct_mulVec_nonneg y
  -- `yᵀP₀y = Σ Dᵢ(vᵢᵀx)(vᵢᵀy)`
  have hQ : y ⬝ᵥ (M.P0 *ᵥ y) = ∑ i, D i * (v i ⬝ᵥ x) * (v i ⬝ᵥ y) := by
    rw [hPy, dotProduct_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [dotProduct_smul, smul_eq_mul, dotProduct_comm y (v i)]
  -- every admissible `ρ` bounds the quadratic form of `M(C_min)`
  have hMP : ∀ ρ : ℝ, (ρ • M.P0 - M.Mmat Cmin).PosSemidef → ∀ z : Fin p → ℝ,
      z ⬝ᵥ (M.Mmat Cmin *ᵥ z) ≤ ρ * (z ⬝ᵥ (M.P0 *ᵥ z)) := by
    intro ρ hρ z
    have h := hρ.dotProduct_mulVec_nonneg z
    simp only [star_trivial, sub_mulVec, smul_mulVec, dotProduct_sub, dotProduct_smul,
      smul_eq_mul] at h
    linarith
  -- the weighted sums are below the quadratic form of `M(C_min)`
  have hSx : ∑ i, D i * (v i ⬝ᵥ x) ^ 2 ≤ x ⬝ᵥ (M.Mmat Cmin *ᵥ x) := by
    rw [M.quad_Mmat_rankOne Cmin hA x]
    exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (hD1 i) (sq_nonneg _)
  have hSy : ∑ i, D i * (v i ⬝ᵥ y) ^ 2 ≤ y ⬝ᵥ (M.Mmat Cmin *ᵥ y) := by
    rw [M.quad_Mmat_rankOne Cmin hA y]
    exact Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (hD1 i) (sq_nonneg _)
  have hSy0 : 0 ≤ ∑ i, D i * (v i ⬝ᵥ y) ^ 2 :=
    Finset.sum_nonneg fun i _ => mul_nonneg (hD0 i) (sq_nonneg _)
  -- weighted Cauchy–Schwarz
  have hCS : (∑ i, D i * (v i ⬝ᵥ x) * (v i ⬝ᵥ y)) ^ 2
      ≤ (∑ i, D i * (v i ⬝ᵥ x) ^ 2) * ∑ i, D i * (v i ⬝ᵥ y) ^ 2 := by
    have e : ∀ i, √(D i) * √(D i) = D i := fun i => Real.mul_self_sqrt (hD0 i)
    have h := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun i => √(D i) * (v i ⬝ᵥ x))
      (fun i => √(D i) * (v i ⬝ᵥ y))
    have e1 : ∑ i, √(D i) * (v i ⬝ᵥ x) * (√(D i) * (v i ⬝ᵥ y))
        = ∑ i, D i * (v i ⬝ᵥ x) * (v i ⬝ᵥ y) :=
      Finset.sum_congr rfl fun i _ => by linear_combination (v i ⬝ᵥ x) * (v i ⬝ᵥ y) * e i
    have e2 : ∑ i, (√(D i) * (v i ⬝ᵥ x)) ^ 2 = ∑ i, D i * (v i ⬝ᵥ x) ^ 2 :=
      Finset.sum_congr rfl fun i _ => by linear_combination (v i ⬝ᵥ x) ^ 2 * e i
    have e3 : ∑ i, (√(D i) * (v i ⬝ᵥ y)) ^ 2 = ∑ i, D i * (v i ⬝ᵥ y) ^ 2 :=
      Finset.sum_congr rfl fun i _ => by linear_combination (v i ⬝ᵥ y) ^ 2 * e i
    rw [e1, e2, e3] at h
    exact h
  -- the bound for each admissible `ρ`
  have hall : ∀ ρ : ℝ, 0 ≤ ρ → (ρ • M.P0 - M.Mmat Cmin).PosSemidef →
      y ⬝ᵥ (M.P0 *ᵥ y) ≤ ρ ^ 2 * (x ⬝ᵥ (M.P0 *ᵥ x)) := by
    intro ρ hρ hmem
    have hx := hSx.trans (hMP ρ hmem x)
    have hy := hSy.trans (hMP ρ hmem y)
    have h1 : (y ⬝ᵥ (M.P0 *ᵥ y)) ^ 2
        ≤ (ρ * (x ⬝ᵥ (M.P0 *ᵥ x))) * (ρ * (y ⬝ᵥ (M.P0 *ᵥ y))) :=
      calc (y ⬝ᵥ (M.P0 *ᵥ y)) ^ 2 = (∑ i, D i * (v i ⬝ᵥ x) * (v i ⬝ᵥ y)) ^ 2 := by rw [hQ]
        _ ≤ (∑ i, D i * (v i ⬝ᵥ x) ^ 2) * ∑ i, D i * (v i ⬝ᵥ y) ^ 2 := hCS
        _ ≤ _ := mul_le_mul hx hy hSy0 (mul_nonneg hρ hX0)
    rcases hQ0.eq_or_lt with h0 | hpos
    · rw [← h0]
      exact mul_nonneg (sq_nonneg _) hX0
    · have h2 : (y ⬝ᵥ (M.P0 *ᵥ y)) * (y ⬝ᵥ (M.P0 *ᵥ y))
          ≤ (ρ ^ 2 * (x ⬝ᵥ (M.P0 *ᵥ x))) * (y ⬝ᵥ (M.P0 *ᵥ y)) := by nlinarith [h1]
      exact le_of_mul_le_mul_right h2 hpos
  -- pass to the infimum `ρ_hi`
  have hne : (1 : ℝ) ∈ {ρ : ℝ | 0 ≤ ρ ∧ (ρ • M.P0 - M.Mmat Cmin).PosSemidef} :=
    ⟨zero_le_one, M.one_mem hC⟩
  rcases hX0.eq_or_lt with hX | hX
  · have h := hall 1 zero_le_one (M.one_mem hC)
    rw [← hX] at h ⊢
    simpa using h
  · have hsX : 0 < √(x ⬝ᵥ (M.P0 *ᵥ x)) := Real.sqrt_pos.2 hX
    have hle : √(y ⬝ᵥ (M.P0 *ᵥ y)) / √(x ⬝ᵥ (M.P0 *ᵥ x)) ≤ M.rhoHi Cmin := by
      unfold rhoHi rhoG
      refine le_csInf ⟨1, hne⟩ fun ρ hρ => ?_
      rw [div_le_iff₀ hsX]
      calc √(y ⬝ᵥ (M.P0 *ᵥ y)) ≤ √(ρ ^ 2 * (x ⬝ᵥ (M.P0 *ᵥ x))) :=
            Real.sqrt_le_sqrt (hall ρ hρ.1 hρ.2)
        _ = ρ * √(x ⬝ᵥ (M.P0 *ᵥ x)) := by rw [Real.sqrt_mul (sq_nonneg ρ), Real.sqrt_sq hρ.1]
    have h2 : √(y ⬝ᵥ (M.P0 *ᵥ y)) ≤ M.rhoHi Cmin * √(x ⬝ᵥ (M.P0 *ᵥ x)) :=
      (div_le_iff₀ hsX).1 hle
    have h3 := pow_le_pow_left₀ (Real.sqrt_nonneg _) h2 2
    rwa [mul_pow, Real.sq_sqrt hQ0, Real.sq_sqrt hX.le] at h3

/-- **Theorem 3.1(1), the deterministic step, rank-one case.** If every
`Aᵢ = aᵢvᵢᵀ` and two block-1 draws `β, β'` (from `γ, γ'`) satisfy
`aᵢᵀ(βᵢ - β'ᵢ) = Dᵢ vᵢᵀ(γ - γ')` with `0 ≤ Dᵢ ≤ aᵢᵀ(K_i^lo)⁻¹aᵢ`, then the
block-2 means satisfy `‖mean₂β - mean₂β'‖²_{P₀} ≤ ρ_hi² ‖γ - γ'‖²_{P₀}`.
With common block-2 noise, `γ'_new - γ̃'_new = mean₂β - mean₂β'`. -/
theorem rankOne_step (hP0 : M.P0.PosDef) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hC : ∀ i, (Cmin i).PosSemidef) {a : Fin J → Fin q → ℝ} {v : Fin J → Fin p → ℝ}
    (hA : ∀ i, M.A i = vecMulVec (a i) (v i)) {γ γ' : Fin p → ℝ}
    {β β' : Fin J → Fin q → ℝ} {D : Fin J → ℝ} (hD0 : ∀ i, 0 ≤ D i)
    (hD1 : ∀ i, D i ≤ a i ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a i))
    (hΔ : ∀ i, a i ⬝ᵥ (β i - β' i) = D i * (v i ⬝ᵥ (γ - γ'))) :
    (M.mean2 β - M.mean2 β') ⬝ᵥ (M.P0 *ᵥ (M.mean2 β - M.mean2 β'))
      ≤ M.rhoHi Cmin ^ 2 * ((γ - γ') ⬝ᵥ (M.P0 *ᵥ (γ - γ'))) := by
  refine M.rankOne_contraction hP0 hC hA hD0 hD1 ?_
  have hdet : IsUnit M.P0.det := (Matrix.isUnit_iff_isUnit_det _).1 hP0.isUnit
  rw [mean2, mean2, ← mulVec_sub, mulVec_mulVec, mul_nonsing_inv _ hdet, one_mulVec,
    add_sub_add_left_eq_sub, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← mulVec_sub, hA i, vecMulVec_transpose_mulVec, hΔ i]

end Model

end TwoBlockGibbs.LogConcaveGroups
