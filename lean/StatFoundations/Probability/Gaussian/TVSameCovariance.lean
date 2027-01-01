module

public import StatFoundations.Probability.Gaussian.OneDim
public import StatFoundations.Probability.Gaussian.Convolution

/-!
# Total variation between normals with a common covariance

Moved from `Core27/Lemma1.lean` (round 2c, 31 Dec 2026).

**The result is classical:** for `Σ ≻ 0`,

    TV(N(μ₁, Σ), N(μ₂, Σ)) = 2Φ(δ/2) − 1,   δ = √((μ₂−μ₁)ᵀ Σ⁻¹ (μ₂−μ₁)).

The usual proof uses the densities: the likelihood ratio depends on `x` only
through `(μ₂−μ₁)ᵀ Σ⁻¹ x`, which reduces the problem to one dimension. Mathlib
has no density for a general `N(μ, Σ)`, so the proof here avoids it:

1. **Whitening** (`tv_map_linear_eq`): TV is unchanged by an invertible
   linear map, so take `Σ = I`.
2. **Lower bound.** Projecting on the unit vector `b` along `m₂ − m₁` gives
   `N(a, 1)` and `N(a + δ, 1)`; data processing gives `TV ≥ TV(N(0,1), N(δ,1))`.
3. **Upper bound.** `N(m₁ + c b, I) = N(m₁, I − bbᵀ) ∗ N(c b, bbᵀ)`, and a
   common convolution factor cannot increase TV.
4. **1-D case** (`OneDim.lean`): `TV(N(0,1), N(δ,1)) = 2Φ(δ/2) − 1`.

`whiten_norm_sq` identifies `‖W d‖²` with `dᵀ Σ⁻¹ d`. Nothing is assumed.
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Set Matrix WithLp
open scoped RealInnerProductSpace

namespace StatFoundations

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- **TV between normals with identity covariance.**
`TV(N(m₁, I), N(m₂, I)) = 2Φ(‖m₂ − m₁‖/2) − 1` (Core 27's Lemma 1 for `Σ = I`). -/
theorem tv_gaussian_id_cov (m₁ m₂ : EuclideanSpace ℝ ι) :
    tv (multivariateGaussian m₁ 1) (multivariateGaussian m₂ 1)
      = 2 * Phi (‖m₂ - m₁‖ / 2) - 1 := by
  set d := m₂ - m₁ with hd
  by_cases hd0 : d = 0
  · have : m₂ = m₁ := by rw [← sub_eq_zero, ← hd, hd0]
    rw [this, tv_self, hd0, norm_zero, zero_div, Phi_zero]
    norm_num
  set δ := ‖d‖ with hδ
  have hδpos : 0 < δ := norm_pos_iff.2 hd0
  obtain ⟨i₀⟩ : Nonempty ι := by
    by_contra hne
    rw [not_nonempty_iff] at hne
    exact hd0 (by ext i; exact isEmptyElim i)
  set b : EuclideanSpace ℝ ι := δ⁻¹ • d with hb
  have hb1 : ‖b‖ = 1 := by
    rw [hb, norm_smul, norm_inv, Real.norm_eq_abs, abs_of_pos hδpos, ← hδ,
      inv_mul_cancel₀ hδpos.ne']
  have hbd : δ • b = d := by rw [hb, smul_smul, mul_inv_cancel₀ hδpos.ne', one_smul]
  -- `b ⬝ᵥ b = 1`
  have hbb : ofLp b ⬝ᵥ ofLp b = 1 := by
    have h := EuclideanSpace.inner_eq_star_dotProduct b b
    rw [real_inner_self_eq_norm_sq, hb1, one_pow, star_trivial] at h
    exact h.symm
  apply le_antisymm
  · -- upper bound
    set B := vecMulVec (ofLp b) (ofLp b) with hB
    have hBh : Bᴴ = B := by
      ext i j
      simp [hB, vecMulVec_apply, mul_comm]
    have hBB : B * B = B := by
      ext i j
      rw [Matrix.mul_apply]
      simp only [hB, vecMulVec_apply]
      calc ∑ k, ofLp b i * ofLp b k * (ofLp b k * ofLp b j)
          = ofLp b i * ofLp b j * ∑ k, ofLp b k * ofLp b k := by
            rw [Finset.mul_sum]
            exact Finset.sum_congr rfl fun k _ => by ring
        _ = ofLp b i * ofLp b j := by
            have : ∑ k, ofLp b k * ofLp b k = 1 := hbb
            rw [this, mul_one]
    have hBpsd : B.PosSemidef := by
      have h := (PosSemidef.one (n := ι) (R := ℝ)).mul_mul_conjTranspose_same B
      rwa [Matrix.mul_one, hBh, hBB] at h
    have hQpsd : (1 - B).PosSemidef := by
      have h := (PosSemidef.one (n := ι) (R := ℝ)).mul_mul_conjTranspose_same (1 - B)
      have e : (1 - B) * 1 * (1 - B)ᴴ = 1 - B := by
        rw [Matrix.mul_one, conjTranspose_sub, conjTranspose_one, hBh, sub_mul, mul_sub,
          mul_sub, hBB]
        simp only [Matrix.one_mul, Matrix.mul_one]
        abel
      rwa [e] at h
    have hsplit : ∀ c : ℝ, multivariateGaussian (m₁ + c • b) 1
        = multivariateGaussian m₁ (1 - B) ∗ (gaussianReal c 1).map (fun s => s • b) := by
      intro c
      rw [← multivariateGaussian_rankOne b i₀ c, ← hB, multivariateGaussian_conv m₁ _ hQpsd hBpsd,
        sub_add_cancel]
    have h0 : multivariateGaussian m₁ 1 = multivariateGaussian (m₁ + (0 : ℝ) • b) 1 := by
      rw [zero_smul, add_zero]
    have h1 : multivariateGaussian m₂ 1 = multivariateGaussian (m₁ + δ • b) 1 := by
      rw [hbd, hd, add_sub_cancel]
    rw [h0, h1, hsplit, hsplit, ← tv_gaussianReal_std hδpos.le]
    calc tv (multivariateGaussian m₁ (1 - B) ∗ (gaussianReal 0 1).map (fun s => s • b))
          (multivariateGaussian m₁ (1 - B) ∗ (gaussianReal δ 1).map (fun s => s • b))
        ≤ tv ((gaussianReal 0 1).map (fun s => s • b))
            ((gaussianReal δ 1).map (fun s => s • b)) := tv_conv_left_le _ _ _
      _ ≤ tv (gaussianReal 0 1) (gaussianReal δ 1) := tv_map_le _ _ (by fun_prop)
  · -- lower bound: project on `b`
    have hproj : ∀ m : EuclideanSpace ℝ ι,
        (multivariateGaussian m 1).map (fun x => ⟪b, x⟫) = gaussianReal ⟪b, m⟫ 1 := by
      intro m
      rw [(measurePreserving_inner_multivariateGaussian (μ := m) PosSemidef.one b).map_eq,
        one_mulVec, hbb, Real.toNNReal_one]
    have hmean : ⟪b, m₂⟫ = ⟪b, m₁⟫ + δ := by
      have : ⟪b, d⟫ = δ := by
        have hδ0 : δ ≠ 0 := hδpos.ne'
        rw [hb, real_inner_smul_left, real_inner_self_eq_norm_sq, ← hδ]
        field_simp
      rw [hd, inner_sub_right] at this
      linarith
    rw [← tv_gaussianReal_std hδpos.le, ← tv_gaussianReal_shift ⟪b, m₁⟫ δ, ← hmean, ← hproj,
      ← hproj]
    exact tv_map_le _ _ (by fun_prop)

/-! ### Lemma 1 for general `Σ` -/

/-- Invertible linear maps leave TV unchanged. -/
theorem tv_map_linear_eq (P Q : Measure (EuclideanSpace ℝ ι)) [IsProbabilityMeasure P]
    [IsProbabilityMeasure Q] {W V : Matrix ι ι ℝ} (hVW : V * W = 1) :
    tv (P.map (toEuclideanCLM (𝕜 := ℝ) W)) (Q.map (toEuclideanCLM (𝕜 := ℝ) W)) = tv P Q := by
  have hid : ⇑(toEuclideanCLM (𝕜 := ℝ) V) ∘ ⇑(toEuclideanCLM (𝕜 := ℝ) W) = id := by
    funext x
    simp only [Function.comp_apply, id_eq]
    rw [← mul_apply_eq_comp, ← map_mul, hVW, map_one, one_apply_eq_self]
  have hback : ∀ R : Measure (EuclideanSpace ℝ ι),
      (R.map (toEuclideanCLM (𝕜 := ℝ) W)).map (toEuclideanCLM (𝕜 := ℝ) V) = R := by
    intro R
    rw [Measure.map_map (toEuclideanCLM (𝕜 := ℝ) V).measurable
      (toEuclideanCLM (𝕜 := ℝ) W).measurable, hid, Measure.map_id]
  apply le_antisymm (tv_map_le _ _ (toEuclideanCLM (𝕜 := ℝ) W).measurable)
  calc tv P Q = tv ((P.map (toEuclideanCLM (𝕜 := ℝ) W)).map (toEuclideanCLM (𝕜 := ℝ) V))
        ((Q.map (toEuclideanCLM (𝕜 := ℝ) W)).map (toEuclideanCLM (𝕜 := ℝ) V)) := by
        rw [hback, hback]
    _ ≤ _ := tv_map_le _ _ (toEuclideanCLM (𝕜 := ℝ) V).measurable

/-- **TV between normals with a common covariance.** For `S ⪰ 0` and `W`
with `W S Wᴴ = 1` and `V W = 1`, `TV(N(μ₁, S), N(μ₂, S)) = 2Φ(δ/2) − 1` with
`δ = ‖W (μ₂ − μ₁)‖`, the Mahalanobis distance (`whiten_norm_sq`).
Core 27's Lemma 1 in Φ form. -/
theorem tv_gaussian_same_cov (μ₁ μ₂ : EuclideanSpace ℝ ι) {S : Matrix ι ι ℝ} (hS : S.PosSemidef)
    {W V : Matrix ι ι ℝ} (hW : W * S * Wᴴ = 1) (hVW : V * W = 1) :
    tv (multivariateGaussian μ₁ S) (multivariateGaussian μ₂ S)
      = 2 * Phi (‖toEuclideanCLM (𝕜 := ℝ) W (μ₂ - μ₁)‖ / 2) - 1 := by
  rw [← tv_map_linear_eq _ _ hVW, multivariateGaussian_map_linear μ₁ hS W,
    multivariateGaussian_map_linear μ₂ hS W, hW, tv_gaussian_id_cov, map_sub]

/-! ### The Mahalanobis distance -/

/-- **The whitened norm is the Mahalanobis norm.** If `W S Wᴴ = 1` and
`V W = 1`, then `‖W d‖² = dᵀ S⁻¹ d`, because `WᴴW = S⁻¹`. -/
theorem whiten_norm_sq (d : EuclideanSpace ℝ ι) {S W V : Matrix ι ι ℝ}
    (hW : W * S * Wᴴ = 1) (hVW : V * W = 1) :
    ‖toEuclideanCLM (𝕜 := ℝ) W d‖ ^ 2 = d ⬝ᵥ S⁻¹ *ᵥ d := by
  have hWV : W * V = 1 := mul_eq_one_comm.1 hVW
  have hSV : S = V * Vᴴ := by
    calc S = (V * W) * S * (V * W)ᴴ := by
          rw [hVW, conjTranspose_one, Matrix.one_mul, Matrix.mul_one]
      _ = V * (W * S * Wᴴ) * Vᴴ := by
          rw [conjTranspose_mul]
          simp only [Matrix.mul_assoc]
      _ = V * Vᴴ := by rw [hW, Matrix.mul_one]
  have hinv : S⁻¹ = Wᴴ * W := by
    apply Matrix.inv_eq_left_inv
    rw [hSV, Matrix.mul_assoc, ← Matrix.mul_assoc W, hWV, Matrix.one_mul, ← conjTranspose_mul,
      hVW, conjTranspose_one]
  rw [hinv, ← inner_toEuclideanCLM, map_mul, mul_apply_eq_comp,
    ← Matrix.star_eq_conjTranspose, map_star, ContinuousLinearMap.star_eq_adjoint,
    ContinuousLinearMap.adjoint_inner_right, real_inner_self_eq_norm_sq]

end StatFoundations
