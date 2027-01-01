module

public import Core27.VarianceAlgebra
public import StatFoundations.Probability.Gaussian.LinearKernel

/-!
# Core 27, Layer 4: the x₁-chain of the two-block Gibbs sampler (Remarks 7 and 13)

Core 27's sampler targets N(μ, Σ) with precision P = Σ⁻¹ in blocks. One sweep
updates x₂ | x₁ ~ N(μ₂ − P₂₂⁻¹P₂₁(x₁ − μ₁), P₂₂⁻¹), then
x₁ | x₂ ~ N(μ₁ − P₁₁⁻¹P₁₂(x₂ − μ₂), P₁₁⁻¹) (Remark 14). Composing the two,
with `W = P₁₁⁻¹`, `M = P₁₂P₂₂⁻¹P₂₁` and `T = W M`, the x₁-marginal of one sweep
(Definition 5) is the affine-Gaussian kernel

    x₁ ↦ N(μ₁ + T(x₁ − μ₁), W + W M W).

**Design (`PLAN.md` §2c, choice A).** The kernel is defined here by this
formula (`gibbsX1`). That it equals the composition of the two block updates
(F6's second part with rectangular matrices, since the blocks can differ in
size) is planned as a separate lemma; that the block updates are the full
conditionals of N(μ, Σ) (F6's first part) is optional. Neither is used by the
bounds, which compare the chain with N(μ₁, Σ₁₁) directly.

Proved here, with no cited assumption:
* `lawX1`: the law of x₁⁽ˡ⁾ from a fixed start x₀ (Definition 6, via the
  measure recursion `lawX1 (l+1) = gibbsX1 ∘ₘ lawX1 l`);
* `covSeq_posSemidef`: Remark 13's covariances are positive semidefinite;
* `remark7`: **Remarks 7 and 13 together**,
  `lawX1 l = N(μ₁ + Tˡ(x₀ − μ₁), covSeq W M l)`, where `covSeq` is Remark 13's
  recursion (Layer 2);
* `lawX1_mean`: the mean after `l` sweeps is `μ₁ + Tˡ(x₀ − μ₁)` (Claim 4's
  mean recursion).

`M` is any positive semidefinite matrix here; Theorem 3 will take
`M = P₁₂P₂₂⁻¹P₁₂ᴴ`.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory Matrix
open StatFoundations

namespace Core27

variable {m : Type*} [Fintype m] [DecidableEq m]

/-- **Definition 5 (by its formula).** The x₁-marginal of one sweep,
`x₁ ↦ N(μ₁ + T(x₁ − μ₁), W + W M W)` with `W = P₁₁⁻¹` and `T = W M`. -/
noncomputable def gibbsX1 (μ₁ : EuclideanSpace ℝ m) (P11 M : Matrix m m ℝ) :
    Kernel (EuclideanSpace ℝ m) (EuclideanSpace ℝ m) :=
  affineGaussKernel (μ₁ - toEuclideanCLM (𝕜 := ℝ) (P11⁻¹ * M) μ₁) (P11⁻¹ * M)
    (P11⁻¹ + P11⁻¹ * M * P11⁻¹)

/-- **Definition 6.** The law of x₁⁽ˡ⁾, started at `x₀`. -/
noncomputable def lawX1 (μ₁ : EuclideanSpace ℝ m) (P11 M : Matrix m m ℝ)
    (x₀ : EuclideanSpace ℝ m) : ℕ → Measure (EuclideanSpace ℝ m)
  | 0 => Measure.dirac x₀
  | l + 1 => gibbsX1 μ₁ P11 M ∘ₘ lawX1 μ₁ P11 M x₀ l

omit [DecidableEq m] in
/-- Remark 13's covariances are positive semidefinite. -/
lemma covSeq_posSemidef {W M : Matrix m m ℝ} (hW : W.PosSemidef) (hM : M.PosSemidef) (l : ℕ) :
    (covSeq W M l).PosSemidef := by
  induction l with
  | zero =>
    show (0 : Matrix m m ℝ).PosSemidef
    exact PosSemidef.zero
  | succ l ih =>
    have h1 : (W * M * W).PosSemidef := by
      have := hM.mul_mul_conjTranspose_same W
      rwa [hW.1.eq] at this
    have h2 : (W * M * covSeq W M l * M * W).PosSemidef := by
      have := ih.mul_mul_conjTranspose_same (W * M)
      rwa [conjTranspose_mul, hM.1.eq, hW.1.eq, ← Matrix.mul_assoc] at this
    show (W + W * M * W + W * M * covSeq W M l * M * W).PosSemidef
    exact (hW.add h1).add h2

/-- **Remarks 7 and 13.** For `P₁₁ ≻ 0` and `M ⪰ 0`, the law of x₁ after `l`
sweeps from `x₀` is normal, `N(μ₁ + Tˡ(x₀ − μ₁), S_l)`, where `T = P₁₁⁻¹M` and
`S_l = covSeq P₁₁⁻¹ M l` follows Remark 13's recursion with `S₀ = 0`. -/
theorem remark7 (μ₁ x₀ : EuclideanSpace ℝ m) {P11 M : Matrix m m ℝ} (hP11 : P11.PosDef)
    (hM : M.PosSemidef) (l : ℕ) :
    lawX1 μ₁ P11 M x₀ l
      = multivariateGaussian (μ₁ + toEuclideanCLM (𝕜 := ℝ) ((P11⁻¹ * M) ^ l) (x₀ - μ₁))
          (covSeq P11⁻¹ M l) := by
  have hW : (P11⁻¹).PosSemidef := hP11.inv.posSemidef
  have hR : (P11⁻¹ + P11⁻¹ * M * P11⁻¹).PosSemidef := by
    have := hM.mul_mul_conjTranspose_same P11⁻¹
    rw [hW.1.eq] at this
    exact hW.add this
  induction l with
  | zero =>
    have h0 : μ₁ + (x₀ - μ₁) = x₀ := by abel
    rw [show lawX1 μ₁ P11 M x₀ 0 = Measure.dirac x₀ from rfl,
      show covSeq P11⁻¹ M 0 = 0 from rfl, pow_zero, map_one, one_apply_eq_self, h0,
      multivariateGaussian_zero_cov]
  | succ l ih =>
    rw [show lawX1 μ₁ P11 M x₀ (l + 1) = gibbsX1 μ₁ P11 M ∘ₘ lawX1 μ₁ P11 M x₀ l from rfl,
      ih, gibbsX1, affineGaussKernel_comp _ _ (covSeq_posSemidef hW hM l) hR]
    congr 1
    · rw [pow_succ', map_mul (toEuclideanCLM (𝕜 := ℝ)) (P11⁻¹ * M) ((P11⁻¹ * M) ^ l),
        mul_apply_eq_comp, map_add (toEuclideanCLM (𝕜 := ℝ) (P11⁻¹ * M))]
      abel
    · rw [show covSeq P11⁻¹ M (l + 1) = P11⁻¹ + P11⁻¹ * M * P11⁻¹
          + P11⁻¹ * M * covSeq P11⁻¹ M l * M * P11⁻¹ from rfl,
        conjTranspose_mul, hM.1.eq, hW.1.eq]
      simp only [Matrix.mul_assoc]
      abel

/-- **The mean after `l` sweeps** (Claim 4's recursion): `μ₁ + Tˡ(x₀ − μ₁)`. -/
theorem lawX1_mean (μ₁ x₀ : EuclideanSpace ℝ m) {P11 M : Matrix m m ℝ} (hP11 : P11.PosDef)
    (hM : M.PosSemidef) (l : ℕ) :
    ∫ x, x ∂(lawX1 μ₁ P11 M x₀ l)
      = μ₁ + toEuclideanCLM (𝕜 := ℝ) ((P11⁻¹ * M) ^ l) (x₀ - μ₁) := by
  rw [remark7 μ₁ x₀ hP11 hM l, integral_id_multivariateGaussian]

end Core27
