module

public import TwoBlockGibbs.GaussianTarget.VarianceAlgebra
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
formula (`gibbsX1`), and `gibbsX1_eq_comp` proves that it is the composition
of the two block updates `upd2` (x₂ | x₁) and `upd1` (x₁ | x₂), using F6's
second part for rectangular matrices (`affineGaussKernelRect_comp`; the
blocks can differ in size). That these updates are the full conditionals of
N(μ, Σ) (F6's first part, the Gaussian conditioning formula) is a standard
fact not formalized here; it is not used by the bounds, which compare the
chain with N(μ₁, Σ₁₁) directly.

Proved here, with no cited assumption:
* `lawX1`: the law of x₁⁽ˡ⁾ from a fixed start x₀ (Definition 6, via the
  measure recursion `lawX1 (l+1) = gibbsX1 ∘ₘ lawX1 l`);
* `covSeq_posSemidef`: Remark 13's covariances are positive semidefinite;
* `remark7`: **Remarks 7 and 13 together**,
  `lawX1 l = N(μ₁ + Tˡ(x₀ − μ₁), covSeq W M l)`, where `covSeq` is Remark 13's
  recursion (Layer 2);
* `lawX1_mean`: the mean after `l` sweeps is `μ₁ + Tˡ(x₀ − μ₁)` (Claim 4's
  mean recursion);
* `upd2`, `upd1` (with `upd2_apply`, `upd1_apply`): the two block updates;
* `gibbsX1_eq_comp`: `upd1 ∘ₖ upd2 = gibbsX1` for `M = P₁₂P₂₂⁻¹P₁₂ᴴ`, so
  `lawX1_succ_sweep`: `lawX1` is the law of x₁ in the two-block sampler.

`M` is any positive semidefinite matrix here; Theorem 3 will take
`M = P₁₂P₂₂⁻¹P₁₂ᴴ`.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory Matrix
open StatFoundations

namespace TwoBlockGibbs.GaussianTarget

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

/-! ### The two block updates (item 4.1b) -/

section Sweep

variable {q : Type*} [Fintype q] [DecidableEq q]

lemma rectCLM_neg {ι o : Type*} [Fintype ι] [DecidableEq ι] [Fintype o] [DecidableEq o] (A : Matrix ι o ℝ)
    (x : EuclideanSpace ℝ o) : rectCLM (-A) x = -rectCLM A x := by
  apply WithLp.ofLp_injective 2
  simp [neg_mulVec]

/-- **The x₂-update** `x₁ ↦ N(μ₂ − P₂₂⁻¹P₁₂ᴴ(x₁ − μ₁), P₂₂⁻¹)`. -/
noncomputable def upd2 (μ₁ : EuclideanSpace ℝ m) (μ₂ : EuclideanSpace ℝ q)
    (P12 : Matrix m q ℝ) (P22 : Matrix q q ℝ) :
    Kernel (EuclideanSpace ℝ m) (EuclideanSpace ℝ q) :=
  affineGaussKernelRect (μ₂ + rectCLM (P22⁻¹ * P12ᴴ) μ₁) (-(P22⁻¹ * P12ᴴ)) P22⁻¹

/-- **The x₁-update** `x₂ ↦ N(μ₁ − P₁₁⁻¹P₁₂(x₂ − μ₂), P₁₁⁻¹)`. -/
noncomputable def upd1 (μ₁ : EuclideanSpace ℝ m) (μ₂ : EuclideanSpace ℝ q)
    (P11 : Matrix m m ℝ) (P12 : Matrix m q ℝ) :
    Kernel (EuclideanSpace ℝ q) (EuclideanSpace ℝ m) :=
  affineGaussKernelRect (μ₁ + rectCLM (P11⁻¹ * P12) μ₂) (-(P11⁻¹ * P12)) P11⁻¹

theorem upd2_apply (μ₁ : EuclideanSpace ℝ m) (μ₂ : EuclideanSpace ℝ q)
    (P12 : Matrix m q ℝ) (P22 : Matrix q q ℝ) (x₁ : EuclideanSpace ℝ m) :
    upd2 μ₁ μ₂ P12 P22 x₁
      = multivariateGaussian (μ₂ - rectCLM (P22⁻¹ * P12ᴴ) (x₁ - μ₁)) P22⁻¹ := by
  rw [upd2, affineGaussKernelRect_apply, rectCLM_neg, map_sub]
  congr 1
  abel

theorem upd1_apply (μ₁ : EuclideanSpace ℝ m) (μ₂ : EuclideanSpace ℝ q)
    (P11 : Matrix m m ℝ) (P12 : Matrix m q ℝ) (x₂ : EuclideanSpace ℝ q) :
    upd1 μ₁ μ₂ P11 P12 x₂
      = multivariateGaussian (μ₁ - rectCLM (P11⁻¹ * P12) (x₂ - μ₂)) P11⁻¹ := by
  rw [upd1, affineGaussKernelRect_apply, rectCLM_neg, map_sub]
  congr 1
  abel

/-- **Item 4.1b: one sweep.** For `P₁₁, P₂₂ ≻ 0`, updating x₂ | x₁ and then
x₁ | x₂ moves x₁ by `gibbsX1` with `M = P₁₂P₂₂⁻¹P₁₂ᴴ`. -/
theorem gibbsX1_eq_comp (μ₁ : EuclideanSpace ℝ m) (μ₂ : EuclideanSpace ℝ q)
    {P11 : Matrix m m ℝ} {P12 : Matrix m q ℝ} {P22 : Matrix q q ℝ}
    (hP11 : P11.PosDef) (hP22 : P22.PosDef) :
    upd1 μ₁ μ₂ P11 P12 ∘ₖ upd2 μ₁ μ₂ P12 P22 = gibbsX1 μ₁ P11 (P12 * P22⁻¹ * P12ᴴ) := by
  refine Kernel.ext fun x => ?_
  rw [Kernel.comp_apply, upd2, affineGaussKernelRect_apply, upd1,
    affineGaussKernelRect_comp _ _ hP22.inv.posSemidef hP11.inv.posSemidef, gibbsX1,
    affineGaussKernel_apply]
  have hBC : ∀ y, rectCLM (P11⁻¹ * P12) (rectCLM (P22⁻¹ * P12ᴴ) y)
      = toEuclideanCLM (𝕜 := ℝ) (P11⁻¹ * (P12 * P22⁻¹ * P12ᴴ)) y := by
    intro y
    apply WithLp.ofLp_injective 2
    simp only [ofLp_rectCLM, ofLp_toEuclideanCLM, mulVec_mulVec, Matrix.mul_assoc]
  congr 1
  · simp only [rectCLM_neg, map_add, map_neg, hBC]
    abel
  · simp only [conjTranspose_neg, Matrix.neg_mul, Matrix.mul_neg, neg_neg, conjTranspose_mul,
      hP11.isHermitian.inv.eq, Matrix.mul_assoc]
    abel

/-- **`lawX1` is the law of x₁ in the two-block sampler**: each step is one
sweep, the x₂-update followed by the x₁-update. -/
theorem lawX1_succ_sweep (μ₁ x₀ : EuclideanSpace ℝ m) (μ₂ : EuclideanSpace ℝ q)
    {P11 : Matrix m m ℝ} {P12 : Matrix m q ℝ} {P22 : Matrix q q ℝ}
    (hP11 : P11.PosDef) (hP22 : P22.PosDef) (l : ℕ) :
    lawX1 μ₁ P11 (P12 * P22⁻¹ * P12ᴴ) x₀ (l + 1)
      = (upd1 μ₁ μ₂ P11 P12 ∘ₖ upd2 μ₁ μ₂ P12 P22) ∘ₘ lawX1 μ₁ P11 (P12 * P22⁻¹ * P12ᴴ) x₀ l := by
  rw [gibbsX1_eq_comp μ₁ μ₂ hP11 hP22]
  rfl

end Sweep

end TwoBlockGibbs.GaussianTarget
