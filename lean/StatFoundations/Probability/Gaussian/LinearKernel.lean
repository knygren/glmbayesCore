module

public import StatFoundations.Probability.Gaussian.Convolution

/-!
# Affine-Gaussian kernels

The Markov kernel `x ↦ N(c + A x, R)` on `ℝ^ι` and the law it produces from a
normal start (the second part of Core 27's F6, proved):

* `affineGaussKernel c A R`: the kernel, built as the image of
  `Kernel.id ×ₖ Kernel.const N(0, R)` under `(x, z) ↦ c + A x + z`, so it is
  measurable by construction; `affineGaussKernel_apply` evaluates it;
* `affineGaussKernel_comp`: for `S, R ⪰ 0`,
  `x ↦ N(c + A x, R)` applied to `N(m, S)` gives `N(c + A m, A S Aᴴ + R)`;
* `multivariateGaussian_zero_cov`: `N(x, 0)` is the point mass at `x`.

`A` is square here (a kernel from `ℝ^ι` to itself), which is all Core 27's
x₁-chain needs. Nothing is assumed.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory Matrix
open scoped RealInnerProductSpace

namespace StatFoundations

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- `N(x, 0)` is the point mass at `x`. -/
theorem multivariateGaussian_zero_cov (μ : EuclideanSpace ℝ ι) :
    multivariateGaussian μ 0 = Measure.dirac μ := by
  apply Measure.ext_of_charFun
  funext t
  rw [charFun_multivariateGaussian PosSemidef.zero, charFun_dirac, zero_mulVec, dotProduct_zero,
    Complex.ofReal_zero, zero_div, sub_zero, real_inner_comm]

/-- The **affine-Gaussian kernel** `x ↦ N(c + A x, R)`. -/
noncomputable def affineGaussKernel (c : EuclideanSpace ℝ ι) (A R : Matrix ι ι ℝ) :
    Kernel (EuclideanSpace ℝ ι) (EuclideanSpace ℝ ι) :=
  (Kernel.id ×ₖ Kernel.const _ (multivariateGaussian 0 R)).map
    fun p => c + toEuclideanCLM (𝕜 := ℝ) A p.1 + p.2

theorem affineGaussKernel_apply (c : EuclideanSpace ℝ ι) (A R : Matrix ι ι ℝ)
    (x : EuclideanSpace ℝ ι) :
    affineGaussKernel c A R x = multivariateGaussian (c + toEuclideanCLM (𝕜 := ℝ) A x) R := by
  have hf : Measurable fun p : EuclideanSpace ℝ ι × EuclideanSpace ℝ ι =>
      c + toEuclideanCLM (𝕜 := ℝ) A p.1 + p.2 := by fun_prop
  have h := multivariateGaussian_map_const_add (c + toEuclideanCLM (𝕜 := ℝ) A x) 0 R
  rw [add_zero] at h
  rw [affineGaussKernel, Kernel.map_apply _ hf, Kernel.prod_apply, Kernel.id_apply,
    Kernel.const_apply, Measure.dirac_prod, Measure.map_map hf measurable_prodMk_left, ← h]
  rfl

/-- **F6, second part (linear-Gaussian kernels).** For `S, R ⪰ 0`, the kernel
`x ↦ N(c + A x, R)` applied to `N(m, S)` gives `N(c + A m, A S Aᴴ + R)`. -/
theorem affineGaussKernel_comp (c m : EuclideanSpace ℝ ι) {S R : Matrix ι ι ℝ}
    (hS : S.PosSemidef) (hR : R.PosSemidef) (A : Matrix ι ι ℝ) :
    affineGaussKernel c A R ∘ₘ multivariateGaussian m S
      = multivariateGaussian (c + toEuclideanCLM (𝕜 := ℝ) A m) (A * S * Aᴴ + R) := by
  have hf : Measurable fun p : EuclideanSpace ℝ ι × EuclideanSpace ℝ ι =>
      c + toEuclideanCLM (𝕜 := ℝ) A p.1 + p.2 := by fun_prop
  have hh : Measurable fun x : EuclideanSpace ℝ ι => c + toEuclideanCLM (𝕜 := ℝ) A x := by
    fun_prop
  rw [affineGaussKernel, ← Measure.map_comp _ _ hf, ← Measure.compProd_eq_comp_prod,
    Measure.compProd_const]
  have e : (fun p : EuclideanSpace ℝ ι × EuclideanSpace ℝ ι =>
      c + toEuclideanCLM (𝕜 := ℝ) A p.1 + p.2)
      = (fun p : EuclideanSpace ℝ ι × EuclideanSpace ℝ ι => p.1 + p.2)
        ∘ Prod.map (fun x => c + toEuclideanCLM (𝕜 := ℝ) A x) id := rfl
  have hadd : Measurable fun p : EuclideanSpace ℝ ι × EuclideanSpace ℝ ι => p.1 + p.2 :=
    measurable_fst.add measurable_snd
  rw [e, ← Measure.map_map hadd (hh.prodMap measurable_id),
    ← Measure.map_prod_map _ _ hh measurable_id, Measure.map_id,
    multivariateGaussian_map_affine c m hS A]
  have hc := multivariateGaussian_conv (c + toEuclideanCLM (𝕜 := ℝ) A m) 0
    (hS.mul_mul_conjTranspose_same A) hR
  rw [add_zero] at hc
  exact hc

end StatFoundations
