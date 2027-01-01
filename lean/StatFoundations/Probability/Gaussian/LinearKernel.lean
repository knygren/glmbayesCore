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

The same for a rectangular `A` (a kernel from `ℝ^o` to `ℝ^ι`, as for the two
block updates of a Gibbs sweep, whose blocks can differ in size):

* `rectCLM A`: `x ↦ A x` for `A : Matrix ι o ℝ`, as a continuous linear map,
  with `rectCLM_adjoint` (its adjoint is `rectCLM Aᴴ`);
* `multivariateGaussian_map_rect`, `multivariateGaussian_map_affine_rect`:
  F5 for rectangular matrices;
* `affineGaussKernelRect`, `affineGaussKernelRect_apply`,
  `affineGaussKernelRect_comp`: the kernel `x ↦ N(c + A x, R)` from `ℝ^o` to
  `ℝ^ι` and the law it produces from `N(m, S)`.

Nothing is assumed.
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

/-! ### Rectangular matrices -/

section Rect

variable {o : Type*} [Fintype o] [DecidableEq o]

/-- `x ↦ A x` for a rectangular `A : Matrix ι o ℝ`, as a continuous linear map
`ℝ^o → ℝ^ι`. -/
noncomputable def rectCLM (A : Matrix ι o ℝ) : EuclideanSpace ℝ o →L[ℝ] EuclideanSpace ℝ ι :=
  LinearMap.toContinuousLinearMap (Matrix.toEuclideanLin A)

omit [DecidableEq ι] in
@[simp] theorem ofLp_rectCLM (A : Matrix ι o ℝ) (x : EuclideanSpace ℝ o) :
    WithLp.ofLp (rectCLM A x) = A *ᵥ WithLp.ofLp x := rfl

theorem rectCLM_adjoint (A : Matrix ι o ℝ) : (rectCLM A).adjoint = rectCLM Aᴴ := by
  rw [rectCLM, rectCLM, Matrix.toEuclideanLin_conjTranspose_eq_adjoint]
  rfl

/-- **F5 (rectangular linear images).** `A # N(μ, S) = N(A μ, A S Aᴴ)` for `S ⪰ 0`. -/
theorem multivariateGaussian_map_rect (μ : EuclideanSpace ℝ o) {S : Matrix o o ℝ}
    (hS : S.PosSemidef) (A : Matrix ι o ℝ) :
    (multivariateGaussian μ S).map (rectCLM A)
      = multivariateGaussian (rectCLM A μ) (A * S * Aᴴ) := by
  apply IsGaussian.ext
  · show ∫ x, x ∂((multivariateGaussian μ S).map (rectCLM A))
        = ∫ x, x ∂(multivariateGaussian (rectCLM A μ) (A * S * Aᴴ))
    rw [(rectCLM A).integral_id_map IsGaussian.integrable_id,
      integral_id_multivariateGaussian, integral_id_multivariateGaussian]
  · ext u v
    rw [covarianceBilin_map (μ := multivariateGaussian μ S) IsGaussian.memLp_two_id,
      covarianceBilin_multivariateGaussian hS,
      covarianceBilin_multivariateGaussian (hS.mul_mul_conjTranspose_same A), rectCLM_adjoint]
    simp only [ofLp_rectCLM, conjTranspose_eq_transpose_of_trivial, mulVec_transpose,
      ← mulVec_mulVec, dotProduct_mulVec]

/-- **F5 (rectangular affine images).** `x ↦ c + A x` maps N(μ, S) to
N(c + A μ, A S Aᴴ), for `S ⪰ 0`. -/
theorem multivariateGaussian_map_affine_rect (c : EuclideanSpace ℝ ι) (μ : EuclideanSpace ℝ o)
    {S : Matrix o o ℝ} (hS : S.PosSemidef) (A : Matrix ι o ℝ) :
    (multivariateGaussian μ S).map (fun x => c + rectCLM A x)
      = multivariateGaussian (c + rectCLM A μ) (A * S * Aᴴ) := by
  have h : (fun x => c + rectCLM A x) = (fun y => c + y) ∘ (rectCLM A) := rfl
  rw [h, ← Measure.map_map (measurable_const_add c) (by fun_prop),
    multivariateGaussian_map_rect μ hS A, multivariateGaussian_map_const_add]

/-- The affine-Gaussian kernel `x ↦ N(c + A x, R)` from `ℝ^o` to `ℝ^ι`. -/
noncomputable def affineGaussKernelRect (c : EuclideanSpace ℝ ι) (A : Matrix ι o ℝ)
    (R : Matrix ι ι ℝ) : Kernel (EuclideanSpace ℝ o) (EuclideanSpace ℝ ι) :=
  (Kernel.id ×ₖ Kernel.const _ (multivariateGaussian 0 R)).map
    fun p => c + rectCLM A p.1 + p.2

theorem affineGaussKernelRect_apply (c : EuclideanSpace ℝ ι) (A : Matrix ι o ℝ)
    (R : Matrix ι ι ℝ) (x : EuclideanSpace ℝ o) :
    affineGaussKernelRect c A R x = multivariateGaussian (c + rectCLM A x) R := by
  have hf : Measurable fun p : EuclideanSpace ℝ o × EuclideanSpace ℝ ι =>
      c + rectCLM A p.1 + p.2 := by fun_prop
  have h := multivariateGaussian_map_const_add (c + rectCLM A x) 0 R
  rw [add_zero] at h
  rw [affineGaussKernelRect, Kernel.map_apply _ hf, Kernel.prod_apply, Kernel.id_apply,
    Kernel.const_apply, Measure.dirac_prod, Measure.map_map hf measurable_prodMk_left, ← h]
  rfl

/-- **F6, second part, rectangular.** For `S, R ⪰ 0`, the kernel
`x ↦ N(c + A x, R)` applied to `N(m, S)` gives `N(c + A m, A S Aᴴ + R)`. -/
theorem affineGaussKernelRect_comp (c : EuclideanSpace ℝ ι) (m : EuclideanSpace ℝ o)
    {S : Matrix o o ℝ} {R : Matrix ι ι ℝ} (hS : S.PosSemidef) (hR : R.PosSemidef)
    (A : Matrix ι o ℝ) :
    affineGaussKernelRect c A R ∘ₘ multivariateGaussian m S
      = multivariateGaussian (c + rectCLM A m) (A * S * Aᴴ + R) := by
  have hf : Measurable fun p : EuclideanSpace ℝ o × EuclideanSpace ℝ ι =>
      c + rectCLM A p.1 + p.2 := by fun_prop
  have hh : Measurable fun x : EuclideanSpace ℝ o => c + rectCLM A x := by fun_prop
  rw [affineGaussKernelRect, ← Measure.map_comp _ _ hf, ← Measure.compProd_eq_comp_prod,
    Measure.compProd_const]
  have e : (fun p : EuclideanSpace ℝ o × EuclideanSpace ℝ ι => c + rectCLM A p.1 + p.2)
      = (fun p : EuclideanSpace ℝ ι × EuclideanSpace ℝ ι => p.1 + p.2)
        ∘ Prod.map (fun x => c + rectCLM A x) id := rfl
  have hadd : Measurable fun p : EuclideanSpace ℝ ι × EuclideanSpace ℝ ι => p.1 + p.2 :=
    measurable_fst.add measurable_snd
  rw [e, ← Measure.map_map hadd (hh.prodMap measurable_id),
    ← Measure.map_prod_map _ _ hh measurable_id, Measure.map_id,
    multivariateGaussian_map_affine_rect c m hS A]
  have hc := multivariateGaussian_conv (c + rectCLM A m) 0
    (hS.mul_mul_conjTranspose_same A) hR
  rw [add_zero] at hc
  exact hc

end Rect

end StatFoundations
