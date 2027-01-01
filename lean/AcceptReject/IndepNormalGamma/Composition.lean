module

public import AcceptReject.IndepNormalGamma.Model
public import StatFoundations.Probability.Gaussian.Diagonal
public import Mathlib.Probability.Distributions.Gaussian.Real
public import Mathlib.Probability.Kernel.Composition.WithDensity
public import Mathlib.Probability.Kernel.Composition.MeasureCompProd
public import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
# Core 05, Propositions 1–2 and Theorem 1: the two-step scheme is exact

Work in the prior-whitened coordinates of `AcceptReject/IndepNormalGamma/Model.lean`:
`β = μ₀ + Hz` with `HᵀP₀H = I` and `HᵀAH = diag(λ)`. The map `z ↦ μ₀ + Hz`
is affine with constant Jacobian `|det H|`, so the posterior of `(τ, β)` is
the image of the posterior of `(τ, z)`, and the constant cancels on
normalization.

**The joint density** (`jointDens`) of `(τ, z)`, up to a constant, is

  `τ^{a₀ + n_w/2 - 1} e^{-b₀τ} exp(-½[τ RSS(μ₀ + Hz) + (Hz)ᵀP₀(Hz)])`, `τ > 0`:

the gamma prior on `τ`, the normal prior `N(μ₀, P₀⁻¹)` on `β`, and the
weighted normal likelihood.

**The two steps.**
* `margDens`, the marginal density of `τ` (Proposition 2):
  `τ^{a₀ + n_w/2 - 1} e^{-b₀τ} e^{-S(τ)/2} Πⱼ √(2π/(1 + λⱼτ))`, which is
  `|Q(τ)|^{-1/2}` up to a constant, by Lemma 1(1). `margDens_exp`: on the
  `ψ = log τ` scale it is `(2π)^{p/2} e^{ℓ(ψ)}`, with `ℓ` the log-marginal
  of Part I, so the envelope sampler of Part I draws from it.
* `condKernel`, the conditional law of `z` given `τ` (Proposition 1):
  independent normals `zⱼ ~ N(zⱼ*, (1 + λⱼτ)⁻¹)` (`condKernel_eq_pi`).

**Theorem 1** (`theorem1`): drawing `τ` from the marginal and then `z`
from the conditional gives the joint posterior:
`margDens · Leb ⊗ condKernel = jointDens · Leb`, as measures on
`(0, ∞) × ℝᵖ`. `theorem1_smul`: the same holds after normalizing both sides
by the same constant.

The proof is pointwise (`margDens_mul_condDens`). By Proposition 1
(`complete_square`) the exponent splits into `S(τ)` and
`Σⱼ (1 + λⱼτ)(zⱼ - zⱼ*)²`, and `√(2π/(1 + λⱼτ))` cancels the normalizing
constant of each 1-D normal. The multivariate Gaussian integral (G2) is not
needed: the whitened coordinates reduce everything to Mathlib's 1-D normal
densities. `AcceptReject/IndepNormalGamma/BetaScale.lean` takes Theorem 1 to the `β` scale.
Nothing is assumed.
-/

@[expose] public section

open Matrix Real MeasureTheory ProbabilityTheory
open scoped ENNReal NNReal

namespace AcceptReject.IndepNormalGamma

namespace Model

variable {n p : ℕ} (M : Model n p)

section whitened

variable {H : Matrix (Fin p) (Fin p) ℝ} {lam : Fin p → ℝ}

/-! ### The densities -/

/-- The joint posterior density of `(τ, z)`, up to a constant. -/
noncomputable def jointDens (H : Matrix (Fin p) (Fin p) ℝ) (τ : ℝ) (z : Fin p → ℝ) : ℝ :=
  if 0 < τ then
    τ ^ (M.a0 + M.nw / 2 - 1) * Real.exp (-M.b0 * τ)
      * Real.exp (-(1 / 2) * (τ * M.RSS (M.mu0 + H *ᵥ z) + (H *ᵥ z) ⬝ᵥ (M.P0 *ᵥ (H *ᵥ z))))
  else 0

/-- **Proposition 2.** The marginal density of `τ`, up to the same constant. -/
noncomputable def margDens (H : Matrix (Fin p) (Fin p) ℝ) (lam : Fin p → ℝ) (τ : ℝ) : ℝ :=
  if 0 < τ then
    τ ^ (M.a0 + M.nw / 2 - 1) * Real.exp (-M.b0 * τ) * Real.exp (-(1 / 2) * M.S H lam τ)
      * ∏ j, √(2 * π / (1 + lam j * τ))
  else 0

/-- The conditional variance `(1 + λⱼτ)⁻¹` of `zⱼ`. -/
noncomputable def condVar (lam : Fin p → ℝ) (τ : ℝ) (j : Fin p) : ℝ≥0 :=
  Real.toNNReal (1 + lam j * τ)⁻¹

/-- The conditional density of `z` given `τ`: independent normals
`N(zⱼ*, (1 + λⱼτ)⁻¹)`. -/
noncomputable def condDens (H : Matrix (Fin p) (Fin p) ℝ) (lam : Fin p → ℝ) (τ : ℝ)
    (z : Fin p → ℝ) : ℝ :=
  ∏ j, gaussianPDFReal (M.zstar H lam τ j) (condVar lam τ j) (z j)

/-- **Proposition 1.** The conditional law of `z` given `τ`, as a kernel. -/
noncomputable def condKernel (H : Matrix (Fin p) (Fin p) ℝ) (lam : Fin p → ℝ) :
    Kernel ℝ (Fin p → ℝ) :=
  (Kernel.const ℝ volume).withDensity fun τ z => ENNReal.ofReal (M.condDens H lam τ z)

/-! ### Elementary facts -/

theorem condVar_ne_zero {τ : ℝ} {j : Fin p} (hd : 0 < 1 + lam j * τ) : condVar lam τ j ≠ 0 := by
  rw [condVar, Ne, Real.toNNReal_eq_zero, not_le]
  exact inv_pos.2 hd

/-- The 1-D normal density with variance `d⁻¹`. -/
theorem gaussianPDFReal_prec {d : ℝ} (hd : 0 < d) (m x : ℝ) :
    gaussianPDFReal m (Real.toNNReal d⁻¹) x
      = √(d / (2 * π)) * Real.exp (-(1 / 2) * (d * (x - m) ^ 2)) := by
  rw [gaussianPDFReal, Real.coe_toNNReal', max_eq_left (inv_pos.2 hd).le]
  congr 1
  · rw [← Real.sqrt_inv, mul_inv, inv_inv, div_eq_mul_inv, mul_comm ((2 : ℝ) * π)⁻¹]
  · congr 1
    rw [div_eq_mul_inv, mul_inv, inv_inv]
    ring

theorem margDens_nonneg (τ : ℝ) : 0 ≤ M.margDens H lam τ := by
  rw [margDens]
  split_ifs with h
  · exact mul_nonneg (mul_nonneg (mul_nonneg (Real.rpow_nonneg h.le _) (Real.exp_pos _).le)
      (Real.exp_pos _).le) (Finset.prod_nonneg fun j _ => Real.sqrt_nonneg _)
  · exact le_rfl

theorem measurable_margDens : Measurable fun τ => M.margDens H lam τ := by
  simp only [margDens]
  exact Measurable.ite measurableSet_Ioi (by unfold S; fun_prop) measurable_const

theorem measurable_condDens :
    Measurable fun q : ℝ × (Fin p → ℝ) => M.condDens H lam q.1 q.2 := by
  simp only [condDens, condVar, zstar, gaussianPDFReal, Real.coe_toNNReal']
  fun_prop

theorem measurable_condDensE :
    Measurable (Function.uncurry fun τ z => ENNReal.ofReal (M.condDens H lam τ z)) :=
  M.measurable_condDens.ennreal_ofReal

instance : IsSFiniteKernel (M.condKernel H lam) :=
  Kernel.IsSFiniteKernel.withDensity _ fun _ _ => ENNReal.ofReal_ne_top

/-- **Proposition 1.** Given `τ ≥ 0`, the whitened coordinates are
independent normals `zⱼ ~ N(zⱼ*, (1 + λⱼτ)⁻¹)`. -/
theorem condKernel_eq_pi (h2 : Hᴴ * M.A * H = diagonal lam) {τ : ℝ} (hτ : 0 ≤ τ) :
    M.condKernel H lam τ
      = Measure.pi fun j => gaussianReal (M.zstar H lam τ j) (condVar lam τ j) := by
  have hd : ∀ j, 0 < 1 + lam j * τ := fun j => by
    have := mul_nonneg (M.lam_nonneg h2 j) hτ
    linarith
  rw [condKernel, Kernel.withDensity_apply _ M.measurable_condDensE, Kernel.const_apply,
    StatFoundations.pi_gaussianReal_withDensity_of_ne _ _ fun j => condVar_ne_zero (hd j)]
  rfl

theorem isProbabilityMeasure_condKernel (h2 : Hᴴ * M.A * H = diagonal lam) {τ : ℝ}
    (hτ : 0 ≤ τ) : IsProbabilityMeasure (M.condKernel H lam τ) := by
  rw [M.condKernel_eq_pi h2 hτ]
  infer_instance

/-! ### The factorization -/

/-- **Propositions 1–2, pointwise.** For `τ > 0`, marginal × conditional
= joint. -/
theorem margDens_mul_condDens (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam)
    {τ : ℝ} (hτ : 0 < τ) (z : Fin p → ℝ) :
    M.margDens H lam τ * M.condDens H lam τ z = M.jointDens H τ z := by
  have hd : ∀ j, 0 < 1 + lam j * τ := fun j => by
    have := mul_nonneg (M.lam_nonneg h2 j) hτ.le
    linarith
  have hg : ∀ j, gaussianPDFReal (M.zstar H lam τ j) (condVar lam τ j) (z j)
      = √((1 + lam j * τ) / (2 * π))
        * Real.exp (-(1 / 2) * ((1 + lam j * τ) * (z j - M.zstar H lam τ j) ^ 2)) :=
    fun j => gaussianPDFReal_prec (hd j) _ _
  have hsq : ∀ j, √(2 * π / (1 + lam j * τ)) * √((1 + lam j * τ) / (2 * π)) = 1 := fun j => by
    rw [← Real.sqrt_mul (div_pos Real.two_pi_pos (hd j)).le, div_mul_div_comm,
      mul_comm (2 * π), div_self (mul_pos (hd j) Real.two_pi_pos).ne', Real.sqrt_one]
  have hprod : (∏ j, √(2 * π / (1 + lam j * τ)))
      * ∏ j, (√((1 + lam j * τ) / (2 * π))
        * Real.exp (-(1 / 2) * ((1 + lam j * τ) * (z j - M.zstar H lam τ j) ^ 2)))
      = Real.exp (∑ j, -(1 / 2) * ((1 + lam j * τ) * (z j - M.zstar H lam τ j) ^ 2)) := by
    rw [← Finset.prod_mul_distrib, Real.exp_sum]
    exact Finset.prod_congr rfl fun j _ => by rw [← mul_assoc, hsq j, one_mul]
  have hexp : Real.exp (-(1 / 2) * M.S H lam τ)
      * Real.exp (∑ j, -(1 / 2) * ((1 + lam j * τ) * (z j - M.zstar H lam τ j) ^ 2))
      = Real.exp (-(1 / 2)
        * (∑ j, (1 + lam j * τ) * (z j - M.zstar H lam τ j) ^ 2 + M.S H lam τ)) := by
    rw [← Real.exp_add, ← Finset.mul_sum]
    congr 1
    ring
  simp only [margDens, jointDens, condDens, hτ, ↓reduceIte, hg]
  rw [M.complete_square h1 h2 hτ.le z]
  linear_combination
    (τ ^ (M.a0 + M.nw / 2 - 1) * Real.exp (-M.b0 * τ) * Real.exp (-(1 / 2) * M.S H lam τ))
      * hprod
    + (τ ^ (M.a0 + M.nw / 2 - 1) * Real.exp (-M.b0 * τ)) * hexp

/-- **Proposition 2 on the `ψ` scale.** With `τ = e^ψ` (Jacobian `e^ψ`), the
marginal density is `(2π)^{p/2} e^{ℓ(ψ)}`, with `ℓ` the log-marginal of
Part I. -/
theorem margDens_exp (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam) (ψ : ℝ) :
    M.margDens H lam (Real.exp ψ) * Real.exp ψ
      = (2 * π) ^ ((p : ℝ) / 2) * Real.exp ((M.toData h1 h2).ell ψ) := by
  have hτ := Real.exp_pos ψ
  have hd : ∀ j, 0 < 1 + lam j * Real.exp ψ := fun j => by
    have := mul_nonneg (M.lam_nonneg h2 j) hτ.le
    linarith
  have hsq : ∀ j, √(2 * π / (1 + lam j * Real.exp ψ))
      = Real.exp ((Real.log (2 * π) - Real.log (1 + lam j * Real.exp ψ)) * (1 / 2)) :=
    fun j => by
      rw [Real.sqrt_eq_rpow, Real.rpow_def_of_pos (div_pos Real.two_pi_pos (hd j)),
        Real.log_div Real.two_pi_pos.ne' (hd j).ne']
  simp only [margDens, hτ, ↓reduceIte, hsq]
  rw [← Real.exp_sum, Real.rpow_def_of_pos hτ, Real.log_exp,
    Real.rpow_def_of_pos Real.two_pi_pos, M.ell_eq h1 h2 ψ]
  simp only [← Real.exp_add]
  congr 1
  rw [← Finset.sum_mul, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul]
  ring

/-! ### Theorem 1 -/

/-- **Theorem 1 (exactness of the two-step scheme).** Drawing `τ` from the
marginal of Proposition 2 and then `z` from the conditional of
Proposition 1 gives the joint posterior of `(τ, z)`. -/
theorem theorem1 (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam) :
    (volume.withDensity fun τ => ENNReal.ofReal (M.margDens H lam τ)) ⊗ₘ M.condKernel H lam
      = volume.withDensity fun q : ℝ × (Fin p → ℝ) => ENNReal.ofReal (M.jointDens H q.1 q.2) := by
  have hm : Measurable fun τ => ENNReal.ofReal (M.margDens H lam τ) :=
    M.measurable_margDens.ennreal_ofReal
  have : IsSFiniteKernel ((Kernel.const ℝ (volume : Measure (Fin p → ℝ))).withDensity
      fun τ z => ENNReal.ofReal (M.condDens H lam τ z)) :=
    Kernel.IsSFiniteKernel.withDensity _ fun _ _ => ENNReal.ofReal_ne_top
  rw [condKernel, Measure.withDensity_compProd_withDensity hm M.measurable_condDensE,
    Measure.compProd_const, ← Measure.volume_eq_prod]
  congr 1
  funext q
  rw [← ENNReal.ofReal_mul (M.margDens_nonneg q.1)]
  congr 1
  rcases le_or_gt q.1 0 with hq | hq
  · simp [margDens, jointDens, not_lt.2 hq]
  · exact M.margDens_mul_condDens h1 h2 hq q.2

/-- **Theorem 1, normalized.** Scaling the marginal by a constant (for
example `1/Z`, making it a probability law) scales the joint by the same
constant. -/
theorem theorem1_smul (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam) (c : ℝ≥0∞) :
    (c • volume.withDensity fun τ => ENNReal.ofReal (M.margDens H lam τ)) ⊗ₘ M.condKernel H lam
      = c • volume.withDensity
          fun q : ℝ × (Fin p → ℝ) => ENNReal.ofReal (M.jointDens H q.1 q.2) := by
  rw [Measure.compProd_smul_left, M.theorem1 h1 h2]

end whitened

end Model

end AcceptReject.IndepNormalGamma
