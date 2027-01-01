module

public import AcceptReject.IndepNormalGamma.Segments
public import Mathlib.MeasureTheory.Integral.IntegralEqImproper
public import Mathlib.MeasureTheory.Function.JacobianOneDim
public import Mathlib.Analysis.SpecialFunctions.Gamma.Basic
public import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral

/-!
# Core 05, Lemma 3: the gamma pieces

A piece of the envelope is `U(ψ) = α + κ ψ - ρ e^ψ` (`AcceptReject.IndepNormalGamma.piece`). Write
`gammaKernel α κ ρ τ = e^α τ^{κ-1} e^{-ρτ}` for the corresponding
unnormalized Gamma(κ, ρ) density on the τ scale.

**Lemma 3.**
1. Under `τ = e^ψ`, `e^{U(ψ)} dψ = e^α τ^{κ-1} e^{-ρτ} dτ`: pointwise
   `e^{U(ψ)} = e^ψ · gammaKernel(e^ψ)` (`exp_piece_eq`), and for every
   measurable set `S` of `ψ` values,
   `∫_S e^U dψ = ∫_{exp '' S} gammaKernel dτ` (`setIntegral_exp_piece`):
   the piece on an interval `[a, b)` is the Gamma(κ, ρ) kernel truncated to
   `[e^a, e^b)`.
2. For `κ > 0` and `ρ > 0` the piece has finite mass on the whole line
   (`integrable_exp_piece`), equal to `e^α Γ(κ) ρ^{-κ}`
   (`integral_exp_piece`); so every truncated piece has finite mass, and
   the mass of a piece on `[a, b)` is `e^α Γ(κ) ρ^{-κ}` times the Gamma(κ, ρ)
   probability of `[e^a, e^b)`, which is Core 05's `G(e^b) - G(e^a)`.

Item 3 of Lemma 3 (the draw by inversion, `qgamma`) is a numerical routine
and is not formalized.

Uses Mathlib's change of variables (`integral_comp_exp`,
`integral_image_eq_integral_abs_deriv_smul`), the gamma integral
(`integral_rpow_mul_exp_neg_mul_Ioi`) and its integrability
(`integrableOn_rpow_mul_exp_neg_mul_rpow`). Nothing is assumed.
-/

@[expose] public section

open Real MeasureTheory Set

namespace AcceptReject.IndepNormalGamma

/-- The unnormalized Gamma(κ, ρ) kernel `e^α τ^{κ-1} e^{-ρτ}`. -/
noncomputable def gammaKernel (α κ ρ τ : ℝ) : ℝ := exp α * (τ ^ (κ - 1) * exp (-(ρ * τ)))

/-- **Lemma 3(1)**, pointwise: `e^{U(ψ)} = e^ψ · gammaKernel(e^ψ)`. -/
theorem exp_piece_eq (α κ ρ x : ℝ) :
    exp (piece α κ ρ x) = exp x * gammaKernel α κ ρ (exp x) := by
  unfold piece gammaKernel
  rw [← Real.exp_mul, ← Real.exp_add, ← Real.exp_add, ← Real.exp_add]
  congr 1
  ring

theorem continuous_piece (α κ ρ : ℝ) : Continuous (fun ψ => piece α κ ρ ψ) := by
  unfold piece
  fun_prop

theorem integrableOn_gammaKernel {α κ ρ : ℝ} (hκ : 0 < κ) (hρ : 0 < ρ) :
    IntegrableOn (gammaKernel α κ ρ) (Ioi 0) := by
  have h0 := integrableOn_rpow_mul_exp_neg_mul_rpow (s := κ - 1) (p := 1) (b := ρ)
    (by linarith) one_pos hρ
  have h1 : IntegrableOn (fun τ : ℝ => exp α * (τ ^ (κ - 1) * exp (-ρ * τ ^ (1 : ℝ)))) (Ioi 0) :=
    Integrable.const_mul h0 (exp α)
  refine h1.congr_fun (fun τ _ => ?_) measurableSet_Ioi
  simp only [gammaKernel, Real.rpow_one, neg_mul]

/-- **Lemma 3(2)**: for `κ, ρ > 0` a piece has finite mass on the whole
line. -/
theorem integrable_exp_piece {α κ ρ : ℝ} (hκ : 0 < κ) (hρ : 0 < ρ) :
    Integrable (fun x => exp (piece α κ ρ x)) := by
  have h := (integrable_comp_exp (gammaKernel α κ ρ)).2 (integrableOn_gammaKernel hκ hρ)
  refine h.congr (ae_of_all _ fun x => ?_)
  simp only [smul_eq_mul]
  rw [exp_piece_eq]

/-- **Lemma 3(2)**: the mass of a piece on the whole line is
`e^α Γ(κ) ρ^{-κ}`. -/
theorem integral_exp_piece {α κ ρ : ℝ} (hκ : 0 < κ) (hρ : 0 < ρ) :
    ∫ x, exp (piece α κ ρ x) = exp α * ((1 / ρ) ^ κ * Gamma κ) := by
  have e : (fun x => exp (piece α κ ρ x)) = fun x => exp x • gammaKernel α κ ρ (exp x) :=
    funext fun x => by rw [smul_eq_mul, exp_piece_eq]
  rw [e, integral_comp_exp]
  simp only [gammaKernel]
  rw [integral_const_mul, integral_rpow_mul_exp_neg_mul_Ioi hκ hρ]

/-- **Lemma 3(1)–(2)**: on any measurable set `S` of `ψ` values, the mass of
a piece is the mass of the Gamma kernel on `exp '' S` (for `S = [a, b)`,
the kernel truncated to `[e^a, e^b)`). -/
theorem setIntegral_exp_piece (α κ ρ : ℝ) {S : Set ℝ} (hS : MeasurableSet S) :
    ∫ x in S, exp (piece α κ ρ x) = ∫ τ in exp '' S, gammaKernel α κ ρ τ := by
  rw [integral_image_eq_integral_abs_deriv_smul hS
    (fun x _ => (hasDerivAt_exp x).hasDerivWithinAt) exp_injective.injOn]
  refine setIntegral_congr_fun hS (fun x _ => ?_)
  simp only [abs_of_pos (exp_pos x), smul_eq_mul]
  rw [exp_piece_eq]

end AcceptReject.IndepNormalGamma
