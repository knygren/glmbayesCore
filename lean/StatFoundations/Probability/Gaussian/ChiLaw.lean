module

public import StatFoundations.SpecialFunctions.ErfN
public import StatFoundations.Probability.Gaussian.Basic

/-!
# The χ law of a standard normal vector, and ball probabilities

Moved from `Core27/Chi.lean` (31 Dec 2026).

**The χ law** (Core 27's F7) is stated here as the property
`ChiNormLaw ι`: the norm of a standard normal vector on `ℝ^ι` has density `2^{1-n/2} r^{n-1} e^{-r²/2} / Γ(n/2)`, `n = card ι`. This is
the χ² law after `t = r²` (Johnson, Kotz & Balakrishnan 1994, Vol. 1,
Ch. 18). It is stated for the norm because the substitution `r = √2 u`
into the generalized error function is then linear.

Proved here, with no further assumptions:
* `chi_pointwise`, `chi_integral`: `∫₀^α χₙ(r) dr = erfₙ(α/√2)`;
* `multivariateGaussian_ball_of_chiNormLaw`: given `ChiNormLaw ι`, for
  `X ~ N(μ, S)` and any `W` with `W S Wᴴ = 1`,
  `P(‖W (X - μ)‖ ≤ α) = erfₙ(α/√2)` (Core 27's Remark 3).

`ChiNormLawAll` is F7 in every dimension `≥ 1` (moved from
`Core27/Lemma2.lean`, round 2c). Until 31 Dec 2026 F7 was a cited
assumption; `ChiLawProof.lean` now proves `ChiNormLaw` and `ChiNormLawAll`
from Stat-Lean's χ² law and states the ball probabilities unconditionally
(`multivariateGaussian_ball`).
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Set Matrix

namespace StatFoundations

/-- The density of the χ distribution with `n` degrees of freedom, for
`r ≥ 0`: `2^{1-n/2} r^{n-1} e^{-r²/2} / Γ(n/2)`. -/
noncomputable def chiDensity (n : ℕ) (r : ℝ) : ℝ :=
  (2 : ℝ) ^ (1 - (n : ℝ) / 2) * r ^ ((n : ℝ) - 1) * exp (-r ^ 2 / 2) / Gamma ((n : ℝ) / 2)

/-- **F7.** The norm of a standard normal vector on `ℝ^ι` has the χ law with
`n = card ι` degrees of freedom. Proved for `n ≥ 1` as `chiNormLaw` in
`ChiLawProof.lean` (false for `n = 0`; see `ChiNormLawAll`). -/
def ChiNormLaw (ι : Type*) [Fintype ι] : Prop :=
  ∀ α : ℝ, 0 ≤ α →
    (stdGaussian (EuclideanSpace ℝ ι)).real {z | ‖z‖ ≤ α}
      = ∫ r in (0 : ℝ)..α, chiDensity (Fintype.card ι) r

/-- The constant of the substitution `r = √2 u`:
`√2 · 2^{1-n/2} · √2^{n-1} = 2`. -/
lemma chi_const (n : ℕ) :
    √2 * (2 : ℝ) ^ (1 - (n : ℝ) / 2) * √2 ^ ((n : ℝ) - 1) = 2 := by
  have e : √2 = (2 : ℝ) ^ ((1 : ℝ) / 2) := Real.sqrt_eq_rpow 2
  rw [e, ← rpow_mul (by norm_num : (0 : ℝ) ≤ 2), ← rpow_add (by norm_num : (0 : ℝ) < 2),
    ← rpow_add (by norm_num : (0 : ℝ) < 2)]
  conv_rhs => rw [← rpow_one (2 : ℝ)]
  congr 1
  ring

/-- **The substitution identity.** For `u ≥ 0`,
`√2 · χₙ(√2 u) = (2 / Γ(n/2)) · u^{n-1} e^{-u²}`. -/
lemma chi_pointwise (n : ℕ) {u : ℝ} (hu : 0 ≤ u) :
    √2 * chiDensity n (√2 * u) = 2 / Gamma ((n : ℝ) / 2) * erfIntegrand n u := by
  have hp : (√2 * u) ^ ((n : ℝ) - 1) = √2 ^ ((n : ℝ) - 1) * u ^ ((n : ℝ) - 1) :=
    mul_rpow (sqrt_nonneg 2) hu
  have he : -(√2 * u) ^ 2 / 2 = -u ^ (2 : ℝ) := by
    rw [rpow_two, mul_pow, sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]
    ring
  unfold chiDensity erfIntegrand
  rw [hp, he]
  linear_combination (u ^ ((n : ℝ) - 1) * exp (-u ^ (2 : ℝ)) / Gamma ((n : ℝ) / 2)) * chi_const n

/-- **The χ integral in terms of Definition 1.** For `n ≥ 1` and `α ≥ 0`,
`∫₀^α χₙ(r) dr = erfₙ(α/√2)`. -/
theorem chi_integral {n : ℕ} (hn : 1 ≤ n) {α : ℝ} (hα : 0 ≤ α) :
    ∫ r in (0 : ℝ)..α, chiDensity n r = erfN n (α / √2) := by
  have hs : (0 : ℝ) < √2 := by positivity
  have hG : 0 < Gamma ((n : ℝ) / 2) :=
    Gamma_pos_of_pos (div_pos (by linarith [one_le_natCast hn]) two_pos)
  -- substitute `r = √2 u`
  have h1 := intervalIntegral.integral_comp_mul_left (chiDensity n) hs.ne'
    (a := 0) (b := α / √2)
  have hs' : √2 ≠ 0 := hs.ne'
  have hG' : Gamma ((n : ℝ) / 2) ≠ 0 := hG.ne'
  have hb : √2 * (α / √2) = α := by field_simp
  rw [mul_zero, hb] at h1
  have h2 : ∫ r in (0 : ℝ)..α, chiDensity n r
      = ∫ u in (0 : ℝ)..α / √2, √2 * chiDensity n (√2 * u) := by
    rw [intervalIntegral.integral_const_mul, h1, smul_eq_mul, ← mul_assoc,
      mul_inv_cancel₀ hs.ne', one_mul]
  have h3 : ∫ u in (0 : ℝ)..α / √2, √2 * chiDensity n (√2 * u)
      = ∫ u in (0 : ℝ)..α / √2, 2 / Gamma ((n : ℝ) / 2) * erfIntegrand n u := by
    apply intervalIntegral.integral_congr
    intro u hu
    rw [uIcc_of_le (by positivity)] at hu
    exact chi_pointwise n hu.1
  rw [h2, h3, intervalIntegral.integral_const_mul, erfN, erfDen_eq hn]
  field_simp

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- **Ball probabilities of a normal, from the χ law.** Given `ChiNormLaw ι`,
for `X ~ N(μ, S)` and any `W` with `W S Wᴴ = 1`,
`P(‖W (X - μ)‖ ≤ α) = erfₙ(α/√2)`, with `n = card ι ≥ 1` and `α ≥ 0`.
`ChiLawProof.lean` proves `ChiNormLaw` and states this without the hypothesis
(`multivariateGaussian_ball`). -/
theorem multivariateGaussian_ball_of_chiNormLaw (hF7 : ChiNormLaw ι) (hn : 1 ≤ Fintype.card ι) (μ : EuclideanSpace ℝ ι)
    {S : Matrix ι ι ℝ} (hS : S.PosSemidef) {W : Matrix ι ι ℝ} (hW : W * S * Wᴴ = 1)
    {α : ℝ} (hα : 0 ≤ α) :
    (multivariateGaussian μ S).real {x | ‖toEuclideanCLM (𝕜 := ℝ) W (x - μ)‖ ≤ α}
      = erfN (Fintype.card ι) (α / √2) := by
  have hm : Measurable (fun x : EuclideanSpace ℝ ι => toEuclideanCLM (𝕜 := ℝ) W (x - μ)) := by
    fun_prop
  have hset : MeasurableSet {z : EuclideanSpace ℝ ι | ‖z‖ ≤ α} :=
    measurableSet_le measurable_norm measurable_const
  have hpre : {x | ‖toEuclideanCLM (𝕜 := ℝ) W (x - μ)‖ ≤ α}
      = (fun x => toEuclideanCLM (𝕜 := ℝ) W (x - μ)) ⁻¹' {z | ‖z‖ ≤ α} := rfl
  have hstd := hF7 α hα
  simp only [Measure.real] at hstd ⊢
  rw [hpre, ← Measure.map_apply hm hset, multivariateGaussian_whiten μ hS hW, hstd,
    chi_integral hn hα]

/-- **F7 in every dimension `≥ 1`.** Proved as `chiNormLawAll` in
`ChiLawProof.lean`.

The restriction to `1 ≤ card J` is essential: in dimension 0, `ChiNormLaw` is
false (the left side is `1`, while `chiDensity 0` divides by `Γ(0) = 0` in
Mathlib, so the right side is `0`). An earlier version quantified over all
`J`, which made this hypothesis unsatisfiable (corrected 31 Dec 2026). -/
def ChiNormLawAll : Prop := ∀ (J : Type) [Fintype J], 1 ≤ Fintype.card J → ChiNormLaw J

end StatFoundations
