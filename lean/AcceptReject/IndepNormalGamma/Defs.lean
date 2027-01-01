module

public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Analysis.SpecialFunctions.Exp

/-!
# Core 05: the scalars and the log-marginal (Section 3.1)

Section 3 of Core 05 depends on the data and the priors only through a few
scalars (Section 2.1 and Lemma 1): the eigenvalues `λⱼ ≥ 0` of the
prior-whitened data precision, the whitened scores `tⱼ`, the least-squares
residual sum of squares `R₀ ≥ 0`, the prior parameters `a₀` and `b₀ > 0`,
and the number of observations `n_w`. This file fixes those scalars
(`Data`) and defines, on the log-precision scale `ψ = log τ`:

* `r`: the number of `λⱼ > 0` (the rank of `W^{1/2} X`);
* `c = b₀ + R₀/2`: the rate term's coefficient;
* `peff τ = Σⱼ λⱼ τ / (1 + λⱼ τ)`: the effective number of coefficients;
* `V ψ = (a₀ + n_w/2) ψ - ½ Σⱼ log(1 + λⱼ e^ψ)`: the shape term, and `dV`,
  its derivative `a₀ + (n_w - peff(e^ψ))/2` (Lemma 2(1));
* `w j = tⱼ²/λⱼ` for `λⱼ > 0` and `0` otherwise, the weights of
* `Splus τ = Σ_{λⱼ>0} (tⱼ²/λⱼ) τ/(1 + λⱼ τ)` (Lemma 1(3)), and `dSplus`,
  its derivative (Lemma 1(4));
* `zhat2 = Σ_{λⱼ>0} tⱼ²/λⱼ² = ‖ẑ‖²`;
* `D ψ = -½ S₊(e^ψ)`: the conflict term;
* `ell ψ = V ψ - c e^ψ + D ψ`: the log-marginal of `ψ`, up to a constant
  (Section 3.1).

The link from the data to these scalars (Lemma 1) is Part II of the plan.
Nothing is assumed here: these are definitions.
-/

@[expose] public section

namespace AcceptReject.IndepNormalGamma

/-- The scalars that Section 3 of Core 05 depends on. -/
structure Data where
  /-- The number of coefficients. -/
  p : ℕ
  /-- The eigenvalues `λⱼ` of the prior-whitened data precision. -/
  lam : Fin p → ℝ
  /-- The whitened scores `tⱼ`. -/
  t : Fin p → ℝ
  /-- The least-squares residual sum of squares. -/
  R0 : ℝ
  /-- The prior shape of `τ`. -/
  a0 : ℝ
  /-- The prior rate of `τ`. -/
  b0 : ℝ
  /-- The number of observations the data contribute. -/
  nw : ℝ
  lam_nonneg : ∀ j, 0 ≤ lam j
  R0_nonneg : 0 ≤ R0
  b0_pos : 0 < b0

namespace Data

variable (d : Data)

/-- `r`: the number of positive eigenvalues. -/
noncomputable def r : ℕ := (Finset.univ.filter fun j => 0 < d.lam j).card

/-- The rate term's coefficient `c = b₀ + R₀/2`. -/
noncomputable def c : ℝ := d.b0 + d.R0 / 2

/-- The effective number of coefficients at precision `τ`. -/
noncomputable def peff (τ : ℝ) : ℝ := ∑ j, d.lam j * τ / (1 + d.lam j * τ)

/-- The shape term `V`. -/
noncomputable def V (ψ : ℝ) : ℝ :=
  (d.a0 + d.nw / 2) * ψ - 1 / 2 * ∑ j, Real.log (1 + d.lam j * Real.exp ψ)

/-- The derivative of the shape term (Lemma 2(1)). -/
noncomputable def dV (ψ : ℝ) : ℝ := d.a0 + (d.nw - d.peff (Real.exp ψ)) / 2

/-- The weight `tⱼ²/λⱼ` of coordinate `j` in `S₊` (zero when `λⱼ = 0`). -/
noncomputable def w (j : Fin d.p) : ℝ := if 0 < d.lam j then d.t j ^ 2 / d.lam j else 0

/-- `S₊(τ) = Σ_{λⱼ>0} (tⱼ²/λⱼ) τ/(1 + λⱼ τ)` (Lemma 1(3)). -/
noncomputable def Splus (τ : ℝ) : ℝ := ∑ j, d.w j * (τ / (1 + d.lam j * τ))

/-- `S₊′(τ) = Σ_{λⱼ>0} tⱼ² / (λⱼ (1 + λⱼ τ)²)` (Lemma 1(4)). -/
noncomputable def dSplus (τ : ℝ) : ℝ := ∑ j, d.w j / (1 + d.lam j * τ) ^ 2

/-- `‖ẑ‖² = Σ_{λⱼ>0} tⱼ²/λⱼ²`, the limit of `S₊`. -/
noncomputable def zhat2 : ℝ := ∑ j, d.w j / d.lam j

/-- The conflict term `D(ψ) = -½ S₊(e^ψ)`. -/
noncomputable def D (ψ : ℝ) : ℝ := -(1 / 2) * d.Splus (Real.exp ψ)

/-- The log-marginal of `ψ = log τ`, up to an additive constant:
`ℓ = V - c e^ψ + D` (Section 3.1). -/
noncomputable def ell (ψ : ℝ) : ℝ := d.V ψ - d.c * Real.exp ψ + d.D ψ

/-- **Assumption A**: `a₀ + (n_w - r)/2 > 0`. -/
def AssumptionA : Prop := 0 < d.a0 + (d.nw - d.r) / 2

end Data

end AcceptReject.IndepNormalGamma
