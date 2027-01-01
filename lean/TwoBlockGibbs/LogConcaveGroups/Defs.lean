module

public import StatFoundations.Analysis.LogConcave
public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
public import Mathlib.Algebra.BigOperators.Group.Finset.Basic

/-!
# Core 29: the model, the assumptions and the rate quantities

Definitions only (round 1a). Notation as in Core 29, Section 2.

**The model (Section 2.1).** `γ ∈ ℝᵖ`, groups `i = 1, …, J` with
`βᵢ ∈ ℝ^q`:
`γ ~ N(μ_γ, Λ⁻¹)`, `βᵢ | γ ~ N(Hᵢγ, Ψᵢ)`, `p(yᵢ | βᵢ) = e^{ℓᵢ(βᵢ)}`,
with `Ψᵢ ≻ 0` and `Λ ⪰ 0` (`Model`). Derived: `Aᵢ = Ψᵢ⁻¹Hᵢ` (`Model.A`) and
`P₀ = Λ + Σᵢ HᵢᵀΨᵢ⁻¹Hᵢ` (`Model.P0`), the block-2 precision.

**Assumptions.** PP (`Model.PP`: `Λ ≻ 0`), FD (`Model.FD`:
`Σ HᵢᵀΨᵢ⁻¹Hᵢ ≻ 0`), LC (`Model.LC`: each `ℓᵢ` concave), LB and UB
(`Model.LB`, `Model.UB`) through curvature floors and ceilings
(Definition 2.7: `CurvFloor`, `CurvCeiling`).

**The ridge (Definition 2.1).** `ℓᵢ^ω = (1 - ω)ℓᵢ + ω T_{mᵢ}` with
`T_m(b) = ℓ(m) + gᵀ(b - m) - ½(b - m)ᵀC^Q(b - m)` (`taylorQuad`,
`ridgeEll`). The value `ℓ(m)`, the gradient `g` and the curvature `C^Q` are
passed as data: Lemma 2.9 holds for any quadratic with Hessian `-C^Q`, so
no derivatives are needed to state it.

**Rate quantities (Definition 2.10).** `M(C) = Σ Aᵢᵀ(Cᵢ + Ψᵢ⁻¹)⁻¹Aᵢ`
(`Model.Mmat`). Core 29 defines `ρ^G(C) = λ_max(P₀^{-1/2} M(C) P₀^{-1/2})`;
here `ρ^G(C) = inf{ρ ≥ 0 : M(C) ⪯ ρP₀}` (`Model.rhoG`), the same number
when `P₀ ≻ 0`, with no matrix square root. `ρ_hi = ρ^G(C_min)`,
`ρ_lo = sup{ρ ≥ 0 : ρP₀ ⪯ M(C_max)}`, and Condition R is `ρ_hi < 1`.
-/

@[expose] public section

open Matrix

namespace TwoBlockGibbs.LogConcaveGroups

/-- **The hierarchical model of Core 29, Section 2.1.** -/
structure Model (J p q : ℕ) where
  /-- The population design `Hᵢ` (`q × p`). -/
  H : Fin J → Matrix (Fin q) (Fin p) ℝ
  /-- The group covariance `Ψᵢ`. -/
  Psi : Fin J → Matrix (Fin q) (Fin q) ℝ
  /-- The prior precision `Λ` of `γ`. -/
  Lam : Matrix (Fin p) (Fin p) ℝ
  /-- The prior mean `μ_γ`. -/
  muGamma : Fin p → ℝ
  /-- The group log-likelihoods `ℓᵢ`. -/
  ell : Fin J → (Fin q → ℝ) → ℝ
  Psi_posDef : ∀ i, (Psi i).PosDef
  Lam_posSemidef : Lam.PosSemidef

/-- **Curvature floor (Definition 2.7).** `C ⪰ 0` with `ℓ + ½ bᵀCb` concave. -/
def CurvFloor {q : ℕ} (C : Matrix (Fin q) (Fin q) ℝ) (ℓ : (Fin q → ℝ) → ℝ) : Prop :=
  C.PosSemidef ∧ ConcaveOn ℝ Set.univ fun b => ℓ b + 1 / 2 * (b ⬝ᵥ (C *ᵥ b))

/-- **Curvature ceiling (Definition 2.7).** `C ⪰ 0` with `ℓ + ½ bᵀCb` convex. -/
def CurvCeiling {q : ℕ} (C : Matrix (Fin q) (Fin q) ℝ) (ℓ : (Fin q → ℝ) → ℝ) : Prop :=
  C.PosSemidef ∧ ConvexOn ℝ Set.univ fun b => ℓ b + 1 / 2 * (b ⬝ᵥ (C *ᵥ b))

/-- The quadratic `T_m(b) = ℓ(m) + gᵀ(b - m) - ½(b - m)ᵀC^Q(b - m)` of
Definition 2.1, with `ℓ(m)`, `g = ∇ℓ(m)` and `C^Q = -∇²ℓ(m)` as data. -/
noncomputable def taylorQuad {q : ℕ} (ℓm : ℝ) (m g : Fin q → ℝ) (CQ : Matrix (Fin q) (Fin q) ℝ)
    (b : Fin q → ℝ) : ℝ :=
  ℓm + g ⬝ᵥ (b - m) - 1 / 2 * ((b - m) ⬝ᵥ (CQ *ᵥ (b - m)))

/-- **The ridge-modified log-likelihood (Definition 2.1).**
`ℓ^ω = (1 - ω)ℓ + ω T_m`. -/
noncomputable def ridgeEll {q : ℕ} (ω : ℝ) (ℓ : (Fin q → ℝ) → ℝ) (m g : Fin q → ℝ)
    (CQ : Matrix (Fin q) (Fin q) ℝ) (b : Fin q → ℝ) : ℝ :=
  (1 - ω) * ℓ b + ω * taylorQuad (ℓ m) m g CQ b

namespace Model

variable {J p q : ℕ} (M : Model J p q)

/-- `Aᵢ = Ψᵢ⁻¹Hᵢ`: block 1 of group `i` is tilted by `θᵢ = Aᵢγ`. -/
noncomputable def A (i : Fin J) : Matrix (Fin q) (Fin p) ℝ := (M.Psi i)⁻¹ * M.H i

/-- `P₀ = Λ + Σᵢ HᵢᵀΨᵢ⁻¹Hᵢ`, the precision of block 2. -/
noncomputable def P0 : Matrix (Fin p) (Fin p) ℝ :=
  M.Lam + ∑ i, (M.H i)ᵀ * (M.Psi i)⁻¹ * M.H i

/-- **Assumption PP (proper prior).** `Λ ≻ 0`. -/
def PP : Prop := M.Lam.PosDef

/-- **Assumption FD (full-rank population design).** `Σ HᵢᵀΨᵢ⁻¹Hᵢ ≻ 0`. -/
def FD : Prop := (∑ i, (M.H i)ᵀ * (M.Psi i)⁻¹ * M.H i).PosDef

/-- **Assumption LC (log-concave likelihood).** Each `ℓᵢ` is concave. -/
def LC : Prop := ∀ i, ConcaveOn ℝ Set.univ (M.ell i)

/-- **Assumption LB.** Each `C_{i,min}` is a curvature floor for `ℓᵢ`. -/
def LB (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) : Prop := ∀ i, CurvFloor (Cmin i) (M.ell i)

/-- **Assumption UB.** Each `C_{i,max}` is a curvature ceiling for `ℓᵢ`,
with `C_{i,max} ⪰ C_{i,min}`. -/
def UB (Cmin Cmax : Fin J → Matrix (Fin q) (Fin q) ℝ) : Prop :=
  ∀ i, CurvCeiling (Cmax i) (M.ell i) ∧ (Cmax i - Cmin i).PosSemidef

/-- `M(C) = Σᵢ Aᵢᵀ(Cᵢ + Ψᵢ⁻¹)⁻¹Aᵢ` (Definition 2.10). -/
noncomputable def Mmat (C : Fin J → Matrix (Fin q) (Fin q) ℝ) : Matrix (Fin p) (Fin p) ℝ :=
  ∑ i, (M.A i)ᵀ * (C i + (M.Psi i)⁻¹)⁻¹ * M.A i

/-- **The Gaussian rate `ρ^G(C)` (Definition 2.10)**, as the least `ρ ≥ 0`
with `M(C) ⪯ ρP₀`. For `P₀ ≻ 0` this is `λ_max(P₀^{-1/2} M(C) P₀^{-1/2})`. -/
noncomputable def rhoG (C : Fin J → Matrix (Fin q) (Fin q) ℝ) : ℝ :=
  sInf {ρ : ℝ | 0 ≤ ρ ∧ (ρ • M.P0 - M.Mmat C).PosSemidef}

/-- `ρ_hi = ρ^G(C_min)`. -/
noncomputable def rhoHi (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) : ℝ := M.rhoG Cmin

/-- `ρ_lo`, the largest `ρ ≥ 0` with `ρP₀ ⪯ M(C_max)`. For `P₀ ≻ 0` this is
`λ_min(P₀^{-1/2} M(C_max) P₀^{-1/2})`. -/
noncomputable def rhoLo (Cmax : Fin J → Matrix (Fin q) (Fin q) ℝ) : ℝ :=
  sSup {ρ : ℝ | 0 ≤ ρ ∧ (M.Mmat Cmax - ρ • M.P0).PosSemidef}

/-- **Condition R (rate below one).** `ρ_hi < 1`. -/
def ConditionR (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) : Prop := M.rhoHi Cmin < 1

end Model

end TwoBlockGibbs.LogConcaveGroups
