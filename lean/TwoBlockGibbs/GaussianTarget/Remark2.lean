module

public import TwoBlockGibbs.GaussianTarget.Defs

/-!
# Core 27, Layer 1: Remark 2

**Remark 2.** For `x₁ ≥ x₂ ≥ 0`, `erfₙ(x₁) - erfₙ(x₂) ≤ (x₁ - x₂) cₙ`, and
`erfₙ(x) ≤ x cₙ`, with
`cₙ = e^{-(n-1)/2}[√((n-1)/2)]^{n-1} / ∫₀^∞ e^{-u²}u^{n-1}du`.

Proved in `StatFoundations/SpecialFunctions/ErfN.lean` as `erfN_sub_le` and
`erfN_le_mul`; restated here under Core 27's names. (Formerly
`TwoBlockGibbs/GaussianTarget/ErfN.lean`.)
-/

@[expose] public section

open StatFoundations

namespace TwoBlockGibbs.GaussianTarget

/-- **Remark 2** (Lipschitz form): for `x₁ ≥ x₂ ≥ 0`,
`erfₙ(x₁) - erfₙ(x₂) ≤ (x₁ - x₂) cₙ`. -/
theorem remark2 {n : ℕ} (hn : 1 ≤ n) {x₁ x₂ : ℝ} (h0 : 0 ≤ x₂) (h12 : x₂ ≤ x₁) :
    erfN n x₁ - erfN n x₂ ≤ (x₁ - x₂) * erfConst n :=
  erfN_sub_le hn h0 h12

/-- **Remark 2** (bound form): `erfₙ(x) ≤ x cₙ` for `x ≥ 0`. -/
theorem remark2_bound {n : ℕ} (hn : 1 ≤ n) {x : ℝ} (hx : 0 ≤ x) :
    erfN n x ≤ x * erfConst n :=
  erfN_le_mul hn hx

end TwoBlockGibbs.GaussianTarget
