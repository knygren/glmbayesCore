module

public import StatFoundations.Analysis.LogConcave
public import StatFoundations.Analysis.SLCMarginal
public import Mathlib.MeasureTheory.Constructions.Pi
public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
public import Mathlib.Data.Matrix.Block
public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-!
# Saumard and Wellner (2014): marginals of strongly log-concave densities

A. Saumard and J. A. Wellner (2014). Log-concavity and strong
log-concavity: a review. *Statistics Surveys* 8, 45–114.
doi:10.1214/14-SS107. arXiv:1404.5886.

**Theorem 3.8 (preservation of strong log-concavity under
marginalization).** If `p ∈ SLC₂(0, Σ, m + n)` is a density on `ℝ^{m+n}`,
with `x ∈ ℝ^m` kept and `y ∈ ℝ^n` integrated out, then the marginal
`q(x) = ∫ p(x, y) dy` is in `SLC₂(0, Σ₁₁, m)`, where `Σ₁₁` is the block of
`Σ` for the kept coordinates. No smoothness is assumed. Saumard and Wellner
attribute it to Brascamp and Lieb (1976), Theorem 4.3, p. 380, and to Simon
(2011), Theorem 13.13.

**As stated here.** With the precision `P = Σ⁻¹`, `SLC₂(0, Σ, d)` is
`StatFoundations.SLC P` (`p = g · exp(-½ zᵀPz)`, `g` log-concave and
finite). The coordinates are `ι ⊕ κ`: `ι` kept (`x`), `κ` integrated (`y`).
The marginal's precision is `Σ₁₁⁻¹ = ((P⁻¹)₁₁)⁻¹`. The statement adds the
source's standing hypothesis that `p` is a probability density.

**Checked** against the arXiv text of the review (Core 29-S01, Appendix
D.1). The review labels the marginal's dimension inconsistently; the version
here, with `Σ₁₁` the block of the kept coordinates, is the one its proof
supports.

**Status:** proved (`theorem38`), from the Prékopa–Leindler inequality
(Stat-Lean, `AsymptoticStatistics/ForMathlib/PrekopaLeindler.lean`); see
`StatFoundations/Analysis/SLCMarginal.lean`. It was Core 29's E1, a cited
result, until 2 Jan 2027.

**Used in:** Core 29, Lemma A.1 (one-dimensional projections), hence
Lemmas A.2(iii), A.4, A.6, A.7(2), A.8 and Theorem 3.1.
-/

@[expose] public section

open MeasureTheory Matrix StatFoundations
open scoped ENNReal

namespace Literature.SaumardWellner2014

/-- **Saumard and Wellner (2014), Theorem 3.8.** Marginals of strongly
log-concave densities are strongly log-concave, with the marginal
covariance. -/
def Theorem38 : Prop :=
  ∀ (ι κ : Type) [Fintype ι] [Fintype κ] [DecidableEq ι] [DecidableEq κ]
    (P : Matrix (ι ⊕ κ) (ι ⊕ κ) ℝ) (p : ((ι ⊕ κ) → ℝ) → ℝ≥0∞),
    P.PosDef → Measurable p → ∫⁻ z, p z = 1 → SLC P p →
    SLC ((P⁻¹).toBlocks₁₁)⁻¹ fun x : ι → ℝ => ∫⁻ y : κ → ℝ, p (Sum.elim x y)

/-- **Theorem 3.8 holds** (`StatFoundations.slc_marginal`). -/
theorem theorem38 : Theorem38 := by
  intro ι κ _ _ _ _ P p hP hp h1 hslc
  exact StatFoundations.slc_marginal hP hp h1 hslc

end Literature.SaumardWellner2014
