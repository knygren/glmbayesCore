# Core 27 ↔ Lean: item-by-item map

Every numbered item of Core 27, in the vignette's order, with the Lean
declaration that proves it and its status. Use this file to go from a
result in the vignette to its Lean proof, or back.

**Checked against:** `vignettes/Core-27.Rmd` as revised on 1 Jan 2027,
including its section "Corrections to the manuscript's displays"
(glmbayesCore 0.7.0). If Core 27 changes, re-check the rows for the
results that changed.
**Lean:** v4.38.0-rc2, Mathlib `a202af4c`, Stat-Lean `c5092dc`
(see `../lakefile.toml`). Every declaration below depends only on
`propext`, `Classical.choice` and `Quot.sound` (`../Checks/GaussianTarget.lean`).

**Status key:**
- **proved**: as stated in Core 27;
- **proved (corrected)**: proved in the form Core 27 now states, which
  corrects the 2020 manuscript's display;
- **proved (as used)**: the part that later results use is proved; the
  rest is not formalized;
- **not formalized**: no result of the package depends on it.

**Reading the Lean statements:**
- Lean's sums start at `i = 0`: Lean's term `i` is Core 27's term `i + 1`.
  So `dTerm (n - i)` with `chainA a i`, `chainA a (i+1)` is
  erf_{n+1−i} with a_{i−1}, a_i.
- Lean whitens with any `R` with `Rᴴ P₁₁ R = I`, not only P₁₁^{−1/2}.
- `erfConst m` is Remark 2's constant for erf_m (exponent m − 1). The
  vignette's c_m is labelled by the exponent, so c_m = `erfConst (m+1)`.
- The `_core` theorems state a result from the blocks of P alone (with
  `P ≻ 0`); the plain versions take the spectral data as hypotheses.

## Section 1: normal densities

| Core 27 | Lean | File | Status |
|---|---|---|---|
| Definition 1 (erfₙ) | `erfN` | `StatFoundations/SpecialFunctions/ErfN.lean` | proved |
| Remark 1 (Brown's closed forms) | — | — | not formalized (the code checks them numerically) |
| Remark 2 | `remark2`, `remark2_bound` | `Remark2.lean` | proved |
| Remark 3 | `remark3` | `Remark3.lean` | proved (dimension ≥ 1; from Stat-Lean's χ² law) |
| Definition 2 (TV) | `tv` | `StatFoundations/Probability/TotalVariation/Basic.lean` | proved |
| Definition 3, Theorem 1, Claim 1 (KL, Pinsker) | — | — | not formalized (Core 27 does not use this route) |
| Lemma 1 | `lemma1`, `lemma1_mahalanobis` | `Lemma1.lean` | proved (an equality) |
| Remark 4 | `remark4` | `Envelope.lean` | proved (corrected: constant 2/√π) |
| Lemma 2 | `lemma2`, `lemma2_eigen`, `lemma2_core` | `Lemma2.lean` | proved |
| Remark 5 | `remark5` | `Envelope.lean` | proved |
| Theorem 2 | `theorem2`, `theorem2_core` | `Theorem2.lean` | proved |
| Remark 6 | — | — | not formalized (superseded by Remarks 4, 5, 18) |

## Section 2: the two-block Gibbs sampler

| Core 27 | Lean | File | Status |
|---|---|---|---|
| Definition 4 (the two updates) | `upd2`, `upd1` (`upd2_apply`, `upd1_apply`) | `GibbsKernel.lean` | proved (corrected: x₂-update mean uses Σ₂₁Σ₁₁⁻¹) |
| Definition 5 (the x₁ kernel) | `gibbsX1`, `gibbsX1_eq_comp` | `GibbsKernel.lean` | proved |
| Definition 6 (the l-step law) | `lawX1`, `lawX1_succ_sweep` | `GibbsKernel.lean` | proved |
| Remark 7 | `remark7`, `lawX1_mean` | `GibbsKernel.lean` | proved |
| Definition 7 | `GeomErgodic` | `Defs.lean` | proved (corrected: tˡ) |
| Claim 2 | `claim2_contraction`, `claim2_mean`, `T_two_forms` | `Contraction.lean`, `BlockInverse.lean` | proved |
| Remark 8 | `rate_similar_T`, `rate_eigen_mem`, `rate_eigen_mem_of_posDef` | `RateMatrix.lean` | proved |
| Remarks 9, 10 | — | — | not formalized (not used by the bounds) |
| Claim 3 | `covSeq_eq`, `claim3_ratio` | `VarianceAlgebra.lean` | proved |
| Remark 11 | `remark11_eigen` | `VarianceAlgebra.lean` | proved |
| Theorem 3 | `theorem3`, `theorem3_core` | `Theorem3.lean` | proved (aᵢ ascending, l ≥ 1) |
| Corollary 1 | `corollary1`, `corollary1_core`, `theorem3_envelope` | `Corollary1.lean` | proved (corrected: mean-term constant, √((n+1−i)/2)) |
| Geometric ergodicity (end of Corollary 1) | `geomErgodic_core` | `Corollary1.lean` | proved (t = max(λ*, ½)) |

## Proofs section

| Core 27 | Lean | File | Status |
|---|---|---|---|
| Remark 12 | `remark12_schur`, `remark12_offdiag` | `BlockInverse.lean` | proved |
| Remark 13 | `covSeq`, `remark7` | `VarianceAlgebra.lean`, `GibbsKernel.lean` | proved |
| Remark 14 | `upd2_apply`, `upd1_apply` | `GibbsKernel.lean` | proved (as used: the updates are defined by these formulas; that they are the conditionals of N(μ, Σ), F6's first part, is not formalized) |
| Claim 4 | `lawX1_mean` | `GibbsKernel.lean` | proved |
| Remark 15 | — | — | not formalized (not used by the bounds) |
| Remark 16 | `remark4`, `remark5` | `Envelope.lean` | proved (corrected: constant, √((n+1−i)/2)) |
| Remark 17 | `remark17_identity`, `remark17` | `Envelope.lean` | proved (the ratio part; the kᵢ part is not used) |
| Remark 18 | `remark18` | `Envelope.lean` | proved (corrected: constant 2/√π) |

Statements, assumptions and references: `ASSUMPTIONS.md`. Build order and
files: `PLAN.md`.
