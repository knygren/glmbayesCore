# Upstream: Statlib and Stat-Lean

How this project works with the two statistics libraries it depends on, and
what could go back to them.

## Policy (1 Jan 2027)

1. **Small patches.** When a result we need is in Statlib or Stat-Lean and
   using it takes only simple changes (module headers, a renamed Mathlib
   lemma, a one-line fix), we patch the dependency locally, record the patch
   in `patches/README.md`, and list it below as a candidate issue or pull
   request for that project.
2. **Clear gaps.** When neither library has a result we need, we prove it
   here first, in `StatFoundations` (general results) or in the vignette's
   folder (paper-specific results), and list it below as a candidate
   contribution to whichever library it fits better.

## Candidate issues or pull requests (local patches)

| Library | Change | Why | Local patch |
|---|---|---|---|
| Statlib `4a1ab5a` | `RadonNikodym.lean` line 83: drop the `MeasurableSet` argument of `setLIntegral_eq_zero_iff` | Mathlib changed the lemma's signature | `patches/Statlib_RadonNikodym.lean` |
| Stat-Lean `c5092dc` | Adopt the Lean module system (at least `module` / `public import` / `@[expose] public section` headers) | Module files cannot import non-module files | χ² files; `ComputationalStatistics/Core/Defs.lean`, `MonteCarlo/RejectionSampling.lean` |
| Stat-Lean `c5092dc` | `Measure.smul_apply` → `smul_apply` in `RejectionSampling.lean` (three `simp only` lists) | Deprecated in current Mathlib | as above |

## Candidate contributions (gaps filled here)

| Result | Where here | Fits |
|---|---|---|
| Total variation between Gaussians with the same covariance (exact) and with ordered covariances (the Lemma 2 telescoping bound) | `StatFoundations/Probability/Gaussian/TVSameCovariance.lean`, `TVSpherical.lean` | Stat-Lean (Gaussian models) |
| Affine-Gaussian kernels `x ↦ N(c + Ax, R)`, square and rectangular, and their composition with a Gaussian | `StatFoundations/Probability/Gaussian/LinearKernel.lean` | Stat-Lean (next to its Gaussian conditioning) |
| Sorted simultaneous diagonalization of a PSD and a PD matrix | `StatFoundations/LinearAlgebra/SimultaneousDiag.lean` | Mathlib or Stat-Lean |
| Accept–reject for real densities `0 ≤ f ≤ g` (normalizations handled) | `AcceptReject/IndepNormalGamma/Exactness.lean`, `acceptReject_real` | Stat-Lean (next to its rejection sampling) |
| Truncated-gamma envelope pieces: change of variables and mass | `AcceptReject/IndepNormalGamma/GammaPieces.lean` | Stat-Lean |
