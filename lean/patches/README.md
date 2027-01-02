# Local patches to dependencies

## Statlib: `RadonNikodym.lean` (applied 31 Dec 2026)

Statlib commit `4a1ab5a` (pinned in `lakefile.toml`) targets Mathlib `3b556f8`,
a little older than ours (`a202af4`). One file does not build on our Mathlib:

- File: `.lake/packages/Statlib/Statlib/ForMathlib/MeasureTheory/Measure/Decomposition/RadonNikodym.lean`, line 83.
- Cause: Mathlib's `setLIntegral_eq_zero_iff` no longer takes a `MeasurableSet` argument.
- Change:
  `setLIntegral_eq_zero_iff hs (ν.measurable_rnDeriv _)`
  → `setLIntegral_eq_zero_iff (ν.measurable_rnDeriv _)`

With this change, `lake build StatFoundations.Probability.TotalVariation.StatlibBridge` succeeds (Statlib's TV,
f-divergence and statistical-information files, and the three bridge
theorems). Lake reports "Statlib: repository has local changes"; that is
this patch.

**Re-applying.** `lake update` (with or without `Statlib`) restores
Statlib's original file. To re-apply, copy `patches/Statlib_RadonNikodym.lean`
over the file above, or make the one-line change by hand.

**Retiring it.** When Statlib moves to a Mathlib at or after ours, bump the
Statlib `rev` in `lakefile.toml`, run `lake update Statlib`, and delete this
patch if the build passes without it. Alternatives considered: a fork with
the fix (declined for now), moving our Mathlib pin back, or dropping Statlib.

Only the Statlib files imported by `StatFoundations/Probability/TotalVariation/StatlibBridge.lean` have been
checked. Importing other Statlib files may surface similar one-line breakages.

## Stat-Lean: module headers for the χ² files (applied 31 Dec 2026)

Stat-Lean (commit `c5092dc`, pinned in `lakefile.toml`) does not use the Lean
module system, and Lean refuses to let a `module` file import a non-module
file ("cannot import non-`module` … from `module`"). Our files are modules, and
`StatFoundations/Probability/Gaussian/ChiLawProof.lean` imports Stat-Lean's χ²
law, so the three Stat-Lean files in that import chain are converted to modules:

- `.lake/packages/StatLean/StatLean/MultipleTesting/ForMathlib/GammaMoments.lean`
- `.lake/packages/StatLean/StatLean/MultipleTesting/ForMathlib/GaussianSquareMGF.lean`
- `.lake/packages/StatLean/StatLean/MultipleTesting/ForMathlib/ChiSquared.lean`

Change (header only, the mathematics is unchanged): a `module` line before the
imports, `import` → `public import`, and `@[expose] public section` after the
module docstring, following Mathlib's convention. Each patched copy starts with
a `LOCAL PATCH` comment. The patched copies are in `patches/StatLean/`.

**Re-applying.** `lake update` restores Stat-Lean's original files. To re-apply:

    Copy-Item patches\StatLean\*.lean .lake\packages\StatLean\StatLean\MultipleTesting\ForMathlib\ -Force

**Retiring it.** If Stat-Lean adopts the module system, bump its `rev` and
delete this patch. Importing further Stat-Lean files (for example its Gaussian
conditioning, for Layer 4) will need the same header change for every
Stat-Lean file in their import chains.

## Stat-Lean: module headers for rejection sampling (applied 1 Jan 2027)

Core 05's Theorem 2 (`AcceptReject/IndepNormalGamma/Exactness.lean`) uses Stat-Lean's proof of
accept–reject correctness. The two Stat-Lean files in that import chain are
converted to modules in the same way (header only; in `RejectionSampling.lean`
also the deprecated `Measure.smul_apply` renamed to `smul_apply`, as Mathlib's
deprecation notice says):

- `.lake/packages/StatLean/StatLean/ComputationalStatistics/Core/Defs.lean`
- `.lake/packages/StatLean/StatLean/ComputationalStatistics/MonteCarlo/RejectionSampling.lean`

The patched copies are in `patches/StatLean/ComputationalStatistics/`.

**Re-applying.** After `lake update`:

    Copy-Item patches\StatLean\ComputationalStatistics\Core\Defs.lean .lake\packages\StatLean\StatLean\ComputationalStatistics\Core\ -Force
    Copy-Item patches\StatLean\ComputationalStatistics\MonteCarlo\RejectionSampling.lean .lake\packages\StatLean\StatLean\ComputationalStatistics\MonteCarlo\ -Force

## Stat-Lean: module header for Prékopa–Leindler (applied 2 Jan 2027)

Core 29's E1 (`StatFoundations/Analysis/SLCMarginal.lean`) is proved from
Stat-Lean's Prékopa–Leindler inequality. The file imports only Mathlib, so
it alone is converted to a module, in the same way (header only):

- `.lake/packages/StatLean/StatLean/AsymptoticStatistics/ForMathlib/PrekopaLeindler.lean`

The patched copy is in `patches/StatLean/AsymptoticStatistics/ForMathlib/`.

**Re-applying.** After `lake update`:

    Copy-Item patches\StatLean\AsymptoticStatistics\ForMathlib\PrekopaLeindler.lean .lake\packages\StatLean\StatLean\AsymptoticStatistics\ForMathlib\ -Force
