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
