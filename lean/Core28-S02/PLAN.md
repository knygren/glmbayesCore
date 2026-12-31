# Core 28-S02: Lean build plan

This file says **in which order** the Core 28-S02 results will be
formalized and **which Lean file** will hold each one. The statements and
assumptions are in `ASSUMPTIONS.md` in this folder. Results from Core 27
are imported from `lean/Core27/` (see `lean/Core27/PLAN.md` for its
milestones M1–M5), never restated as assumptions.

Status: plan only (31 Dec 2026).

## Files

```
lean/Core28-S02/
  ASSUMPTIONS.md
  PLAN.md               this file
  Assumptions.lean      G2 as a named Prop (G1 is proved)
  Search.lean           S5(a), S5(b): the doubling-and-bisection search on ℕ
  RateAccumulation.lean S1: P₁₂P₂₂⁻¹P₂₁ = Σⱼ Hⱼᵀ P_b Bⱼ⁻¹ P_b Hⱼ
  Kernels.lean          G1 (data processing, proved); G2 (common kernel)
  HalfStep.lean         S2: the extra sweep certifies the joint draw
  MoreSweeps.lean       S7: TV is nonincreasing in the number of sweeps
  StartAtMean.lean      S3: D₀ = 0 removes the mean term
  Cost.lean             S6: l_for_tv is at most ⌈log(K/tol)/(2 log(1/λ*))⌉
  Monotone.lean         S4 (open): the Theorem 3 bound is nonincreasing in l
  Core28S02.lean        imports everything; #print axioms checks
```

## Order

| Order | Target | Lean file | Needs from Core 27 | Can start |
|---|---|---|---|---|
| 1 | S5(a) the search is sound | `Search.lean` | nothing (ℕ only) | now |
| 2 | S1 computing A without forming P₂₂ | `RateAccumulation.lean` | M2 (`BlockInverse`, `RateMatrix`) | after M2 |
| 3 | G1, G2 | `Kernels.lean` | `TV.lean` (Core 27, Layer 3.1) | after Core 27 Layer 3.1 |
| 4 | S2 the extra sweep | `HalfStep.lean` | Theorem 3 for the bound, and the kernels of `Defs.lean` | after M5 |
| 5 | S7 more sweeps never hurt | `MoreSweeps.lean` | invariance of π under the Gibbs kernel (`GibbsKernel.lean`) | after M5 |
| 6 | S3 starting at the mean | `StartAtMean.lean` | Theorem 3, Corollary 1 | after M5 |
| 7 | S6 cost in 1/tol | `Cost.lean` | Corollary 1 (M1 constants), S5(a) | after M5 |
| 8 | S4 monotone in l; S5(b) the search is minimal | `Monotone.lean`, `Search.lean` | Theorem 3 | research item |

S2, S5(a) and S7 together are what make the package's certificate valid.
They are the priority; S4 affects optimality only.

## Not yet planned

The pilot's D₀ claim (`ASSUMPTIONS.md` §3) will get a plan entry only
after it has been reviewed against the code.
