# Core 28-S02: Lean build plan

Which Lean file holds each target of `ASSUMPTIONS.md`, and in which order.
Core 27 results are imported from `lean/Core27/`, never restated as
assumptions.

Status: plan only (1 Jan 2027), revised to general properties; the search
algorithm is out of scope (`ASSUMPTIONS.md` §3).

## Files

```
lean/Core28S02/
  ASSUMPTIONS.md, PLAN.md
  RateAccumulation.lean   S1
  Envelope.lean           E1, E5: the bound in the package's terms
  MoreSweeps.lean         G3, E2, E3: invariance, monotone TV, running minimum
  Cost.lean               E6
  Tightness.lean          T1, T2, T3
  JointDraw.lean          G4 (from Stat-Lean), E4
lean/StatFoundations/
  LinearAlgebra/BlockDiagonal.lean      block-diagonal inverse, sandwich sums (S1)
  Probability/TotalVariation/Kernel.lean G1, G2 for kernels
lean/Core28S02.lean       root (not a module): imports, #print axioms
```

## Order

| Round | Targets | Needs | Risk |
|---|---|---|---|
| 1 | S1; E1, E5 | linear algebra; Core 27 | low |
| 2 | G1, G2 (kernels); G3; E2, E3 | `tv_map_le`, `affineGaussKernel_comp` | low to medium |
| 3 | T1, T2 | G1, Lemma 2 machinery, `remark7` | medium |
| 4 | E6, T3 | Corollary 1, an erf₁ lower estimate | medium |
| 5 | G4, E4 | six Stat-Lean files patched to modules | medium (patching) |
| — | S4 | research item | open |

E1–E3 and E5 are the certificate; E4 extends it to the joint draw; T1–T3
say how good the bound is.
