module

public import TwoBlockGibbs.GaussianTarget.Defs
public import TwoBlockGibbs.GaussianTarget.Assumptions
public import TwoBlockGibbs.GaussianTarget.Remark2
public import TwoBlockGibbs.GaussianTarget.Envelope
public import TwoBlockGibbs.GaussianTarget.BlockInverse
public import TwoBlockGibbs.GaussianTarget.RateMatrix
public import TwoBlockGibbs.GaussianTarget.VarianceAlgebra
public import TwoBlockGibbs.GaussianTarget.Contraction
public import TwoBlockGibbs.GaussianTarget.Remark3
public import TwoBlockGibbs.GaussianTarget.Lemma1
public import TwoBlockGibbs.GaussianTarget.Lemma2
public import TwoBlockGibbs.GaussianTarget.Theorem2
public import TwoBlockGibbs.GaussianTarget.GibbsKernel
public import TwoBlockGibbs.GaussianTarget.Theorem3
public import TwoBlockGibbs.GaussianTarget.Corollary1

/-!
# Two-block Gibbs samplers for Gaussian targets: total-variation bounds (Core 27)

`Core-27.Rmd` (Nygren 2020): total-variation bounds between normals, the
law of the two-block Gibbs chain, the bound after `l` sweeps (Theorem 3) and
geometric ergodicity (Corollary 1). See `INDEX.md`, `ASSUMPTIONS.md` and
`PLAN.md` in this folder.

Imports every file of `TwoBlockGibbs/GaussianTarget/`. The `#print axioms` checks are in
`Checks/GaussianTarget.lean`.
-/
