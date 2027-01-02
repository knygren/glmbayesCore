module

public import TwoBlockGibbs.LogConcaveGroups.Defs
public import TwoBlockGibbs.LogConcaveGroups.Kernel
public import TwoBlockGibbs.LogConcaveGroups.Rate
public import TwoBlockGibbs.LogConcaveGroups.StrongLogConcave
public import TwoBlockGibbs.LogConcaveGroups.Projection
public import TwoBlockGibbs.LogConcaveGroups.Moments
public import TwoBlockGibbs.LogConcaveGroups.Contraction
public import TwoBlockGibbs.LogConcaveGroups.Coupling
public import TwoBlockGibbs.LogConcaveGroups.CoupledKernel
public import TwoBlockGibbs.LogConcaveGroups.SubGaussian
public import TwoBlockGibbs.LogConcaveGroups.Transport
public import TwoBlockGibbs.LogConcaveGroups.GeneralCoupling
public import TwoBlockGibbs.LogConcaveGroups.Smoothing
public import TwoBlockGibbs.LogConcaveGroups.Stationary
public import TwoBlockGibbs.LogConcaveGroups.TotalVariationBound
public import TwoBlockGibbs.LogConcaveGroups.JointSLC
public import TwoBlockGibbs.LogConcaveGroups.MarginalPosterior
public import TwoBlockGibbs.LogConcaveGroups.AdmissibleSet
public import TwoBlockGibbs.LogConcaveGroups.LemmaA8
public import TwoBlockGibbs.LogConcaveGroups.Corollary41
public import TwoBlockGibbs.LogConcaveGroups.Certificate
public import TwoBlockGibbs.LogConcaveGroups.JointMode
public import TwoBlockGibbs.LogConcaveGroups.RandomStart
public import TwoBlockGibbs.LogConcaveGroups.Bias
public import TwoBlockGibbs.LogConcaveGroups.L2Rate
public import TwoBlockGibbs.LogConcaveGroups.Smoothness
public import TwoBlockGibbs.LogConcaveGroups.CramerRao
public import TwoBlockGibbs.LogConcaveGroups.RateLower
public import TwoBlockGibbs.LogConcaveGroups.Corollary48
public import TwoBlockGibbs.LogConcaveGroups.PropositionF3b
public import TwoBlockGibbs.LogConcaveGroups.CorollaryTD

/-!
# Two-block Gibbs samplers with log-concave group likelihoods (Core 29)

`Core-29.Rmd` and its subsections: the ridge-modified model, the contraction
and total-variation bounds of Theorem 3.1, starting values and run lengths
(Section 4), and the distance to the true posterior (Section 5). See
`ASSUMPTIONS.md` and `PLAN.md` in this folder. Cited results are taken from
the `Literature` library as explicit hypotheses.

Imports every file of `TwoBlockGibbs/LogConcaveGroups/`.
-/
