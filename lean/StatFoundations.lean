module

public import StatFoundations.Probability.TotalVariation.Basic
public import StatFoundations.Probability.Gaussian.Basic
public import StatFoundations.Probability.Gaussian.Diagonal
public import StatFoundations.LinearAlgebra.Schur
public import StatFoundations.LinearAlgebra.Spectral
public import StatFoundations.SpecialFunctions.ErfN
public import StatFoundations.Probability.Gaussian.ChiLaw
public import StatFoundations.Probability.Gaussian.ChiLawProof
public import StatFoundations.Probability.Gaussian.OneDim
public import StatFoundations.Probability.Gaussian.Convolution
public import StatFoundations.Probability.Gaussian.TVSameCovariance
public import StatFoundations.Probability.Gaussian.TVSpherical
public import StatFoundations.Probability.Gaussian.LinearKernel
public import StatFoundations.Misc
public import StatFoundations.LinearAlgebra.SimultaneousDiag
public import StatFoundations.Analysis.Concave
public import StatFoundations.MeasureTheory.Map
public import StatFoundations.Analysis.LogConcave
public import StatFoundations.LinearAlgebra.Loewner
public import StatFoundations.Analysis.SLCTransform
public import StatFoundations.MeasureTheory.Marginal
public import StatFoundations.Analysis.ConvexGrowth
public import StatFoundations.Analysis.ConvexIBP
public import StatFoundations.Analysis.SecondMoment
public import StatFoundations.Analysis.ScoreIdentity
public import StatFoundations.Analysis.TiltQuantile
public import StatFoundations.Analysis.QuantileLaw
public import StatFoundations.MeasureTheory.PiDensity
public import StatFoundations.Analysis.TiltMGF
public import StatFoundations.Probability.Coupling
public import StatFoundations.Probability.Gibbs
public import StatFoundations.Probability.TotalVariation.Mixture
public import StatFoundations.Probability.Gaussian.Smoothing
public import StatFoundations.Probability.Gaussian.Density
public import StatFoundations.Probability.Gaussian.TVShape
public import StatFoundations.Analysis.LogPartition
public import StatFoundations.Probability.TotalVariation.Tilt
public import StatFoundations.Probability.MarkovRate
public import StatFoundations.Probability.MarkovRateLower
public import StatFoundations.Analysis.ConvexSmooth
public import StatFoundations.Analysis.LogPartitionLower
public import StatFoundations.Analysis.SLCMarginal
public import StatFoundations.Probability.OptimalCoupling
public import StatFoundations.Probability.ProbabilityMeasureBorel
public import StatFoundations.Probability.ProbabilityMeasureSeparable
public import StatFoundations.Probability.MeasurableSelection
public import StatFoundations.Probability.OptimalCouplingSelection
public import StatFoundations.Analysis.LineTaylor

/-!
# StatFoundations

General results in probability, statistics and linear algebra, proved in
Lean from Mathlib, independent of any one paper. The result libraries
(`AcceptReject`, `TwoBlockGibbs`) import this one; this library never
imports them. See `LIBRARY_SPLIT.md` for what belongs here.

`StatFoundations.Probability.TotalVariation.StatlibBridge` depends on
Statlib and is built separately. `Probability.Gaussian.ChiLawProof` depends
on Stat-Lean (its χ² law) and is part of the main build.
-/

@[expose] public section
