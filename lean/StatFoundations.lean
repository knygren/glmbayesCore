import StatFoundations.Probability.TotalVariation.Basic
import StatFoundations.Probability.Gaussian.Basic
import StatFoundations.Probability.Gaussian.Diagonal
import StatFoundations.LinearAlgebra.Schur
import StatFoundations.LinearAlgebra.Spectral
import StatFoundations.SpecialFunctions.ErfN
import StatFoundations.Probability.Gaussian.ChiLaw
import StatFoundations.Probability.Gaussian.ChiLawProof
import StatFoundations.Probability.Gaussian.OneDim
import StatFoundations.Probability.Gaussian.Convolution
import StatFoundations.Probability.Gaussian.TVSameCovariance
import StatFoundations.Probability.Gaussian.TVSpherical
import StatFoundations.Misc
import StatFoundations.LinearAlgebra.SimultaneousDiag

/-!
# StatFoundations

General results in probability, statistics and linear algebra, proved in
Lean from Mathlib, independent of any one paper. Paper-specific libraries
(`Core27`, later `Core28S02`) import this one; this library never imports
them. See `LIBRARY_SPLIT.md` for what belongs here.

`StatFoundations.Probability.TotalVariation.StatlibBridge` depends on
Statlib and is built separately. `Probability.Gaussian.ChiLawProof` depends
on Stat-Lean (its χ² law) and is part of the main build.
-/
