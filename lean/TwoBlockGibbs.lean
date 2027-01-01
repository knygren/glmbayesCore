module

public import TwoBlockGibbs.GaussianTarget
public import TwoBlockGibbs.LogConcaveGroups

/-!
# TwoBlockGibbs

Convergence of two-block Gibbs samplers. One folder per target or model:
`GaussianTarget/` (Core 27), `LogConcaveGroups/` (Core 29). Shared
machinery goes in `Core/` once a second folder needs it.
-/
