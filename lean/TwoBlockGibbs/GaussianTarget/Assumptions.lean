module

public import TwoBlockGibbs.GaussianTarget.Defs

/-!
# Core 27: assumptions

Originally planned as the home of the cited assumptions as named `Prop`s.
In the event, each cited assumption is defined next to the results that
use it, and most were proved instead (`ASSUMPTIONS.md` §3):

* F1–F5, F8, F9: proved (in `StatFoundations`, or from Mathlib).
* F7: proved, from Stat-Lean's χ² law (`StatFoundations.chiNormLaw`,
  `chiNormLawAll`, in `StatFoundations/Probability/Gaussian/ChiLawProof.lean`).
* F6: cited; to be added with Layer 4 (the Gibbs kernel).

Kept so that Layer 4's cited assumptions have a Core 27 home if they are
specific to the sampler.
-/

@[expose] public section
