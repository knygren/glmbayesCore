import Core27.Defs
import Core27.Assumptions
import Core27.ErfN
import Core27.Envelope

/-!
# Core 27: root module

Imports every Core 27 file. The `#print axioms` lines check that no result
depends on anything beyond Lean's standard axioms (`propext`,
`Classical.choice`, `Quot.sound`). In particular, they would list
`sorryAx` if a proof were incomplete.

Assumptions from `Core27/ASSUMPTIONS.md` (F2, F5, …) enter as explicit
hypotheses of the theorems that need them, never as axioms. None is used
yet: Layer 1 is self-contained.
-/

#print axioms Core27.remark2
#print axioms Core27.remark4
#print axioms Core27.remark5
#print axioms Core27.remark17_identity
#print axioms Core27.remark17
#print axioms Core27.remark18
