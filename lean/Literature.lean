module

public import Literature.SaumardWellner2014
public import Literature.BobkovLedoux2000
public import Literature.Villani2009
public import Literature.Ollivier2009

/-!
# Literature

Results from the literature that our proofs use, each stated as a named
`Prop` in its source's numbering (never as an `axiom`). A result that uses
one takes it as an explicit hypothesis, so `#print axioms` stays at Lean's
standard axioms and every use is visible in the statement. When a cited
result is proved, the proof goes to `StatFoundations` and a theorem proving
the `Prop` is added next to its statement. See `Literature/README.md`.
-/
