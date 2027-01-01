module

public import AcceptReject.IndepNormalGamma.Defs
public import AcceptReject.IndepNormalGamma.Components
public import AcceptReject.IndepNormalGamma.Segments
public import AcceptReject.IndepNormalGamma.Envelope
public import AcceptReject.IndepNormalGamma.Tightness
public import AcceptReject.IndepNormalGamma.GammaPieces
public import AcceptReject.IndepNormalGamma.Mass
public import AcceptReject.IndepNormalGamma.Exactness
public import AcceptReject.IndepNormalGamma.Model
public import AcceptReject.IndepNormalGamma.Composition
public import AcceptReject.IndepNormalGamma.BetaScale

/-!
# Independent normal–gamma regression: exact accept–reject sampling (Core 05)

`Core-05.Rmd`: the log-marginal of the precision, its envelope (valid on
any grid, with second-order loss), exact accept–reject draws of τ, and the
two-step scheme (τ from its marginal, then β | τ ~ N(m(τ), Q(τ)⁻¹)) that
gives the joint posterior. See `ASSUMPTIONS.md` and `PLAN.md` in this folder.

Imports every file of `AcceptReject/IndepNormalGamma/`. The `#print axioms`
checks are in `Checks/IndepNormalGamma.lean`.
-/
