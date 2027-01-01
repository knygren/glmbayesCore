import StatFoundations
import Core05.Defs
import Core05.Components

/-!
# Core 05: root module

Imports every Core 05 file. Not a `module`, for the same reason as
`Core27.lean`: the `#print axioms` checks then run directly. Each line should
show only `[propext, Classical.choice, Quot.sound]`.
-/

-- General lemmas (StatFoundations)
#print axioms StatFoundations.ConcaveOn.le_tangent

-- Lemma 2 (1): the shape term
#print axioms Core05.Data.hasDerivAt_V
#print axioms Core05.Data.V_concave
#print axioms Core05.Data.V_le_tangent
#print axioms Core05.Data.dV_ge
#print axioms Core05.Data.dV_le
#print axioms Core05.Data.dV_pos
#print axioms Core05.Data.V_strictMono

-- Lemma 2 (2): the rate term
#print axioms Core05.Data.c_pos

-- Lemma 2 (3): the conflict term on the τ scale
#print axioms Core05.Data.Splus_zero
#print axioms Core05.Data.Splus_nonneg
#print axioms Core05.Data.Splus_mono
#print axioms Core05.Data.Splus_le_zhat2
#print axioms Core05.Data.hasDerivAt_Splus
#print axioms Core05.Data.Splus_concave
#print axioms Core05.Data.Splus_chord
#print axioms Core05.Data.Splus_line

-- Lemma 2 (4): the conflict term on the ψ scale
#print axioms Core05.Data.D_antitone
#print axioms Core05.Data.D_ge
#print axioms Core05.Data.D_nonpos
