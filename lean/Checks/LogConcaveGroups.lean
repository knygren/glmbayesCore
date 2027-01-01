import StatFoundations
import TwoBlockGibbs

/-!
# Checks: Core 29 (`TwoBlockGibbs.LogConcaveGroups`)

Imports `TwoBlockGibbs`, which includes `TwoBlockGibbs/LogConcaveGroups/`.
Not a `module`, for the same reason as `Checks/GaussianTarget.lean`: the
`#print axioms` checks then run directly. Each line should show only
`[propext, Classical.choice, Quot.sound]`. Results that use a cited result
from `Literature` take it as an explicit hypothesis, so it does not appear
here as an axiom.
-/

-- General lemmas (StatFoundations)
#print axioms StatFoundations.logConcaveFun_exp_neg
#print axioms StatFoundations.exists_pos_smul_le
#print axioms StatFoundations.sub_inv_add_inv_posSemidef

-- Round 1: measurability of the sampler
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.continuous_ell
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.measurable_block1Dens

-- Round 2: the Gaussian rate
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.Mmat_zero
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.P0_sub_Mmat
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.rhoG_le_one
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_2
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.rhoG_zero_lt_one
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_4
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_4_lt_one
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemma2_11
