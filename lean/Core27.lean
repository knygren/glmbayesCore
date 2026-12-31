import Core27.Defs
import Core27.Assumptions
import Core27.ErfN
import Core27.Envelope
import Core27.BlockInverse
import Core27.RateMatrix
import Core27.VarianceAlgebra
import Core27.Contraction

/-!
# Core 27: root module

Imports every Core 27 file. The `#print axioms` lines check that no result
depends on anything beyond Lean's standard axioms (`propext`,
`Classical.choice`, `Quot.sound`). In particular, they would list
`sorryAx` if a proof were incomplete.

Assumptions from `Core27/ASSUMPTIONS.md` (F2, F5, …) enter as explicit
hypotheses of the theorems that need them, never as axioms. None is used
yet: Layers 1 and 2 are self-contained.
-/

#print axioms Core27.remark2
#print axioms Core27.remark4
#print axioms Core27.remark5
#print axioms Core27.remark17_identity
#print axioms Core27.remark17
#print axioms Core27.remark18

-- Layer 2
#print axioms Core27.remark12_schur
#print axioms Core27.remark12_offdiag
#print axioms Core27.T_two_forms
#print axioms Core27.rate_eigen_mem
#print axioms Core27.rate_similar_T
#print axioms Core27.covSeq_eq
#print axioms Core27.claim3_ratio
#print axioms Core27.remark11_eigen
#print axioms Core27.schur_posDef
#print axioms Core27.rate_eigen_mem_of_posDef
#print axioms Core27.claim2_contraction
#print axioms Core27.claim2_mean
