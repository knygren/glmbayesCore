import StatFoundations
import TwoBlockGibbs

/-!
# Checks: Core 27 (`TwoBlockGibbs.GaussianTarget`)

Imports `TwoBlockGibbs` (which includes `TwoBlockGibbs/GaussianTarget/`).
Deliberately **not** a `module`: under the module system, the proofs of
imported theorems are not loaded, so `#print axioms` would start a separate
`lake collect-axioms` process that reloads all of Mathlib's private data,
which is very slow, especially during `lake build`. A non-module file loads
everything, so the checks run directly. It imports only our own modules (not
Mathlib directly), so Lake's module-system warning does not apply. The
`#print axioms` lines check that no result depends on anything beyond Lean's
standard axioms (`propext`, `Classical.choice`, `Quot.sound`). In
particular, they would list `sorryAx` if a proof were incomplete.

Cited assumptions from `TwoBlockGibbs/GaussianTarget/ASSUMPTIONS.md` would
enter as explicit hypotheses of the theorems that need them, never as
axioms. Through Layer 3 there are none: F1–F5, F8 and F9 are proved from
Mathlib, and F7 (the χ law) from Stat-Lean's χ² law (`chiNormLaw`, 31 Dec
2026).

General results are in the `StatFoundations` library (imported first); their
`#print axioms` lines carry the `StatFoundations.` prefix and are grouped by
the round of `LIBRARY_SPLIT.md` that moved them.
-/


#print axioms TwoBlockGibbs.GaussianTarget.remark2
#print axioms TwoBlockGibbs.GaussianTarget.remark4
#print axioms TwoBlockGibbs.GaussianTarget.remark5
#print axioms TwoBlockGibbs.GaussianTarget.remark17_identity
#print axioms TwoBlockGibbs.GaussianTarget.remark17
#print axioms TwoBlockGibbs.GaussianTarget.remark18

-- Layer 2
#print axioms TwoBlockGibbs.GaussianTarget.remark12_schur
#print axioms TwoBlockGibbs.GaussianTarget.remark12_offdiag
#print axioms TwoBlockGibbs.GaussianTarget.T_two_forms
#print axioms TwoBlockGibbs.GaussianTarget.rate_eigen_mem
#print axioms TwoBlockGibbs.GaussianTarget.rate_similar_T
#print axioms TwoBlockGibbs.GaussianTarget.covSeq_eq
#print axioms TwoBlockGibbs.GaussianTarget.claim3_ratio
#print axioms TwoBlockGibbs.GaussianTarget.remark11_eigen
#print axioms StatFoundations.schur_posDef
#print axioms TwoBlockGibbs.GaussianTarget.rate_eigen_mem_of_posDef
#print axioms TwoBlockGibbs.GaussianTarget.claim2_contraction
#print axioms TwoBlockGibbs.GaussianTarget.claim2_mean

-- Layer 3: total variation (F1-F4, G1, all proved)
#print axioms StatFoundations.tv_eq_of_isHahn
#print axioms StatFoundations.tv_eq_half_tvDist
#print axioms StatFoundations.tv_triangle
#print axioms StatFoundations.tv_le_one
#print axioms StatFoundations.tv_map_le
#print axioms StatFoundations.tv_map_equiv
#print axioms StatFoundations.tv_prod_right
#print axioms StatFoundations.tv_prod_left
#print axioms StatFoundations.scheffe
#print axioms StatFoundations.scheffe'

-- Layer 3: Gaussian facts (F5, F9, all proved)
#print axioms StatFoundations.multivariateGaussian_map_linear
#print axioms StatFoundations.multivariateGaussian_map_const_add
#print axioms StatFoundations.multivariateGaussian_map_affine
#print axioms StatFoundations.multivariateGaussian_whiten
#print axioms StatFoundations.Phi_neg

-- Layer 3: Remark 3 (no cited assumption)
#print axioms StatFoundations.chi_const
#print axioms StatFoundations.chi_pointwise
#print axioms StatFoundations.chi_integral
#print axioms TwoBlockGibbs.GaussianTarget.remark3

-- Layer 3: Lemma 1 (milestone M3; no cited assumption)
#print axioms TwoBlockGibbs.GaussianTarget.lemma1_std
#print axioms TwoBlockGibbs.GaussianTarget.lemma1_Phi
#print axioms TwoBlockGibbs.GaussianTarget.lemma1
#print axioms TwoBlockGibbs.GaussianTarget.lemma1_mahalanobis

-- Layer 3: diagonal normals, for Lemma 2 (all proved)
#print axioms StatFoundations.multivariateGaussian_diagonal
#print axioms StatFoundations.tv_pi_eq_subtype
#print axioms StatFoundations.tv_diagonal_block
#print axioms StatFoundations.pi_withDensity_ofReal
#print axioms StatFoundations.pi_gaussianReal_withDensity

-- Layer 3: Lemma 2 (no cited assumption)
#print axioms TwoBlockGibbs.GaussianTarget.tv_block
#print axioms TwoBlockGibbs.GaussianTarget.tv_chain_step
#print axioms TwoBlockGibbs.GaussianTarget.lemma2_diag
#print axioms TwoBlockGibbs.GaussianTarget.lemma2

-- Layer 3: Theorem 2 (milestone M4; no cited assumption)
#print axioms TwoBlockGibbs.GaussianTarget.theorem2

-- Layer 3: simultaneous diagonalization (F8, from Mathlib) and Core 27's statements
#print axioms TwoBlockGibbs.GaussianTarget.lemma2_eigen
#print axioms TwoBlockGibbs.GaussianTarget.lemma2_core
#print axioms TwoBlockGibbs.GaussianTarget.theorem2_core

-- StatFoundations linear algebra (phase 2a)
#print axioms StatFoundations.blockInv_schur
#print axioms StatFoundations.blockInv_offdiag
#print axioms StatFoundations.inv_eq_of_whitening
#print axioms StatFoundations.pow_mulVec_eigen
#print axioms StatFoundations.dot_eq_sum_eigen
#print axioms StatFoundations.quad_conj
#print axioms StatFoundations.conj_pow

-- StatFoundations special functions and the χ law (phase 2b)
#print axioms StatFoundations.erfDen_eq
#print axioms StatFoundations.erfN_mono
#print axioms StatFoundations.erfN_sub_le
#print axioms StatFoundations.erfN_le_mul
#print axioms StatFoundations.multivariateGaussian_ball

-- StatFoundations Gaussian total variation (phase 2c)
#print axioms StatFoundations.tv_gaussianReal_std
#print axioms StatFoundations.tv_gaussianReal_shift
#print axioms StatFoundations.two_Phi_sub_one
#print axioms StatFoundations.multivariateGaussian_conv
#print axioms StatFoundations.multivariateGaussian_rankOne
#print axioms StatFoundations.tv_conv_left_le
#print axioms StatFoundations.tv_telescope
#print axioms StatFoundations.tv_map_linear_eq
#print axioms StatFoundations.tv_gaussian_id_cov
#print axioms StatFoundations.tv_gaussian_same_cov
#print axioms StatFoundations.whiten_norm_sq
#print axioms StatFoundations.dens_le_iff
#print axioms StatFoundations.pi_gaussian_ball
#print axioms StatFoundations.tv_pi_gaussianReal
#print axioms StatFoundations.card_block

-- StatFoundations simultaneous diagonalization (phase 2d)
#print axioms StatFoundations.herm_diag
#print axioms StatFoundations.exists_whitening
#print axioms StatFoundations.exists_simultaneous_diag
#print axioms StatFoundations.simul_le_one
#print axioms StatFoundations.simul_charpoly
#print axioms StatFoundations.exists_sorted_simultaneous_diag
#print axioms StatFoundations.runMax_eq

-- F7 proved from Stat-Lean's chi-squared law
#print axioms StatFoundations.map_normSq_stdGaussian
#print axioms StatFoundations.chiNormLaw
#print axioms StatFoundations.chiNormLawAll
#print axioms StatFoundations.multivariateGaussian_ball_of_chiNormLaw

-- Layer 4 (M5a): affine-Gaussian kernels and the law of the x₁-chain
#print axioms StatFoundations.multivariateGaussian_zero_cov
#print axioms StatFoundations.affineGaussKernel_apply
#print axioms StatFoundations.affineGaussKernel_comp
#print axioms TwoBlockGibbs.GaussianTarget.covSeq_posSemidef
#print axioms TwoBlockGibbs.GaussianTarget.remark7
#print axioms TwoBlockGibbs.GaussianTarget.lawX1_mean

-- Layer 4 (M5b): Theorem 3
#print axioms TwoBlockGibbs.GaussianTarget.conj_pow_orth
#print axioms TwoBlockGibbs.GaussianTarget.theorem3
#print axioms StatFoundations.exists_sorted_eigen
#print axioms TwoBlockGibbs.GaussianTarget.theorem3_core

-- Layer 4 (M5c): Corollary 1
#print axioms TwoBlockGibbs.GaussianTarget.dTerm_chain_le
#print axioms TwoBlockGibbs.GaussianTarget.theorem3_envelope
#print axioms TwoBlockGibbs.GaussianTarget.corollary1
#print axioms TwoBlockGibbs.GaussianTarget.corollary1_core

-- Layer 4 (4.1b): rectangular F6 and the two block updates
#print axioms StatFoundations.multivariateGaussian_map_rect
#print axioms StatFoundations.affineGaussKernelRect_comp
#print axioms TwoBlockGibbs.GaussianTarget.gibbsX1_eq_comp
#print axioms TwoBlockGibbs.GaussianTarget.lawX1_succ_sweep

-- Layer 4 (4.6b): Definition 7
#print axioms TwoBlockGibbs.GaussianTarget.geomErgodic_core
