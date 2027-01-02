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
#print axioms StatFoundations.inv_sub_inv_posSemidef
#print axioms StatFoundations.convexOn_quadForm
#print axioms StatFoundations.slc_of_strongConvexWith
#print axioms StatFoundations.StrongConvexWith.add_affine
#print axioms StatFoundations.SLC.comp_mulVec
#print axioms StatFoundations.SLC.comp_equiv
#print axioms StatFoundations.SLC.toSLC1
#print axioms StatFoundations.map_mulVec_withDensity
#print axioms StatFoundations.map_fst_withDensity_prod
#print axioms StatFoundations.map_eval_withDensity
#print axioms StatFoundations.map_withDensity_tilt
#print axioms StatFoundations.StrongConvexWith.exists_ge_quad
#print axioms StatFoundations.StrongConvexWith.lintegral_exp_neg_lt_top
#print axioms StatFoundations.exists_center
#print axioms StatFoundations.ibp_core
#print axioms StatFoundations.moment_bound_1d
#print axioms StatFoundations.SLC1.exists_potential
#print axioms StatFoundations.ray_incr
#print axioms StatFoundations.lintegral_comp_smul_pi
#print axioms StatFoundations.StrongConvexWith.exists_isMin
#print axioms StatFoundations.second_moment_le_of_min
#print axioms StatFoundations.dirDeriv_eq_of_hasFDerivAt
#print axioms StatFoundations.score_identity_le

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

-- Round 3a: Lemma 2.9 and Lemma A.5
#print axioms TwoBlockGibbs.LogConcaveGroups.lemma2_9_floor
#print axioms TwoBlockGibbs.LogConcaveGroups.lemma2_9_ceiling
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.rhoG_antitone
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.ridge_LB
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemma2_9_rhoHi
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemma_A5
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.Vpot_strongConvex
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.condDensU_slc

-- Round 3b: Lemma A.1 (E1 is proved in Round 10a)
#print axioms TwoBlockGibbs.LogConcaveGroups.lemma_A1
#print axioms TwoBlockGibbs.LogConcaveGroups.lemma_A1_tilt

-- Round 3c (first part): Lemma A.2(iii), Lemma A.6(1)
#print axioms TwoBlockGibbs.LogConcaveGroups.lemma_A2_iii
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.condNorm_ne_top
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemma_A6_1

-- Round 3c (second part): Lemma A.2(ii)
#print axioms TwoBlockGibbs.LogConcaveGroups.lemma_A2_ii

-- Round 3c (third part): Lemma A.2(i); variance forms of A.2(iii) and A.6(1)
#print axioms TwoBlockGibbs.LogConcaveGroups.lemma_A2_i
#print axioms TwoBlockGibbs.LogConcaveGroups.lemma_A2_iii_variance
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemma_A6_1_variance

-- Round 4a: Lemma A.3; the rank-one contraction step of Theorem 3.1(1)
#print axioms StatFoundations.densQuantile_le_add
#print axioms TwoBlockGibbs.LogConcaveGroups.lemma_A3
#print axioms TwoBlockGibbs.LogConcaveGroups.lemma_A3_deriv
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.rankOne_contraction
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.rankOne_step

-- Round 4b: inversion sampling; the law of aᵢᵀβᵢ in the rank-one case
#print axioms StatFoundations.map_densQuantile
#print axioms StatFoundations.measurable_tiltQuantile
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.law_proj_rankOne
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.law_proj_quantile
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.quantile_increment

-- Round 4c: the coupled kernel; Theorem 3.1(1) for rank-one Aᵢ
#print axioms StatFoundations.withDensity_pi
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.block1_eq_pi
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.gammaKernel_eq_sampler
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.sampler_contraction
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.theorem3_1_1_rankOne

-- Round G1: the sub-Gaussian bound (core of Lemma A.4(i))
#print axioms StatFoundations.tilt_mgf_le
#print axioms TwoBlockGibbs.LogConcaveGroups.subGaussian_of_slc

-- Round G2a: couplings, Gibbs laws, Lemma A.4(ii) (uses E2)
#print axioms StatFoundations.optCost_le
#print axioms StatFoundations.lintegral_gibbs
#print axioms StatFoundations.isProbabilityMeasure_gibbs
#print axioms StatFoundations.slc_gibbsDens
#print axioms TwoBlockGibbs.LogConcaveGroups.integral_exp_dot
#print axioms TwoBlockGibbs.LogConcaveGroups.integrable_dot
#print axioms TwoBlockGibbs.LogConcaveGroups.lemma_A4_ii

-- Round G3: Theorem 3.1(1) for general Aᵢ, mean-square form (uses E2)
#print axioms TwoBlockGibbs.LogConcaveGroups.two_dot_le
#print axioms TwoBlockGibbs.LogConcaveGroups.optCost_pi_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.quad_Mmat_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.general_contraction
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.condLaw_eq_gibbs
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.optCost_condLaw_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.optCost_block1_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.theorem3_1_1

-- Round 5a: Lemma A.9 (Gaussian smoothing; convexity of TV); the coupled kernel
#print axioms StatFoundations.tv_bind_le
#print axioms StatFoundations.two_Phi_half_sub_one_le
#print axioms StatFoundations.tv_gaussian_translate_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemma_A9
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.exists_block1_coupling
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.pairKernel_fst
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lintegral_pairKernel

-- Round 5b: the density of N(0, P⁻¹); π_γ and invariance of the γ-chain
#print axioms StatFoundations.withDensity_gaussQuad
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.jointExp_eq
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.withDensity_jointDens
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.block1_comp
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.block2_comp
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.gammaKernel_invariant

-- Round 5c: Theorem 3.1(2), Definition 2.14, Corollary 4.1(2) (uses E2)
#print axioms TwoBlockGibbs.LogConcaveGroups.sq_integral_le
#print axioms TwoBlockGibbs.LogConcaveGroups.sqrt_quad_sub_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.map_fst_comp_mix
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lintegral_pairQ_iter
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lintegral_start_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.theorem3_1_2_of_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.theorem3_1_2_of_normalizable
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_1_2_of_normalizable

-- Round 5d: joint strong log-concavity, normalizability, Lemma A.7(2) (E1), Lemma A.8 at
-- the mode; Theorem 3.1(2) and Corollary 4.1(2) without extra hypotheses (E2)
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.quad_jointPrec
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.jointPrec_posDef
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.strongConvexWith_jointPot
#print axioms StatFoundations.SLC.exists_potential
#print axioms StatFoundations.StrongConvexWith.mono
#print axioms TwoBlockGibbs.LogConcaveGroups.map_flat_volume
#print axioms TwoBlockGibbs.LogConcaveGroups.lintegral_joint
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.piGammaU_ne_top
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.quad_schurQ_ge
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemma_A7_2
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.mode_admissible
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.theorem3_1_2
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_1_2
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_1_2_mode

-- Round 5e: Lemma A.8 (mode–mean segment) and the ellipsoid form of Definition 2.14 (E1)
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.exists_mode
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.postMoments
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.integral_quad_sub
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.admissible_iff
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemma_A8
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.mean_admissible

-- Round 5f: bounded form of Theorem 3.1(2), joint law, Corollary 4.1(1) and 4.1(3)
#print axioms StatFoundations.tv_gaussian_translate_le_shape
#print axioms StatFoundations.concaveOn_tvShape
#print axioms StatFoundations.tvShape_mono
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemma_A9_shape
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.exists_final_coupling
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.theorem3_1_2_of_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.theorem3_1_2_bounded_of_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.theorem3_1_2_bounded
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.theorem3_1_2_joint
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_1_1
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_1_3

-- Round 6: starting values (Lemma A.7(1) gradient, Lemma 4.5, Corollaries 4.6–4.7,
-- Propositions F.2 and A.11, Lemma F.1)
#print axioms StatFoundations.hasFDerivAt_quad
#print axioms StatFoundations.hasFDerivAt_partZ
#print axioms StatFoundations.hasFDerivAt_logPart
#print axioms StatFoundations.integral_gibbs_tilt_coord
#print axioms StatFoundations.dirDeriv_ge_grad
#print axioms StatFoundations.score_certificate
#print axioms TwoBlockGibbs.LogConcaveGroups.dot_sq_le
#print axioms TwoBlockGibbs.LogConcaveGroups.le_root_of_sq_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.margDens_eq_exp
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.hasFDerivAt_Wexp
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.hasFDerivAt_W
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemma4_5
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_6
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.gradLogPi_eq_residual
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.offset_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.quad_sum_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.propositionF2
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.Gcert_le_Gbar
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_7
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.jointExp_update
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.hasFDerivAt_jointExp
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemmaF1
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_7_jointMode
#print axioms TwoBlockGibbs.LogConcaveGroups.iterComp_eq
#print axioms TwoBlockGibbs.LogConcaveGroups.iterComp_dirac
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.propositionA11

-- Round 7: distance to the true posterior (Proposition 5.2, Theorem 5.3)
#print axioms StatFoundations.abs_exp_sub_one_le
#print axioms StatFoundations.exp_le_quad
#print axioms StatFoundations.integral_mul_le_sqrt
#print axioms StatFoundations.tv_withDensity_le
#print axioms StatFoundations.tiltLaw_eq_of_smul
#print axioms StatFoundations.tv_tilt_le_a
#print axioms StatFoundations.tv_tilt_le_b
#print axioms StatFoundations.half_sqrt_eq
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.LB_zero
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.map_fst_jointLaw
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.ridge_jointDens
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.ridge_jointLaw
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.proposition5_2_marginal
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.proposition5_2_a
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.proposition5_2_b
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.theorem5_3

-- Round 9a: Theorem 3.1(3), the L² rate (Lemma A.10 via E5)
#print axioms StatFoundations.l2Rate_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.compProd_rect
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.gammaKernel_reversible
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.W1_contraction
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lintegral_dist_lt_top
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.spread_lt_top
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.theorem3_1_3
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.theorem3_1_3_rate

/-! ### Round 9b: Lemma 2.8 (smoothness from UB) -/

#print axioms StatFoundations.ConvexOn.exists_subgradient
#print axioms StatFoundations.sandwich_of_ceiling
#print axioms StatFoundations.hasFDerivAt_of_sandwich
#print axioms StatFoundations.cocoercive_of_sandwich
#print axioms StatFoundations.lipschitz_sq_of_sandwich
#print axioms StatFoundations.hessian_bound_of_sandwich
#print axioms StatFoundations.ae_differentiableAt_of_lipschitz_sq
#print axioms TwoBlockGibbs.LogConcaveGroups.smooth_of_ceiling
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemma2_8

/-! ### Round 9c: Lemmas A.6(2), A.7(3) and Theorem 3.1(4) -/

#print axioms StatFoundations.convexOn_logPart_sub_quad
#print axioms StatFoundations.tmean_sub_dot_ge
#print axioms StatFoundations.integrable_dot_gibbs
#print axioms StatFoundations.markov_sq_le'
#print axioms StatFoundations.le_l2Rate
#print axioms StatFoundations.pair_integral
#print axioms StatFoundations.exists_factor
#print axioms StatFoundations.rate_lower_of_drift
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemma_A6_2
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.lemma_A7_3
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.gammaKernel_dot
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.drift_mono
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.memLp_dot_piGamma
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.theorem3_1_4

/-! ### Round 9d: Proposition F.3(a), Corollaries 4.7 (general offsets) and 4.8 -/

#print axioms StatFoundations.cocoercive_S
#print axioms StatFoundations.lipschitzWith_of_lipschitz_sq
#print axioms TwoBlockGibbs.LogConcaveGroups.propositionF3a
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.Gcert_le_GbarOff
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_7_offsets
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.offset_F3a
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_8

/-! ### Round 9e: the sharper F.3(a) conversion and the spectral-norm branch of `ḡ` -/

#print axioms TwoBlockGibbs.LogConcaveGroups.Model.offset_F3a_sharp
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.sqrt_quad_sum_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.sqrt_drift_le
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_7_min
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_8_sharp

/-! ### Round 9f: Proposition F.3(b) and the TD offsets -/

#print axioms StatFoundations.sub_le_of_hasDerivAt_le
#print axioms StatFoundations.taylor2_upper
#print axioms StatFoundations.taylor2_lower
#print axioms StatFoundations.taylor3_upper
#print axioms TwoBlockGibbs.LogConcaveGroups.quad_le_hess
#print axioms TwoBlockGibbs.LogConcaveGroups.propositionF3b
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.offset_F3b
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_7_TD
#print axioms TwoBlockGibbs.LogConcaveGroups.Model.corollary4_8_full

/-! ### Round 10a: E1 (Saumard and Wellner 2014, Theorem 3.8) proved -/

#print axioms StatFoundations.logConcaveFun_marginal
#print axioms StatFoundations.quad_toBlocks_inv_le
#print axioms StatFoundations.slc_marginal
#print axioms Literature.SaumardWellner2014.theorem38

/-! ### Round 10b: E3 (Villani 2009, Theorem 4.1) proved -/

#print axioms StatFoundations.lintegral_le_liminf_of_lsc
#print axioms StatFoundations.exists_optimal_coupling
#print axioms Literature.Villani2009.theorem41

/-! ### Round 10c: E4 (Villani 2009, Corollary 5.22) proved -/

#print axioms StatFoundations.borelSpace_probabilityMeasure
#print axioms StatFoundations.secondCountableTopology_probabilityMeasure
#print axioms StatFoundations.borelSpace_probabilityMeasure'
#print axioms StatFoundations.exists_measurable_selection
#print axioms StatFoundations.exists_measurable_selection_of_isClosed
#print axioms StatFoundations.exists_subseq_tendsto_coupling
#print axioms StatFoundations.exists_measurable_optimal_coupling
#print axioms Literature.Villani2009.corollary522
