import StatFoundations
import AcceptReject

/-!
# Checks: Core 05 (`AcceptReject.IndepNormalGamma`)

Imports `AcceptReject`, which includes `AcceptReject/IndepNormalGamma/`.
Not a `module`, for the same reason as `Checks/GaussianTarget.lean`: the
`#print axioms` checks then run directly. Each line should show only
`[propext, Classical.choice, Quot.sound]`.
-/

-- General lemmas (StatFoundations)
#print axioms StatFoundations.ConcaveOn.le_tangent

-- Lemma 2 (1): the shape term
#print axioms AcceptReject.IndepNormalGamma.Data.hasDerivAt_V
#print axioms AcceptReject.IndepNormalGamma.Data.V_concave
#print axioms AcceptReject.IndepNormalGamma.Data.V_le_tangent
#print axioms AcceptReject.IndepNormalGamma.Data.dV_ge
#print axioms AcceptReject.IndepNormalGamma.Data.dV_le
#print axioms AcceptReject.IndepNormalGamma.Data.dV_pos
#print axioms AcceptReject.IndepNormalGamma.Data.V_strictMono

-- Lemma 2 (2): the rate term
#print axioms AcceptReject.IndepNormalGamma.Data.c_pos

-- Lemma 2 (3): the conflict term on the τ scale
#print axioms AcceptReject.IndepNormalGamma.Data.Splus_zero
#print axioms AcceptReject.IndepNormalGamma.Data.Splus_nonneg
#print axioms AcceptReject.IndepNormalGamma.Data.Splus_mono
#print axioms AcceptReject.IndepNormalGamma.Data.Splus_le_zhat2
#print axioms AcceptReject.IndepNormalGamma.Data.hasDerivAt_Splus
#print axioms AcceptReject.IndepNormalGamma.Data.Splus_concave
#print axioms AcceptReject.IndepNormalGamma.Data.Splus_chord
#print axioms AcceptReject.IndepNormalGamma.Data.Splus_line

-- Lemma 2 (4): the conflict term on the ψ scale
#print axioms AcceptReject.IndepNormalGamma.Data.D_antitone
#print axioms AcceptReject.IndepNormalGamma.Data.D_ge
#print axioms AcceptReject.IndepNormalGamma.Data.D_nonpos

-- Lemma 4: interior cells
#print axioms AcceptReject.IndepNormalGamma.Data.cell_crossing
#print axioms AcceptReject.IndepNormalGamma.Data.D_le_BCell
#print axioms AcceptReject.IndepNormalGamma.Data.ell_le_cellEnv
#print axioms AcceptReject.IndepNormalGamma.Data.ell_eq_cellEnv
#print axioms AcceptReject.IndepNormalGamma.Data.cellEnv_eq_min_piece
#print axioms AcceptReject.IndepNormalGamma.Data.cell_rho_pos

-- Lemma 5: the left tail
#print axioms AcceptReject.IndepNormalGamma.Data.D_le_BLeft
#print axioms AcceptReject.IndepNormalGamma.Data.ell_le_leftEnv
#print axioms AcceptReject.IndepNormalGamma.Data.ell_eq_leftEnv
#print axioms AcceptReject.IndepNormalGamma.Data.leftEnv_eq_piece
#print axioms AcceptReject.IndepNormalGamma.Data.left_rho_pos

-- Lemma 6: the right tail
#print axioms AcceptReject.IndepNormalGamma.Data.ell_le_rightEnv
#print axioms AcceptReject.IndepNormalGamma.Data.ell_eq_rightEnv
#print axioms AcceptReject.IndepNormalGamma.Data.rightEnv_eq_piece
#print axioms AcceptReject.IndepNormalGamma.Data.shape_pos

-- Propositions 3-4 and the envelope on any grid
#print axioms AcceptReject.IndepNormalGamma.Data.ell_sub_cellEnv
#print axioms AcceptReject.IndepNormalGamma.Data.correction_le_one
#print axioms AcceptReject.IndepNormalGamma.Data.ell_le_env_grid

-- Lemma 7 and N1 (Section 3.6)
#print axioms AcceptReject.IndepNormalGamma.Data.V_chord
#print axioms AcceptReject.IndepNormalGamma.Data.shape_loss
#print axioms AcceptReject.IndepNormalGamma.Data.conflict_loss
#print axioms AcceptReject.IndepNormalGamma.Data.lemma7
#print axioms AcceptReject.IndepNormalGamma.Data.dV_lip
#print axioms AcceptReject.IndepNormalGamma.Data.dSplus_sub_le
#print axioms AcceptReject.IndepNormalGamma.Data.cellLoss_le_sq
#print axioms AcceptReject.IndepNormalGamma.Data.cellEnv_sub_ell_le_sq

-- Lemma 3: the gamma pieces
#print axioms AcceptReject.IndepNormalGamma.exp_piece_eq
#print axioms AcceptReject.IndepNormalGamma.integrable_exp_piece
#print axioms AcceptReject.IndepNormalGamma.integral_exp_piece
#print axioms AcceptReject.IndepNormalGamma.setIntegral_exp_piece
#print axioms AcceptReject.IndepNormalGamma.Data.cellMass_split

-- The envelope density, its mass, Corollary 1 and N1 (integrated)
#print axioms AcceptReject.IndepNormalGamma.Data.exp_ell_le_envDensity
#print axioms AcceptReject.IndepNormalGamma.Data.integrable_envDensity
#print axioms AcceptReject.IndepNormalGamma.Data.integrable_exp_ell
#print axioms AcceptReject.IndepNormalGamma.Data.ZU_eq
#print axioms AcceptReject.IndepNormalGamma.Data.Zell_pos
#print axioms AcceptReject.IndepNormalGamma.Data.Zell_le_ZU
#print axioms AcceptReject.IndepNormalGamma.Data.corollary1
#print axioms AcceptReject.IndepNormalGamma.Data.corollary1_ratio
#print axioms AcceptReject.IndepNormalGamma.Data.acceptance_ge_mesh

-- Theorem 2 and truncation (Section 4); accept–reject from Stat-Lean
#print axioms AcceptReject.IndepNormalGamma.acceptReject_real
#print axioms AcceptReject.IndepNormalGamma.accept_iff
#print axioms AcceptReject.IndepNormalGamma.Data.theorem2
#print axioms AcceptReject.IndepNormalGamma.Data.theorem2_window

-- Section 2 (algebraic part): from the model to the scalars
#print axioms AcceptReject.IndepNormalGamma.Model.exists_whitening
#print axioms AcceptReject.IndepNormalGamma.Model.lam_nonneg
#print axioms AcceptReject.IndepNormalGamma.Model.t_eq_zero
#print axioms AcceptReject.IndepNormalGamma.Model.lemma1_det
#print axioms AcceptReject.IndepNormalGamma.Model.rss_whitened
#print axioms AcceptReject.IndepNormalGamma.Model.complete_square
#print axioms AcceptReject.IndepNormalGamma.Model.S_eq
#print axioms AcceptReject.IndepNormalGamma.Model.R0_nonneg
#print axioms AcceptReject.IndepNormalGamma.Model.ell_eq

-- Propositions 1–2 and Theorem 1: the two-step scheme is exact
#print axioms AcceptReject.IndepNormalGamma.Model.condKernel_eq_pi
#print axioms AcceptReject.IndepNormalGamma.Model.margDens_mul_condDens
#print axioms AcceptReject.IndepNormalGamma.Model.margDens_exp
#print axioms AcceptReject.IndepNormalGamma.Model.theorem1
#print axioms AcceptReject.IndepNormalGamma.Model.theorem1_smul
#print axioms StatFoundations.pi_gaussianReal_withDensity_of_ne

-- Theorem 1 on the β scale: β | τ ~ N(m(τ), Q(τ)⁻¹)
#print axioms AcceptReject.IndepNormalGamma.Model.toBeta_zstar
#print axioms AcceptReject.IndepNormalGamma.Model.cov_eq
#print axioms AcceptReject.IndepNormalGamma.Model.condKernelBeta_gaussian
#print axioms AcceptReject.IndepNormalGamma.Model.theorem1_beta
#print axioms AcceptReject.IndepNormalGamma.Model.theorem1_beta_smul
#print axioms StatFoundations.multivariateGaussian_diagonal_mean
#print axioms StatFoundations.map_withDensity_comp
