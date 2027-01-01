import StatFoundations
import Core05.Defs
import Core05.Components
import Core05.Segments
import Core05.Envelope
import Core05.Tightness
import Core05.GammaPieces
import Core05.Mass
import Core05.Exactness
import Core05.Model
import Core05.Composition
import Core05.BetaScale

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

-- Lemma 4: interior cells
#print axioms Core05.Data.cell_crossing
#print axioms Core05.Data.D_le_BCell
#print axioms Core05.Data.ell_le_cellEnv
#print axioms Core05.Data.ell_eq_cellEnv
#print axioms Core05.Data.cellEnv_eq_min_piece
#print axioms Core05.Data.cell_rho_pos

-- Lemma 5: the left tail
#print axioms Core05.Data.D_le_BLeft
#print axioms Core05.Data.ell_le_leftEnv
#print axioms Core05.Data.ell_eq_leftEnv
#print axioms Core05.Data.leftEnv_eq_piece
#print axioms Core05.Data.left_rho_pos

-- Lemma 6: the right tail
#print axioms Core05.Data.ell_le_rightEnv
#print axioms Core05.Data.ell_eq_rightEnv
#print axioms Core05.Data.rightEnv_eq_piece
#print axioms Core05.Data.shape_pos

-- Propositions 3-4 and the envelope on any grid
#print axioms Core05.Data.ell_sub_cellEnv
#print axioms Core05.Data.correction_le_one
#print axioms Core05.Data.ell_le_env_grid

-- Lemma 7 and N1 (Section 3.6)
#print axioms Core05.Data.V_chord
#print axioms Core05.Data.shape_loss
#print axioms Core05.Data.conflict_loss
#print axioms Core05.Data.lemma7
#print axioms Core05.Data.dV_lip
#print axioms Core05.Data.dSplus_sub_le
#print axioms Core05.Data.cellLoss_le_sq
#print axioms Core05.Data.cellEnv_sub_ell_le_sq

-- Lemma 3: the gamma pieces
#print axioms Core05.exp_piece_eq
#print axioms Core05.integrable_exp_piece
#print axioms Core05.integral_exp_piece
#print axioms Core05.setIntegral_exp_piece
#print axioms Core05.Data.cellMass_split

-- The envelope density, its mass, Corollary 1 and N1 (integrated)
#print axioms Core05.Data.exp_ell_le_envDensity
#print axioms Core05.Data.integrable_envDensity
#print axioms Core05.Data.integrable_exp_ell
#print axioms Core05.Data.ZU_eq
#print axioms Core05.Data.Zell_pos
#print axioms Core05.Data.Zell_le_ZU
#print axioms Core05.Data.corollary1
#print axioms Core05.Data.corollary1_ratio
#print axioms Core05.Data.acceptance_ge_mesh

-- Theorem 2 and truncation (Section 4); accept–reject from Stat-Lean
#print axioms Core05.acceptReject_real
#print axioms Core05.accept_iff
#print axioms Core05.Data.theorem2
#print axioms Core05.Data.theorem2_window

-- Section 2 (algebraic part): from the model to the scalars
#print axioms Core05.Model.exists_whitening
#print axioms Core05.Model.lam_nonneg
#print axioms Core05.Model.t_eq_zero
#print axioms Core05.Model.lemma1_det
#print axioms Core05.Model.rss_whitened
#print axioms Core05.Model.complete_square
#print axioms Core05.Model.S_eq
#print axioms Core05.Model.R0_nonneg
#print axioms Core05.Model.ell_eq

-- Propositions 1–2 and Theorem 1: the two-step scheme is exact
#print axioms Core05.Model.condKernel_eq_pi
#print axioms Core05.Model.margDens_mul_condDens
#print axioms Core05.Model.margDens_exp
#print axioms Core05.Model.theorem1
#print axioms Core05.Model.theorem1_smul
#print axioms StatFoundations.pi_gaussianReal_withDensity_of_ne

-- Theorem 1 on the β scale: β | τ ~ N(m(τ), Q(τ)⁻¹)
#print axioms Core05.Model.toBeta_zstar
#print axioms Core05.Model.cov_eq
#print axioms Core05.Model.condKernelBeta_gaussian
#print axioms Core05.Model.theorem1_beta
#print axioms Core05.Model.theorem1_beta_smul
#print axioms StatFoundations.multivariateGaussian_diagonal_mean
#print axioms StatFoundations.map_withDensity_comp
