# Core 05 ↔ Lean: item-by-item map

Every numbered item of Core 05, in the vignette's order, with the Lean
declarations that prove it and its status. Use this file to go from a
result in the vignette to its Lean proof, or back.

**Checked against:** `vignettes/Core-05.Rmd` as revised on 1 Jan 2027
(the precision ("φ1d") sampler for the independent normal–gamma model),
including the corrections listed in its section "Formal verification".

**Where things are.** All declarations are in the namespace
`AcceptReject.IndepNormalGamma`. Those under `Data.` take the scalars of
Section 3 (λⱼ, tⱼ, R₀, a₀, b₀, n_w) as a structure `Data`; those under
`Model.` take the model of Section 1 (X, weights, y − o, μ₀, P₀, a₀, b₀).
`Model.toData` builds the scalars from the model, so every `Data.` result
applies to the model. The `#print axioms` checks are in
`lean/Checks/IndepNormalGamma.lean`; every one shows only `propext`,
`Classical.choice` and `Quot.sound`.

**Status key.** *Proved*: as stated in the vignette. *Proved (stronger)*:
the Lean statement implies the vignette's. *Partly*: the parts named are
proved, the rest is not formalized. *Cited*: a standard result, named and
referenced, not formalized. *Out of scope*: an implementation choice or a
numerical routine.

## Section 2: the two distributions and the sampling scheme

| Core 05 | Lean | File | Status |
|---|---|---|---|
| Prior-whitened coordinates: H with HᵀP₀H = I, HᵀAH = Λ, λⱼ ≥ 0 | `Model.exists_whitening`, `Model.lam_nonneg`, `Model.lam_eq_sum` | `Model.lean` | Proved. H comes from a simultaneous diagonalization (`StatFoundations.exists_simultaneous_diag`), not from the Cholesky–eigen recipe; any such H works |
| Proposition 1: completing the square | `Model.complete_square` (in z = H⁻¹(β − μ₀)); `Model.S_nonneg` | `Model.lean` | Proved, τ ≥ 0 |
| Proposition 1: β given τ is N(m(τ), Q(τ)⁻¹) | `Model.condKernelBeta_gaussian`, with `Model.toBeta_zstar` (μ₀ + Hz\* = m(τ)) and `Model.cov_eq` (H diag((1 + τλⱼ)⁻¹) Hᵀ = Q(τ)⁻¹) | `BetaScale.lean` | Proved, τ ≥ 0 |
| Proposition 2: marginal of τ | `Model.margDens`; `Model.margDens_mul_condDens` (marginal × conditional = joint); `Model.margDens_exp` (on the ψ scale it is (2π)^{p/2} e^{ℓ(ψ)}) | `Composition.lean` | Proved. The multivariate Gaussian integral is not used: in whitened coordinates only 1-D normal densities are needed |
| Lemma 1(1): log\|Q(τ)\| = log\|P₀\| + Σ log(1 + τλⱼ) | `Model.lemma1_det` | `Model.lean` | Proved (as \|Q\| = \|P₀\| Π(1 + τλⱼ)) |
| Lemma 1(2): z given τ has independent N(zⱼ\*, (1 + τλⱼ)⁻¹) coordinates | `Model.condKernel_eq_pi` | `Composition.lean` | Proved, τ ≥ 0 |
| Lemma 1(3): S(τ) = R₀τ + S₊(τ) | `Model.S_eq`; R₀ ≥ 0: `Model.R0_nonneg`; λⱼ = 0 ⇒ tⱼ = 0: `Model.t_eq_zero` | `Model.lean` | Proved, with R₀ = r₀ᵀWr₀ − Σ_{λⱼ>0} tⱼ²/λⱼ. That this R₀ is the least-squares residual sum of squares (Appendix B) is not formalized; nothing uses it |
| Lemma 1(4): S₊′ and d log\|Q\|/dτ | `Data.hasDerivAt_Splus`; on the ψ scale `Data.hasDerivAt_V` | `Components.lean` | Partly: S₊′ proved; d log\|Q\|/dτ enters through V′ on the ψ scale |
| Theorem 1: exactness of the two-step scheme | `Model.theorem1_beta`, `Model.theorem1_beta_smul` (β scale); `Model.theorem1`, `Model.theorem1_smul` (z scale) | `BetaScale.lean`, `Composition.lean` | Proved: marginal ⊗ conditional = joint posterior, up to the Jacobian \|det H\|⁻¹, which cancels on normalization. "The pairs are mutually independent": cited (G1′) |

## Section 3: sampling from the marginal

| Core 05 | Lean | File | Status |
|---|---|---|---|
| Section 3.1: ℓ = V − c e^ψ + D | `Data.ell`, `Data.V`, `Data.c`, `Data.D`; from the model: `Model.ell_eq` | `Defs.lean`, `Model.lean` | Proved |
| Lemma 2(1): V concave, −r/8 ≤ V″ ≤ 0, bounds on V′ | `Data.hasDerivAt_V`, `Data.V_concave`, `Data.dV_antitone`, `Data.dV_lip` (V′ is (r/8)-Lipschitz), `Data.dV_le`, `Data.dV_ge`; increasing under Assumption A: `Data.dV_pos`, `Data.V_strictMono` | `Components.lean`, `Tightness.lean` | Proved, as corrected (increasing needs Assumption A; ≥ rather than >). The limits of V′ as ψ → ±∞ are replaced by the bounds |
| Lemma 2(2): c ≥ b₀ > 0 | `Data.b0_le_c`, `Data.c_pos` | `Components.lean` | Proved |
| Lemma 2(3): S₊ | `Data.Splus_zero`, `Data.Splus_nonneg`, `Data.Splus_mono`, `Data.Splus_concave`, `Data.Splus_le_zhat2`, `Data.dSplus_anti`, `Data.Splus_chord`, `Data.Splus_line` | `Components.lean` | Proved, as corrected (S₊ ≤ ‖ẑ‖²) |
| Lemma 2(4): D non-increasing, −½‖ẑ‖² ≤ D ≤ 0 | `Data.D_antitone`, `Data.D_ge`, `Data.D_nonpos` | `Components.lean` | Proved, as corrected. "In general not concave" is a remark, not formalized |
| Assumption A | `Data.AssumptionA` | `Defs.lean` | A hypothesis, as in Core 05 |
| Lemma 3(1): a piece is a truncated gamma kernel | `exp_piece_eq`, `setIntegral_exp_piece` | `GammaPieces.lean` | Proved |
| Lemma 3(2): the mass of a piece | `integral_exp_piece` (e^α Γ(κ) ρ^{−κ} on the whole line); `setIntegral_exp_piece` (on any window, the gamma kernel's mass on its image) | `GammaPieces.lean` | Proved; the `pgamma` difference is the definition of that mass |
| Lemma 3(3): the inversion draw | | | Out of scope (numerical routine) |
| Section 3.3: the grid and the pieces | `Data.T`, `Data.sCell`, `Data.DtCell`, `Data.BCell`, `Data.cellEnv`, `Data.sL`, `Data.leftEnv`, `Data.rightEnv`; as gamma pieces: `Data.cellEnv_eq_min_piece`, `Data.leftEnv_eq_piece`, `Data.rightEnv_eq_piece` | `Segments.lean` | Definitions; the table's (α, κ, ρ) proved to match |
| Proposition 3: decomposition | `Data.ell_sub_leftEnv`, `Data.ell_sub_cellEnv`, `Data.ell_sub_rightEnv` | `Envelope.lean` | Proved |
| Proposition 4: 0 ≤ h̃ₖ ≤ 1 | `Data.correction_le_one`; ℓ ≤ U on any grid: `Data.ell_le_env_grid` | `Envelope.lean` | Proved, for any anchors (no ordering needed) |
| Theorem 2: exact sampling of the marginal | `Data.theorem2` (accepted draws have law e^ℓ/Z_ℓ; acceptance probability Z_ℓ/Z_U); Z_U < ∞: `Data.integrable_envDensity`, `Data.ZU_eq` (Z_U is the sum of the piece masses) | `Exactness.lean`, `Mass.lean` | Proved, from Stat-Lean's accept–reject theorem through `acceptReject_real`. "Accepted draws are mutually independent": cited (G1′) |
| Lemma 4: interior cell | (1) `Data.V_le_min_tangent`, `Data.cell_crossing`; (2) `Data.D_le_BCell`, `Data.D_eq_BCell`; (3) `Data.shape_pos`, `Data.cell_rho_pos`; ℓ ≤ U, equality at u: `Data.ell_le_cellEnv`, `Data.ell_eq_cellEnv` | `Segments.lean` | Proved. The crossing point is shown to exist without dividing by V′(u) − V′(v) |
| Lemma 5: left tail | (1) `Data.V_le_T`, `Data.T_self`; (2) `Data.D_le_BLeft`, `Data.D_eq_BLeft`; (3) `Data.shape_pos`, `Data.left_rho_pos`; `Data.ell_le_leftEnv`, `Data.ell_eq_leftEnv` | `Segments.lean` | Proved, except the limit ψ → −∞ in (2), which nothing uses |
| Lemma 6: right tail | (1) `Data.V_le_T`; (2) `Data.D_le_right`; (3) `Data.shape_pos`, `Data.c_pos`; `Data.ell_le_rightEnv`, `Data.ell_eq_rightEnv` | `Segments.lean` | Proved |
| Lemma 7: loss per cell | `Data.lemma7` with `Data.cellLoss` = Δⱼ; its parts `Data.shape_loss`, `Data.conflict_loss` | `Tightness.lean` | Proved |
| Corollary 1: guaranteed acceptance | `Data.corollary1`, `Data.corollary1_ratio` | `Mass.lean` | Proved, for strictly increasing anchors |
| Loss of second order (new) | `Data.cellLoss_le_sq`: Δⱼ ≤ (r/32 + T₂e^{2ψ_max})(v − u)²; `Data.acceptance_ge_mesh`: acceptance ≥ (1 − η)e^{−Ch²} for mesh h | `Tightness.lean`, `Mass.lean` | Proved. Makes precise "of second order in the cell width" (after Lemma 7) |
| Section 3.7: building the grid | | | Out of scope: validity holds on every grid, and `acceptance_ge_mesh` says what any refinement rule achieves |

## Section 4: truncation

| Core 05 | Lean | File | Status |
|---|---|---|---|
| Theorem 2 on a window | `Data.theorem2_window` (any measurable window of positive length) | `Exactness.lean` | Proved |
| Theorem 1 on a window | | | Not formalized separately: restricting τ to a window multiplies the marginal by an indicator, and Theorem 1's factorization is pointwise in τ |

## Not formalized

- Section 3.8 (illustration), Sections 5–7 (algorithm, cost, example, implementation).
- Section 8, Remarks: the tighter interior bound, the weakened Assumption A.
- Appendix A (structure of the log-marginal): its content enters through Section 3.1 and Lemma 2.
- G1′ (independence of successive accept–reject rounds; Devroye 1986, §II.3): cited.
