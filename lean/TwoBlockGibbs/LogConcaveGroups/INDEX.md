# Core 29 ↔ Lean: item-by-item map

Every numbered item of Core 29 and its supplements Core 29-S01 (Appendices
A–D), S02 (Appendix F) and S03 (Appendix E), in the vignettes' order, with
the Lean declarations that prove it and its status. Use this file to go from
a result in the vignettes to its Lean proof, or back.

**Checked against:** `vignettes/Core-29.Rmd`, `Core-29-S01.Rmd`,
`Core-29-S02.Rmd` and `Core-29-S03.Rmd` as revised on 2 Jan 2027. If Core 29
changes, re-check the rows for the results that changed.
**Lean:** v4.38.0-rc2, Mathlib `a202af4c`, Stat-Lean `c5092dc`, Statlib
`4a1ab5a` (see `../../lakefile.toml`); Stat-Lean's `PrekopaLeindler.lean`
with the module header of `../../patches/README.md`. Every declaration below depends only
on `propext`, `Classical.choice` and `Quot.sound`
(`../../Checks/LogConcaveGroups.lean`).

File names without a folder are in `lean/TwoBlockGibbs/LogConcaveGroups/`;
`SF/` abbreviates `lean/StatFoundations/`.

**Status key:**
- **proved**: as stated in Core 29;
- **proved from E…**: proved, with the named cited results of Core 29-S01,
  Appendix C passed as explicit hypotheses (see "Cited results" below);
- **proved (as used)**: the part that later results use is proved; the rest
  is not formalized, and no formalized result depends on it;
- **not formalized**: an algorithm, a numerical check, an asymptotic
  statement or a discussion; no formalized result depends on it.

**Cited results.** Five results from the literature were cited in Core 29.
E1 is now proved (`Literature.SaumardWellner2014.theorem38`, from Stat-Lean's
Prékopa–Leindler inequality, in `SF/Analysis/SLCMarginal.lean`), and so is E3
(`Literature.Villani2009.theorem41`, from Mathlib's Prokhorov and portmanteau
theorems, in `SF/Probability/OptimalCoupling.lean`) and E4
(`Literature.Villani2009.corollary522`, from a measurable selection theorem, in
`SF/Probability/OptimalCouplingSelection.lean`). The other two are not
proved: each is a named `Prop` in `lean/Literature/` and is
passed to the theorems that use it as an explicit hypothesis (never as an
`axiom`), so `#print axioms` shows only Lean's three standard axioms and the
dependence is visible in every statement:

| ID | Lean | Source (Core 29-S01, Appendix C) |
|---|---|---|
| E1 | `Literature.SaumardWellner2014.Theorem38` | Saumard and Wellner (2014), Theorem 3.8: marginals of strongly log-concave densities. **Proved**: `theorem38`, `StatFoundations.slc_marginal` |
| E2 | `Literature.BobkovLedoux2000.Proposition42` | Bobkov and Ledoux (2000), Proposition 4.2: transportation inequality |
| E3 | `Literature.Villani2009.Theorem41` | Villani (2009), Theorem 4.1: existence of optimal couplings. **Proved**: `theorem41`, `StatFoundations.exists_optimal_coupling` |
| E4 | `Literature.Villani2009.Corollary522` | Villani (2009), Corollary 5.22: measurable selection of optimal plans. **Proved**: `corollary522`, `StatFoundations.exists_measurable_optimal_coupling` |
| E5 | `Literature.Ollivier2009.Proposition29` | Ollivier (2009), Proposition 29: spectral radius from coarse Ricci curvature |

Rockafellar (1970), Corollary 25.5.1 and Nesterov (2004), Theorem 2.1.5,
cited for Lemma 2.8, are not needed: Lemma 2.8 is proved without them.
Tseng (2001) (convergence of ICM) is not used: ICM is not formalized.

**Assumption TD** is a model assumption, not a cited result. It enters
Proposition F.3(b) and the results built on it as two explicit hypotheses on
the Hessian `H` of the potential (or of `ℓᵢ`):
`|hᵀ(H(y+h) − H(y))v| ≤ L‖h‖²_{K_lo}‖v‖_A`, with `L` the constant of
Proposition F.3(b), and a Lipschitz Hessian with some constant `L_H`, which
enters no bound. Both follow from TD (`ℓᵢ ∈ C³` with `Tᵢ < ∞`): the first by
integrating `D³U` along the segment, the second from `Tᵢ` and the
equivalence of norms.

## Section 2: model, sampler and assumptions

| Core 29 | Lean | File | Status |
|---|---|---|---|
| §2.1 model; `Aᵢ`, `P₀` | `Model`, `A`, `P0` | `Defs.lean` | proved (definitions) |
| Assumptions PP, FD | `PP`, `FD` | `Defs.lean` | definitions |
| Assumption ML | — | — | not formalized (used only by Lemmas 2.13 and F.1, whose Lean versions do not need it) |
| Definition 2.1 (ridge-modified model) | `taylorQuad`, `ridgeEll`, `ridge` | `Defs.lean`, `StrongLogConcave.lean` | definitions |
| §2.3 the sampler: block 1, block 2, the γ-chain | `block1`, `block2`, `gammaKernel`, `chainLaw` | `Kernel.lean`, `TotalVariationBound.lean` | definitions |
| Definition 2.2 (total variation) | `tv` | `SF/Probability/TotalVariation/Basic.lean` | definition |
| Definition 2.3 (the `P₀`-norm) | quadratic forms `v ⬝ᵥ (P0 *ᵥ v)`; `distK` | `SF/Probability/MarkovRate.lean` | definition |
| Definition 2.4 (couplings) | `IsCoupling`, `optCost` | `SF/Probability/Coupling.lean` | definition |
| Definition 2.5 (`L²` rate) | `l2Rate` | `SF/Probability/MarkovRate.lean` | definition |
| Definition 2.6 (strong log-concavity) | `StrongConvexWith`, `SLC` | `SF/Analysis/LogConcave.lean` | definition |
| Assumption LC; Definition 2.7; Assumptions LB, UB | `LC`, `CurvFloor`, `CurvCeiling`, `LB`, `UB` | `Defs.lean` | definitions |
| Assumption TD | hypotheses of `propositionF3b`, `offset_F3b` | `PropositionF3b.lean`, `CorollaryTD.lean` | as two hypotheses implied by TD (above) |
| Lemma 2.8 (smoothness from UB) | `lemma2_8`, `smooth_of_ceiling` | `Smoothness.lean`, `SF/Analysis/ConvexSmooth.lean` | proved (without E6, E7; `C_{i,max} ⪯ L I` with `L = λ_max(C_{i,max})`) |
| Lemma 2.9 (1) | `lemma2_9_floor`, `lemma2_9_floor_ge`, `ridge_LC`, `ridge_LB` | `StrongLogConcave.lean` | proved |
| Lemma 2.9 (2) | `lemma2_9_ceiling` | `StrongLogConcave.lean` | proved |
| Lemma 2.9, last sentence (`ρ_hi ≤ ρ^G(ωC^Q)`) | `lemma2_9_rhoHi`, `ridge_rhoG` | `StrongLogConcave.lean` | proved |
| Definition 2.10 (`ρ^G`, `ρ_hi`, `ρ_lo`, `M(C)`) | `Mmat`, `rhoG`, `rhoHi`, `rhoLo` | `Defs.lean` | definitions (`ρ^G(C)` in the Loewner form `inf{ρ ≥ 0 : M(C) ⪯ ρP₀}`) |
| Condition R | `ConditionR` | `Defs.lean` | definition |
| Lemma 2.11 | `lemma2_11`, `rhoG_le_one` | `Rate.lean` | proved |
| Definition 2.12, Lemma 2.13 (mode-centred ridge model) | — | — | not formalized |
| Definition 2.14 (admissible set) | `admissible`, `admissible_iff` | `TotalVariationBound.lean`, `LemmaA8.lean` | definition; ellipsoid form proved |

## Section 3: Theorem 3.1

| Core 29 | Lean | File | Status |
|---|---|---|---|
| Theorem 3.1(1), general `Aᵢ` (mean square) | `theorem3_1_1` | `GeneralCoupling.lean` | proved from E2 |
| Theorem 3.1(1), rank-one `Aᵢ` (pathwise) | `theorem3_1_1_rankOne` | `CoupledKernel.lean` | proved (through E1, now proved) |
| Theorem 3.1(2) | `theorem3_1_2` | `AdmissibleSet.lean` | proved from E2 |
| Theorem 3.1(2), bounded form | `theorem3_1_2_bounded` | `Corollary41.lean` | proved from E2 |
| Theorem 3.1(2), joint law of `(γ⁽ᵏ⁾, β⁽ᵏ⁺¹⁾)` | `theorem3_1_2_joint` | `Corollary41.lean` | proved from E2 |
| Theorem 3.1(3) | `theorem3_1_3`, `theorem3_1_3_rate` | `L2Rate.lean` | proved from E2, E5 |
| Theorem 3.1(4) | `theorem3_1_4` | `RateLower.lean` | proved (through E1, now proved) (under the hypotheses of parts (1)–(3), UB, and `p > 0`) |

## Section 4: corollaries

| Core 29 | Lean | File | Status |
|---|---|---|---|
| Corollary 4.1(1) | `corollary4_1_1`, `distAdm` | `Corollary41.lean` | proved from E2 |
| Corollary 4.1(2) | `corollary4_1_2`, `corollary4_1_2_mode`, `mean_admissible` | `AdmissibleSet.lean`, `LemmaA8.lean` | proved from E2 |
| Corollary 4.1(3) | `corollary4_1_3` | `Corollary41.lean` | proved from E2 (for any `z > 0` with `2Φ(z/2) − 1 ≤ τ`; `z_τ` is one such) |
| Corollary 4.2 | `corollary4_2`, `rhoG_zero_lt_one` | `Rate.lean` | proved |
| Corollary 4.3 | `corollary4_2` with `C = 0` | `Rate.lean` | proved (as used: `ρ_hi = ρ^G(0)`; the scalar criterion `inf(−ℓᵢ'') = 0` is about the families and is not formalized) |
| Corollary 4.4 | `corollary4_4`, `corollary4_4_lt_one` | `Rate.lean` | proved |
| Remark (small `ω`, scalar case) | — | — | not formalized (first-order expansion) |
| Lemma 4.5 | `lemma4_5` | `Certificate.lean` | proved (through E1, now proved) |
| Corollary 4.6 | `corollary4_6` | `Certificate.lean` | proved from E2 |
| Corollary 4.7, `bᵢ = √q` | `corollary4_7` | `Certificate.lean` | proved from E2 |
| Corollary 4.7, start at the joint mode | `corollary4_7_jointMode` | `JointMode.lean` | proved from E2 |
| Corollary 4.7, general offsets; both branches of `ḡ` | `corollary4_7_offsets`, `corollary4_7_min` | `Corollary48.lean` | proved from E2 |
| Corollary 4.7, `bᵢ = min(√q, Lᵢq/2)` (TD) | `corollary4_7_TD` | `CorollaryTD.lean` | proved from E2 |
| Corollary 4.8, `bᵢ = min(√q, ϑᵢ√(cᵢq))` | `corollary4_8` | `Corollary48.lean` | proved from E2 |
| Corollary 4.8, `bᵢ = min(√q, ϑᵢ√(cᵢq/c̲ᵢ))` | `corollary4_8_sharp` | `Corollary48.lean` | proved from E2 |
| Corollary 4.8, `bᵢ = min(√q, ϑᵢ√(cᵢq/c̲ᵢ), Lᵢq/2)` (UB and TD) | `corollary4_8_full` | `CorollaryTD.lean` | proved from E2; these are the offsets of `.rGLMM_icm_offsets` |
| Procedure 4.9 | — | — | not formalized (an algorithm; its steps are the results above) |

## Section 5: distance to the true posterior

| Core 29 | Lean | File | Status |
|---|---|---|---|
| Proposition 5.1 (first order) | — | — | not formalized (asymptotic) |
| Proposition 5.2, marginal inequality | `proposition5_2_marginal` | `Bias.lean` | proved |
| Proposition 5.2(a), (b) | `proposition5_2_a`, `proposition5_2_b` | `Bias.lean`; `SF/Probability/TotalVariation/Tilt.lean` | proved |
| Theorem 5.3 | `theorem5_3` | `Bias.lean` | proved from E2 (properness of the true posterior is a hypothesis; Lemma 2.13 is not formalized) |
| Reweighting estimate; Procedure 5.4 | — | — | not formalized (estimators and an algorithm) |

## Sections 6–7, Appendix B, open problems

Discussion, the numerical example of Section 7, the lineage diagrams of
Appendix B and the open problems: not formalized.

## Appendix A (Core 29-S01)

| Core 29 | Lean | File | Status |
|---|---|---|---|
| Lemma A.1 | `lemma_A1`, `lemma_A1_tilt` | `Projection.lean` | proved (through E1, now proved) |
| Lemma A.2(i) | `lemma_A2_i` | `Moments.lean` | proved (as used: `≤ d`; equality is not needed) |
| Lemma A.2(ii) | `lemma_A2_ii` | `Moments.lean` | proved |
| Lemma A.2(iii) | `lemma_A2_iii`, `lemma_A2_iii_variance` | `Moments.lean` | proved (through E1, now proved) |
| Lemma A.3 | `lemma_A3`, `lemma_A3_deriv` | `Contraction.lean` | proved |
| Lemma A.4(i) | `subGaussian_of_slc`; `SF/Analysis/TiltMGF.lean` | `SubGaussian.lean` | proved (through E1, now proved) (as used: the log-MGF bound; the KL identity is used inside `lemma_A4_ii`) |
| Lemma A.4(ii) | `lemma_A4_ii` | `Transport.lean` | proved from E2 |
| Lemma A.4(iii) | `optCost_condLaw_le`, `exists_block1_coupling` | `GeneralCoupling.lean` | proved from E2 |
| Lemma A.5 | `lemma_A5`, `Vpot_strongConvex_Psi`, `Vpot_strongConvex`, `condDensU_slc`, `condLaw_eq_gibbs`, `Vpot_ceiling` | `StrongLogConcave.lean`, `GeneralCoupling.lean`, `CramerRao.lean` | proved |
| Lemma A.6(1) | `lemma_A6_1`, `lemma_A6_1_variance` | `Moments.lean` | proved (through E1, now proved) |
| Lemma A.6(2) (Cramér–Rao) | `lemma_A6_2` | `CramerRao.lean` | proved (as used: the integrated form along `γ − γ'`, which Theorem 3.1(4) uses) |
| Lemma A.7(1) | `hasFDerivAt_W`, `gradLogPi_eq_residual` | `Certificate.lean` | proved (as used: the gradient of `log π_γ`; `∇d` and the Hessian identity are not needed, since A.7(2) is proved through the Schur complement) |
| Lemma A.7(2) | `lemma_A7_2`, `schurQ` | `MarginalPosterior.lean` | proved (through E1, now proved) |
| Lemma A.7(3) | `lemma_A7_3`, `driftSum` | `CramerRao.lean` | proved (as used: integrated form) |
| Lemma A.8 | `lemma_A8`, `mean_admissible`, `mode_admissible` | `LemmaA8.lean`, `AdmissibleSet.lean` | proved (through E1, now proved) |
| Lemma A.9, exact shape and bound | `lemma_A9_shape`, `lemma_A9` | `Smoothing.lean` | proved |
| Lemma A.9, convexity of TV | `tv_bind_le` | `SF/Probability/TotalVariation/Mixture.lean` | proved |
| Lemma A.10 | `gammaKernel_reversible`, `W1_contraction`, `spread_lt_top`, used in `theorem3_1_3` | `L2Rate.lean` | proved from E5 (as used: for the γ-chain, `d = ‖·‖_{P₀}`, `κ = 1 − ρ_hi`) |
| §A.5 proofs of Lemmas 2.8, 2.9, 2.11 | see Section 2 | | |
| §A.6 rank-one coupling | `sampler`, `coupledKernel`, `sampler_contraction`, `rankOne_contraction` | `CoupledKernel.lean`, `Contraction.lean`, `Coupling.lean` | proved (through E1, now proved) |
| §A.6 coupling for other `Aᵢ`; block 2 | `pairKernel`, `general_contraction`, `optCost_block1_le` | `GeneralCoupling.lean` | proved from E2 |
| §A.6 invariance of `π_γ` | `gammaKernel_invariant`, `block1_comp`, `block2_comp` | `Stationary.lean` | proved |
| §A.6 final coupling step | `exists_final_coupling`, `theorem3_1_2_of_le` | `TotalVariationBound.lean` | proved from E2 |
| §A.6 part (4): the drift on linear functions | `drift`, `drift_mono`, `rate_lower_of_drift` | `RateLower.lean`, `SF/Probability/MarkovRateLower.lean` | proved |
| §A.7 proofs for Section 4 and Appendix F | see Section 4 and Appendix F | | |
| §A.8 sharpening of Proposition F.2 under UB | — | — | not formalized |
| Proposition A.11 | `propositionA11` | `RandomStart.lean` | proved from E2 |

## Appendices C–D (Core 29-S01)

The cited results are stated as named `Prop`s in `lean/Literature/`
(table above; see `lean/Literature/README.md`). Brascamp–Lieb, Tweedie's
formula, Liu, Wong and Kong, Aleksandrov's theorem, Rockafellar, Nesterov and
Tseng are not needed.

## Appendix E (Core 29-S03)

The floors, ceilings and TD constants of the logit, Poisson, probit,
complementary log-log and Gamma families: not formalized.

## Appendix F (Core 29-S02)

| Core 29 | Lean | File | Status |
|---|---|---|---|
| Lemma F.1 | `lemmaF1` | `JointMode.lean` | proved (as used: existence and the stationarity equations, under LC, LB, `P₀ ≻ 0` and Condition R rather than PP, FD or ML; the convergence of ICM is not formalized) |
| Proposition F.2 | `propositionF2` | `Certificate.lean` | proved |
| Proposition F.3(a) | `propositionF3a` | `PropositionF3.lean` | proved (the ceiling as concavity of `U − ½xᵀK_hi x`; no smoothness beyond it is assumed) |
| F.3(a) at the ICM point, in the `K_i^lo`-norm | `offset_F3a`, `offset_F3a_sharp` | `Corollary48.lean` | proved (`ϑᵢ√(cᵢq)` and `ϑᵢ√(cᵢq/c̲ᵢ)`) |
| Proposition F.3(b) | `propositionF3b`, `quad_le_hess`; `SF/Analysis/LineTaylor.lean` | `PropositionF3b.lean` | proved (TD as the two hypotheses above) |
| F.3(b) at the ICM point, in the `K_i^lo`-norm | `offset_F3b`, `tilt_derivs` | `CorollaryTD.lean` | proved |
| Proposition F.4 (Monte Carlo certificate) | — | — | not formalized |
| §F.5 optional gradient routes; §F.6 numerical check | — | — | not formalized |
