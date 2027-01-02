# Core 29: Lean build plan

Which Lean file holds each target of `ASSUMPTIONS.md`, and in which order.
Status (1 Jan 2027): rounds 1–2 built; axioms checked. Round 3a built; axioms checked. Round 3b built; axioms checked. Round 3c part 1 (A.2(iii), A.6(1)) built; axioms checked. Part 2 (A.2(ii)) built; axioms checked. Part 3 (A.2(i) as ≤ d; variance forms of A.2(iii), A.6(1)) built. Round 3 complete. Round 4 is split: 4a (Lemma A.3 in increment and derivative form; the deterministic rank-one contraction step) built; 4b (inversion sampling: the law of the quantile of a uniform; the law of aᵢᵀβᵢ under block 1 as a tilt, via Lemma A.1) built; 4c (the coupled kernel and Theorem 3.1(1), rank-one) built. Round 4 complete (rank-one case of Theorem 3.1(1); general Aᵢ is round 8). Equality in A.2(i) is deferred to round 9 (under UB). G1 (sub-Gaussian bound) built. G2a (couplings and `optCost`, `StatFoundations/Probability/Coupling.lean`; Gibbs laws, `Gibbs.lean`; E2, E3, E4 stated in `Literature/`; Lemma A.4(ii) for tilts, `Transport.lean`) built; axioms checked. G3 (`GeneralCoupling.lean`: Theorem 3.1(1) for general `Aᵢ` in mean-square form, `theorem3_1_1`, from E1–E4) built; axioms checked. Round 5a (Lemma A.9; the coupled kernel as `exists_block1_coupling` and `pairKernel`) built; axioms checked. Round 5b (`Stationary.lean`: joint and marginal posterior densities, `block1_comp`, `block2_comp`, invariance of `π_γ`; `StatFoundations/Probability/Gaussian/Density.lean`) built; axioms checked. Round 5c (`TotalVariationBound.lean`: the coupled chain with a stationary copy; `theorem3_1_2_of_le`, `theorem3_1_2`, Definition 2.14 as `admissible`, `corollary4_1_2`) built; axioms checked. It assumes `0 < ∫ margDens < ∞`. Round 5d (`JointSLC.lean`: the joint precision `Q`, `Q ≻ 0` under Condition R, the joint posterior `Q`-strongly log-concave; `MarginalPosterior.lean`: normalizability of `π_γ`, Lemma A.7(2) from E1 via the Schur complement; `AdmissibleSet.lean`: Lemma A.8 at the mode, `theorem3_1_2` and `corollary4_1_2` with normalizability proved, `corollary4_1_2_mode`) built; axioms checked. The round-5c versions are renamed `..._of_normalizable`. Lemma A.8 in full (`LemmaA8.lean`: posterior mean, existence of a mode, bias–variance split, the ellipsoid form of Definition 2.14 as `admissible_iff`, `lemma_A8` for the mode–mean segment, `mean_admissible`) built; axioms checked. Round 5f (`StatFoundations/Probability/Gaussian/TVShape.lean`: `tvShape x = 2Φ(x/2) − 1` monotone and concave on `[0, ∞)`; Lemma A.9 in exact form, `lemma_A9_shape`; `exists_final_coupling`; `Corollary41.lean`: the bounded form `theorem3_1_2_bounded` by Jensen, the joint law `theorem3_1_2_joint` via Statlib's `tv_compProd_left`, the distance form `corollary4_1_1`, the run length `corollary4_1_3`) built; axioms checked. Round 5 complete. Round 6 (`StatFoundations/Analysis/LogPartition.lean`: gradients of quadratic forms, the log partition function of a tilted strongly log-concave family and its gradient, the tilted mean (Tweedie), the score bound behind Lemma 4.5; `Certificate.lean`: Lemma A.7(1) gradient `hasFDerivAt_W`, Lemma 4.5, Corollary 4.6, Proposition F.2, Corollary 4.7 with `bᵢ = √q`; `JointMode.lean`: Lemma F.1 existence and stationarity (under Condition R rather than PP/FD/ML; ICM convergence not formalized), the start at the joint mode; `RandomStart.lean`: Proposition A.11) built; axioms checked. Round 7 (`StatFoundations/Probability/TotalVariation/Tilt.lean`: TV to an exponential tilt, Proposition 5.2(a) and (b) in general; `Bias.lean`: the joint posterior `jointLaw`, the ridge posterior as the exact tilt `π^ω = π^{ωS}`, the marginal inequality, Proposition 5.2 for the model, Theorem 5.3) built; axioms checked. Proposition 5.1 (first order) is not formalized. Round 9a (`StatFoundations/Probability/MarkovRate.lean`: `distK`, `l2Rate` (Definition 2.5); `Literature/Ollivier2009.lean`: E5; `L2Rate.lean`: reversibility of the γ-chain, W₁ contraction, finite first moments and spread, Theorem 3.1(3) `ρ⋆ ≤ ρ_hi`) built; axioms checked. Round 9b (`StatFoundations/Analysis/ConvexSmooth.lean`: subgradients, sandwich inequality, cocoercive and Lipschitz gradient, Hessian bound, Rademacher; `Smoothness.lean`: Lemma 2.8) built; axioms checked; E6 and E7 are not needed. Round 9c (`StatFoundations/Analysis/LogPartitionLower.lean`: under a curvature ceiling `K`, `log Z(θ) - ½θᵀK⁻¹θ` is convex and the tilted mean map is `K⁻¹`-strongly monotone; `StatFoundations/Probability/MarkovRateLower.lean`: `L²` contraction, pair identity, `rate_lower_of_drift`; `CramerRao.lean`: Lemmas A.6(2) and A.7(3) in integrated form; `RateLower.lean`: the drift on linear functions, Theorem 3.1(4) `ρ_lo ≤ ρ⋆`, stated as: under the assumptions of parts (1)–(3), if in addition UB holds and `p > 0`) built; axioms checked. Round 9d (`StatFoundations/Analysis/ConvexSmooth.lean`: cocoercivity in a general geometry; `PropositionF3.lean`: Proposition F.3(a), with the score identity `E∇U(X) = 0` proved by translation invariance and `e^y ≥ 1 + y`; `Corollary48.lean`: Corollary 4.7 with general offsets, Corollary 4.8 with `bᵢ = min(√q, ϑᵢ√(cᵢq))`) built; axioms checked. Round 9e (`Corollary48.lean`: `offset_F3a_sharp`, the conversion `ϑᵢ√(cᵢq/c_{i,min})` used by the GLMM sampler; `sqrt_drift_le` and `corollary4_7_min`, both branches of `ḡ`; `corollary4_8_sharp`, the sampler's run-length constant without the TD offset) built; axioms checked. Round 9f (`StatFoundations/Analysis/LineTaylor.lean`: one-dimensional Taylor bounds of order two and three from derivative bounds; `PropositionF3b.lean`: Proposition F.3(b) in general, `‖δ‖²_A ≤ (Lq/2)²` with `A` the Hessian at the mode, the score identity again by translation invariance; `CorollaryTD.lean`: `offset_F3b` for group `i`, `corollary4_7_TD` with `bᵢ = min(√q, Lᵢq/2)` and no UB, `corollary4_8_full` with `bᵢ = min(√q, ϑᵢ√(cᵢq/c_{i,min}), Lᵢq/2)`, the offsets of `.rGLMM_icm_offsets`) built; axioms checked. Assumption TD enters as two explicit hypotheses: a third-derivative bound `|hᵀ(H(y+h) − H(y))v| ≤ L‖h‖²_{K_lo}‖v‖_A` (the paper's TD constant) and a Lipschitz Hessian with some constant `L_H` (regularity only; it does not enter any bound). Both follow from the paper's TD. Round 9 complete. Round 10a (`StatFoundations/Analysis/SLCMarginal.lean`: Saumard and Wellner (2014), Theorem 3.8 (E1), from Stat-Lean's Prékopa–Leindler inequality, made a module in `patches/`; `Literature.SaumardWellner2014.theorem38`; the `hE1` hypothesis removed from every theorem) built; axioms checked. Round 10b (`StatFoundations/Probability/OptimalCoupling.lean`: the portmanteau bound for lower semicontinuous integrands; Villani (2009), Theorem 4.1 (E3) from Prokhorov's theorem; `Literature.Villani2009.theorem41`; `hE3` removed) built; axioms checked. Round 10c (`StatFoundations/Probability/ProbabilityMeasureBorel.lean`, `ProbabilityMeasureSeparable.lean`: the weak topology on probability measures over a separable space is second countable and its Borel σ-algebra is the Giry σ-algebra; `MeasurableSelection.lean`: Kuratowski–Ryll-Nardzewski for compact values; `OptimalCouplingSelection.lean`: Villani (2009), Corollary 5.22 (E4) for lower semicontinuous costs; `Literature.Villani2009.corollary522`; `hE4` removed) built; axioms checked. The cited results still assumed are E2 and E5. Not in round 6: the Hessian and drift parts of Lemma A.7(1) (not needed, since A.7(2) was proved through the Schur complement), Corollary 4.7's spectral-norm branch of `ḡ`, Proposition F.3 and Corollary 4.8 (need UB or TD; round 9).

## Revised order (1 Jan 2027)

The goal is Theorem 3.1 for general `Aᵢ`. The rank-one case (round 4) stays
as the E1-only special case; nothing further is built on its quantile
coupling. Next, in order:

- **G1** (Lemma A.4(i)): the one-dimensional sub-Gaussian bound
  `log E e^{W - EW} ≤ 1/(2κ)` for κ-strongly log-concave `W`, proved without
  differentiating under the integral (`StatFoundations/Analysis/TiltMGF.lean`);
  then `KL(μ_θ ‖ μ_θ') ≤ ½‖θ - θ'‖²_{K⁻¹}` through Lemma A.1.
- **G2** (Lemma A.4(ii)–(iii)): couplings and `W₂` in the `K`-norm; E2
  (Bobkov–Ledoux), E3–E4 (Villani) as named hypotheses in `Literature/`.
- **G3**: the general coupled kernel; Theorem 3.1(1) in mean square.
- **Round 5** for any Markovian coupling contracting at `ρ_hi`: 5a Lemma A.9;
  5b joint posterior, `π_γ` and invariance; 5c Lemma A.7(2) via E1
  (Schur complement `P₀ - R_hi`), Definition 2.14, Lemma A.8; 5d
  Theorem 3.1(2), Corollary 4.1. Lemma A.7(1) (Tweedie) moves to round 6.

## Files

```
lean/StatFoundations/Analysis/LogConcave.lean   log-concave functions, SLC₂ (precision form),
                                                K-strong convexity (general definitions)
lean/Literature/SaumardWellner2014.lean         E1 (Theorem 3.8), as a named Prop
lean/TwoBlockGibbs/LogConcaveGroups/
  ASSUMPTIONS.md, PLAN.md
  Defs.lean            the model (Section 2.1), Assumptions PP, FD, LC, LB, UB,
                       curvature floors and ceilings (Definition 2.7), the ridge
                       (Definition 2.1), ρ^G, ρ_hi, ρ_lo, Condition R (Definition 2.10)
  Kernel.lean          (1b) block-1 conditionals, block 2, the γ-chain kernel (Section 2.3)
  Rate.lean            (2) Lemma 2.11; Corollaries 4.2–4.4
  StrongLogConcave.lean (3a) Lemma 2.9; Lemma A.5
  Projection.lean      (3b) Lemma A.1
  Moments.lean         (3c) Lemmas A.2, A.6(1); 1-D step in StatFoundations/Analysis/ConvexIBP.lean
  Contraction.lean     (4) Lemma A.3; Theorem 3.1(1), rank-one Aᵢ
  TotalVariation.lean  (5) Lemmas A.7–A.9; Definition 2.14; Theorem 3.1(2); Corollary 4.1
  Start.lean           (6) Lemma 4.5, Corollary 4.6, Propositions F.2, A.11; Lemma F.1 (existence)
  Bias.lean            (7) Proposition 5.2, Theorem 5.3
lean/TwoBlockGibbs/LogConcaveGroups.lean        imports every file of the folder
lean/Checks/LogConcaveGroups.lean               #print axioms (from round 2)
```

## Order

| Round | Targets | External results | Risk |
|---|---|---|---|
| 1a | Definitions; E1 stated | — | low |
| 1b | Conditionals, block 2, γ-chain kernel | — | medium |
| 2 | Lemma 2.11, Corollaries 4.2–4.4 (general matrix facts in `StatFoundations/LinearAlgebra/Loewner.lean`) | — | low–medium |
| 3a | Lemma 2.9 (with ρ^G non-increasing in the floors); Lemma A.5 (conditionals are SLC(K_lo)) | — | low–medium |
| 3b | Lemma A.1 from E1 (linear change of variables; marginal of a projection) | E1 | medium |
| 3c | Lemma A.2 (integration by parts, a.e. gradients), Lemma A.6(1) | E1 | medium–high |
| 4 | Lemma A.3; Theorem 3.1(1) for rank-one Aᵢ | E1 | medium–high |
| 5 | Lemmas A.7–A.9; Definition 2.14; Theorem 3.1(2); Corollary 4.1 | E1 | medium–high |
| 6 | Lemma 4.5, Corollary 4.6, Propositions F.2, A.11; Lemma F.1 (existence) | E1 | medium |
| 7 | Proposition 5.2, Theorem 5.3 | E1 | low–medium |
| 8 | Lemma A.4; Theorem 3.1(1) for general Aᵢ | E1–E4 | medium |
| 9 | Lemma 2.8; UB results; Theorem 3.1(3)–(4); F.3; Corollaries 4.7–4.8 | E5–E7 | medium |
| 10 | Prove E1 (from Stat-Lean's Prékopa–Leindler), E6, E7 | — | medium |
| — | Appendix E (families); q = 1 without E1 | — | low |

## Representation

- Vectors are `Fin n → ℝ` with Lebesgue measure `volume` (as in Core 05);
  normals are `multivariateGaussian` mapped through `WithLp.ofLp` where a
  Gaussian law is needed.
- ρ^G(C) = λ_max(P₀^{-1/2} M(C) P₀^{-1/2}) with M(C) = Σ Aᵢᵀ(Cᵢ + Ψᵢ⁻¹)⁻¹Aᵢ is
  defined in the equivalent Loewner form inf{ρ ≥ 0 : M(C) ⪯ ρP₀}, which needs
  no matrix square root (as Core 27 used any whitening instead of P₁₁^{-1/2}).
- Densities of laws that are only log-concave are `ℝ≥0∞`-valued, so that
  log-concavity (f(tx + (1−t)y) ≥ f(x)ᵗ f(y)^{1−t}) allows zeros, as in
  Saumard and Wellner and in Stat-Lean's Prékopa–Leindler.
- The ridge (Definition 2.1) takes ℓᵢ(mᵢ), ∇ℓᵢ(mᵢ) and Cᵢ^Q as data: Lemma 2.9
  holds for any quadratic with Hessian −Cᵢ^Q, so no derivatives are needed to
  state it.
