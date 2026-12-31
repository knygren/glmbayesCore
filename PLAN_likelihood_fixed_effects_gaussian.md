# Implementation plan: fixed effects in the likelihood, Gaussian mixed models

> **Status (30 Dec 2026): complete.** Common effects (`commonef`) are
> implemented for Gaussian models: design and identifiability
> (`model_setup()`, `check_identifiability()`), the prior
> (`Prior_Setup_GLMM()`, `.commonef` in `pfamily_list()`), the exact iid and
> pooled `dGamma()` routes and point estimates in `rlmerb()` and
> `rglmerb(family = gaussian())`, combining and top-up, the lmebayes
> interface (`lmerb()`, `glmerb(gaussian())`: print, summary, `fixef()`,
> `coef()`), and the docs (Core 20, 20-S01, 20-S02, 27, 28, 28-S01; lmebayes
> Chapter 02). Not done by decision: the two-block route (stops). Open
> elsewhere: the DIC for `lmerb()` must include `X_common alpha`
> (`DESIGN_model_comparison.md`, section 3.1); non-Gaussian families are
> roadmap item 3.

Plan, 30 Dec 2026, for roadmap item 1 of `ROADMAP_certified_extensions.md`.
The identifiability theory is in `DESIGN_obsef_identifiability.md` (26 Dec);
this note turns both into work by package, file and check round, and folds in
what has changed since: prior weights, offsets and `weight_type`
(`DESIGN_weights_conventions.md`) and the model-comparison plan
(`DESIGN_model_comparison.md`).

## 1. The model

Groups j = 1..J with n_j observations:

    y_ij = offset_ij + x_ij' alpha + d_ij' beta_j + e_ij,   e_ij ~ N(0, sigma^2 / w_ij)
    beta_j = W_j gamma + u_j,   u_j ~ N(0, Psi)
    alpha ~ N(mu_alpha, Sigma_alpha)

- `alpha` (length p_alpha): **likelihood fixed effects**, the within-group
  covariates without a random slope. Today `extract_re_hyper_matrices()`
  rejects them ("Fixed effects must be constant within g ...": the
  `disallowed_level1_cols` of `classify_crosslevel_re_moderation()`).
- Weights are read under `weight_type` (precision: variance sigma^2 / w_ij;
  frequency: w_ij replicated rows, sigma^2's shape counts sum(w)).
- Psi known (dNormal population components), as everywhere today. sigma^2
  fixed (scalar or per group) or pooled `dGamma()`.

**Why it is certified.** With Psi known and sigma^2 given, the joint posterior
of (alpha, beta, gamma) is multivariate normal, so the exact iid route
extends directly, and the pooled sigma^2 route keeps its exact 1-D marginal
draw. In a two-block Gibbs sampler alpha joins gamma in the population block:
given beta, alpha (from the likelihood residual) and gamma (from the
population layer) are conditionally independent Gaussians, so the target is
still Gaussian and Nygren (2020, Theorem 3) still gives the exact rate.

The standard example is in the packages already:
`Reaction ~ Days + (1 | Subject)` on `lme4::sleepstudy` (Days varies within
subject and has no random slope, so it is a likelihood fixed effect).

## 2. Decisions (all settled 30 Dec 2026)

1. **Name (decided 30 Dec): `commonef`**, "common effects", coefficients that
   are the same for every group and enter the likelihood directly. They
   contrast with `groupef` (varying by group) and are distinct from `popef`
   (the population effects gamma, structured by random-effect component with
   their own tau^2 and W). Avoided: "fixed" (ambiguous; lmebayes' `fixef()`
   already means gamma, and econometrics uses it for per-group intercepts)
   and `commonef` (reads as observation-level random effects). Equivalents for
   the documentation: Gelman and Hill's non-varying coefficients,
   Raudenbush and Bryk's fixed level-1 coefficients, brms' population-level
   effects without a group-level term; formally a random slope with zero
   between-group variance. Names: `design$X_common`, `commonef.names`,
   `fit$commonef`, `commonef.mode`, `commonef.means`, `pfamily_list` element
   `.commonef`, prior `commonef.prior_list`, settings `commonef.pwt` /
   `commonef.nprior`. `fixef(fit, type = "mer")` still returns lme4's full
   fixed-effect vector, alpha included.
2. **How the alpha prior is passed (decided 30 Dec): a named element of
   `pfamily_list`.** `pfamily_list(Prior_Setup_GLMM(...))` adds a
   `.commonef` element (a `dNormal` over the X_common columns) when
   p_alpha > 0; existing call signatures do not change; the element is
   validated by name, and every loop over `groupef.names` skips it.
3. **Two-block route (decided 30 Dec): stop until round 3.**
   `sim_method = "TWO_BLOCK_GIBBS"` stops with a clear message while
   p_alpha > 0; the exact route is the only one in rounds 1-2; round 3 adds
   alpha to the C++ population block.
4. **Default alpha prior (decided 30 Dec):** `dNormal(mu = alpha_hat,
   Sigma = V_alpha * (1 - pwt) / pwt)` from the reference fit's fixed effects
   and covariance, with the `Prior_Setup()` pwt rule (`pwt_default_low/high`
   by dimension) and `commonef.pwt` / `commonef.nprior` overrides.
5. **Non-Gaussian families (decided 30 Dec): clear stop** until roadmap
   item 3. `glmerb()` / `rglmerb()` with p_alpha > 0 stop with a message
   naming the columns and saying that Gaussian models support them.

## 3. Round 1: design, identifiability, priors (glmbayesCore)

**Progress (30 Dec 2026):** implemented; awaiting the user's document/check/
install round. New tests in `tests/testthat/test-commonef-design.R` pass in a
workspace R-only build. Differences from the text below: the default prior
mean follows the gamma conventions: `(Intercept)` by `pop.intercept_source`
(null model `lm(y ~ 1)`, weighted, offset subtracted; or alpha_hat), the other
columns by `pop.effects_source` (0 or alpha_hat). Also added: without a random
intercept, the fixed intercept and the group-level main effects are common
effects (they were silently dropped before), the per-group block formula is
`y ~ 0 + slopes`, and `lmerb_default_vcov_formula()` uses `(0 + ... || g)`; the sampler stop names `commonef` rather than
`p_alpha`. Not done in round 1 (moved to round 2): `.commonef` pass-through in
`.two_block_validate_pfamily_list()` and the summarisers (unreachable while
the samplers stop).

Samplers are not touched; they stop with "likelihood fixed effects are not
supported by this sampler yet" when `p_alpha > 0`, so nothing runs half-wired.

### 3.1 Design extraction (`R/lme4_design_utilities.R`, `R/model_setup.R`)

- `extract_re_hyper_matrices()`: instead of stopping on
  `disallowed_level1_cols`, put those columns of lme4's X into
  `X_common` (n x p_alpha, colnames kept). Keep the stop for non-Gaussian
  families (`family` is known in `model_setup()`; pass it down or check
  there).
- Design fields: `X_common`, `commonef.names` (character(0) when none; every
  consumer tests `length(commonef.names) > 0`).
- `print.model_setup()`: list the likelihood fixed effects.
- Edge cases to test: interactions of a level-1 column with a group-level
  column that is not a random slope (goes to X_common); a level-1 column that
  is also a random slope name (stays a population mean slope, as now);
  factors with several within-group levels (several X_common columns).

### 3.2 Identifiability (`R/check_identifiability.R`), Gaussian part

Steps 2 and 3 of `DESIGN_obsef_identifiability.md`, rank only (the
joint-existence LP is for non-Gaussian families, item 3):

- Step 2: X_common restricted to the candidate groups G* has full column rank.
- Step 3: R = stack_j (I - P_{D_j}) X_j (sqrt(w)-scaled rows) has rank
  p_alpha, by a thin QR per group and one pivoted QR of the stacked R factors
  (TSQR); never via sum R_j' R_j.
- Diagnostics: `commonef.within_rank` (r_j per group), `commonef.col_groups`
  (per column, groups with within-group variation), `commonef.rank_ok`, and on
  failure `commonef.null_dirs`, `commonef.absorbing_groups`.
- `model_setup()` copies them onto the design; `print.model_setup()` reports
  them.
- Weights: the rank uses sqrt(w)-scaled rows (positive weights cannot change
  the rank, but the tolerance is scale-aware this way).

### 3.3 Priors (`R/Prior_Setup_GLMM.R`, `R/mer_prior_helpers.R`, `R/pfamily_list*.R`)

- `Prior_Setup_GLMM()`: when p_alpha > 0 and the family is Gaussian,
  - stop on `commonef.rank_ok = FALSE` (naming the columns and absorbing
    groups);
  - alpha prior from the reference fit (lmer, or glmmTMB under frequency
    weights / per-group dispersion): `alpha_hat` from `fixef()` at the X_common
    names, `V_alpha` the matching block of `vcov()`, scaled by pwt
    (decision 4); returned as `commonef.prior_list` (`mu`, `Sigma`) with
    `commonef.pwt`, `commonef.nprior`;
  - the sigma^2 calibration (pooled S_marg and per-group pieces) and the
    tau^2 calibration use residuals with `X_common %*% alpha_hat` treated as an
    offset (the "x' alpha is an offset for group j" argument of the design
    note), so the per-group regressions stay on D_j only;
  - provenance: the alpha prior is not weight-type dependent, so it gets no
    `glmbayes_weight_type` tag.
- `pfamily_list.Prior_Setup_GLMM()`: add the `.commonef` element (decision 2).
- `.two_block_validate_pfamily_list()` and the summarisers: accept and pass
  the `.commonef` element through; everything that loops over `groupef.names`
  must skip it.

### 3.4 Tests (round 1)

- Extraction on `Reaction ~ Days + (1 | Subject)`: X_common = Days, W has the
  intercept only, D the intercept only.
- Identifiability: the failing example of the design note (x constant
  within every group, random intercept) stops at step 3 naming x and all
  groups; the passing mixed case (some groups with within-group variation);
  weights do not change the rank.
- `Prior_Setup_GLMM()` on sleepstudy: `commonef.prior_list$mu` equals lmer's
  `fixef()["Days"]`; Sigma equals the vcov entry scaled by pwt.
- Samplers stop cleanly when p_alpha > 0 (rounds 1 only).

## 4. Round 2: the exact samplers (glmbayesCore)

**Progress (30 Dec 2026):** implemented; awaiting the user's document/check/
install round. Tests in `tests/testthat/test-commonef-samplers.R` (brute-force
joint posterior to 1e-10, iid draws, pooled sigma^2 marginal against the
dense Gaussian density, stacked phi1d form, joint `rss_min`, weights/offset/
replication, flat-prior recovery of `lmer`'s `fixef()` with and without a
random intercept) pass in a workspace R-only build. Notes on the
implementation: the alpha prior reaches the engines as the `.commonef`
element of `pfamily_list` with the design as `X_common` (a new argument of the
rLMM* exports and `rLMMNormal_joint_iid()`); `.priors_from_pfamily_list()`
splits it off (`prior$commonef.prior`, `prior$commonef.pfamily`), so
`.two_block_validate_pfamily_list()` still sees group effects only. The
two-block route and the per-group dispersion branch stop.
`.lmebayes_design_reference()` needed no change: the summary looks the
common effects up in the reference fit's `fixef()`/`vcov()` by name.

### 4.1 The joint Gaussian system (`R/lmebayes_posterior_icm.R`)

`.lmerb_posterior_normal_system()` eliminates each beta_j and solves one
system in gamma_full. With alpha the eliminated system is in
theta = (gamma_full, alpha), still of size P_total + p_alpha (independent of
J):

- per group (unchanged): post_P_j = Z_j' W_j Z_j / sigma_j^2 + P_b;
- the group's data now enter through y_j - offset_j - X_j alpha, so
  a_j(alpha) = post_P_j^{-1} Z_j' W_j (y_j - o_j - X_j alpha) / sigma_j^2
  is affine in alpha;
- alpha-alpha block: sum_j X_j' W_j X_j / sigma_j^2
  - X_j' W_j Z_j post_P_j^{-1} Z_j' W_j X_j / sigma_j^4 + Sigma_alpha^{-1};
- alpha-gamma blocks: from b_j's dependence on both (through a_j(alpha) and
  D_j mu_j(gamma)); written out in the code comments with the same
  elimination as the existing gamma-gamma blocks;
- right-hand side: the existing v plus the alpha part
  sum_j X_j' W_j (y_j - o_j) / sigma_j^2 minus the group-eliminated term,
  plus Sigma_alpha^{-1} mu_alpha.

Every consumer reads the extended system:

- `lmerb_posterior_mean()` / `lmerb_posterior_covariance()`: return alpha's
  mean / covariance too.
- `.lmerb_posterior_b_given_gamma()`: becomes b given (gamma, alpha)
  (subtract X_j alpha from the group's response).
- `.rLMMNormal_factor_system()` / `.rLMMNormal_draw_from_factor()`
  (`R/rLMMNormal_joint_iid.R`): draw theta from its Gaussian, then beta_j
  given theta; return alpha draws.
- ICM / point estimates (`rlmerb_point()`, `.two_block_icm_at_start()`):
  read alpha's mode from the same system (exact; no iteration).

### 4.2 Pooled sigma^2 (`R/lmm_pooled_sigma2.R`)

- `.lmm_pooled_sigma2_log_lik()`: subtract X alpha in the RSS and add
  alpha's prior term (it calls the extended system, so the rest follows).
- `.lmm_pooled_phi1d_stats()`: the stacked coefficient vector becomes
  (b_1..b_J, alpha): A gains the X_j' W_j D_j and X' W X blocks, `xtwr0` the
  alpha part, and the prior mean / covariance the (mu_alpha, Sigma_alpha)
  block.
- `.lmm_pooled_sigma2_rss_min()`: the minimum RSS over the joint design
  [blockdiag(D_j) | X_common] (rank-p_alpha + sum q fit), not per group.
- Assumption A (`shape + (n_eff - rank)/2 > 0`): the rank now counts
  p_alpha as well.

### 4.3 Outputs (`R/rLMM_reg.R`, `R/rlmerb.R`, `R/lmebayes_reg_result.R`)

`commonef` (draws, n x p_alpha), `commonef.mode`, `commonef.means`; `print.rlmerb()`
and `summary.rlmerb()` show them; `.lmebayes_design_reference()` maps the
reference fit's alpha.

### 4.4 Tests (round 2)

- **Exact posterior against brute force**: on a small problem (J = 4,
  n_j = 5, p_alpha = 2), build the full joint precision of
  (alpha, beta_1..beta_J, gamma) directly and compare the system's mean and
  covariance (to 1e-10).
- **iid draws**: mean and covariance of 20 000 draws against the exact
  values (Monte Carlo tolerance).
- **Pooled sigma^2**: the log marginal in sigma^2 equals the multivariate
  normal density of y with beta, gamma, alpha integrated out (as the existing
  pooled tests do without alpha).
- **sleepstudy**: with sigma^2 and Psi at lmer's estimates and a weak alpha
  prior, alpha's posterior mean approaches lmer's `fixef()["Days"]`.
- **Weights, offset, weight types**: frequency weights equal replicated rows;
  offset equals a shifted response; a column moved between X_common and the
  offset (alpha fixed by a tight prior) gives the same fit.
- **No-alpha regression**: every existing test and
  `weights_reference("compare")` unchanged (p_alpha = 0 path identical).

**Decision (30 Dec 2026):** the two-block route will not get common effects;
it keeps a clear stop (`.rLMM_stop_commonef_route()`). Round 3 is the lmebayes
interface (`lmerb()` fields, `print()`, `summary()`, `fixef()`, `coef()`) and
the Chapter-02 vignette section; Core 27/28 docs remain open.

## 5. Round 3: lmebayes interface, two-block route, documentation

### 5.1 lmebayes

- `lmerb()` and `glmerb(gaussian())`: accept such formulas (they reach
  `model_setup()` unchanged); fit fields `commonef`, `commonef.mode`,
  `commonef.means`.
- Accessors: `fixef(fit, type = "mer")` full vector (gamma and alpha mapped
  to lme4 names, as lmer's `fixef()`); `fixef(fit, type = "hyper")` adds an
  `commonef` component; `coef.lmerb()` adds alpha to each group's row (as
  lmer's `coef()` does); `ranef()` unchanged.
- `print()` / `summary()`: a "Likelihood fixed effects" table (posterior
  mean, sd, quantiles, reference-fit estimate).
- Comparison with lmer (`lmebayes_mer_re_compare.R`): alpha against lmer's
  estimate.
- `glmerb()` / `rglmerb()` non-Gaussian: clear stop (decision 5).

### 5.2 Two-block route (decision 3)

Population block in C++ (`two_block_population_indexed.R` and its C++ side):
after the gamma draw, draw alpha | beta, sigma^2 from
N((X'WX/sigma^2 + Sigma_alpha^{-1})^{-1}(X'W(y - o - Zb)/sigma^2 +
Sigma_alpha^{-1} mu_alpha), (X'WX/sigma^2 + Sigma_alpha^{-1})^{-1}); the
group block draws b_j with the response y_j - o_j - X_j alpha. Rate: the
exact rate of the two-block Gaussian sampler with the population block
(gamma, alpha) (Nygren 2020, Theorem 3); the sweep-count code takes the
larger population block. Test: two-block draws against the exact route
(as the existing cross-check tests).

### 5.3 Documentation

- Core 27 / Core 28 (Gaussian theory and implementation): the model with
  alpha, the extended elimination, the pooled sigma^2 stacked form.
- `model_setup()`, `Prior_Setup_GLMM()`, `lmerb()` docs; an example on
  sleepstudy (`Reaction ~ Days + (1 | Subject)`); NEWS in both packages;
  `ROADMAP_certified_extensions.md` item 1 marked done.

## 6. Interactions with other plans

- **Weights / offsets**: alpha's likelihood terms use the same weights and
  offset as the group terms everywhere above (system, phi1d stats, rss_min,
  identifiability scaling); `weight_type` changes only sigma^2's count, as
  now.
- **Model comparison** (`DESIGN_model_comparison.md`): eta includes
  X_common alpha at every pooling level; the observation-level deviance needs
  no change, and the pooling ladder can then include models with within-group
  covariates. `lmb()` and `lmbBlock()` already treat these columns as
  ordinary coefficients.
- **Non-Gaussian (item 3)**: the design fields, names and the alpha prior
  are shared; the sampler side waits for the theory (alpha breaks the exactly
  Gaussian population update).

## 7. Rounds summary

| Round | Package(s) | Content | User checks |
|---|---|---|---|
| 1 | glmbayesCore | design extraction, identifiability (Gaussian rank part), alpha prior and calibration, samplers stop when p_alpha > 0 | document, check, install |
| 2 | glmbayesCore | extended Gaussian system, exact iid, pooled sigma^2, ICM, outputs; brute-force tests | document, check, install, `weights_reference("compare")` |
| 3 | lmebayes (+ glmbayesCore C++ for the two-block route) | lmerb / glmerb(gaussian) interface, accessors, print / summary, two-block route, documentation | both packages |
