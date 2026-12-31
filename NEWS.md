# glmbayesCore 0.7.0 (development version)

* **`extractAIC()` and `deviance()` for `rglmb()` and `rlmb()` fits** are now
  in glmbayesCore, computed from the fit's draws (or read from its
  `summary()`). The versions glmbayes registered recursed without end on
  these fits (they called `summary()`, whose result is also an `rglmb`
  object). The DIC of pooled fits has one entry point, the new exported
  `pooled_dic()` (keywords internal), next to the mixed-model DIC in
  `R/obs_loglik.R`; `summary.rglmb()` uses it (values unchanged), and so do
  `lmb()` / `glmb()` in glmbayes, so their DIC is computed by the same code. A fit with one fixed coefficient vector and dispersion draws (a
  `dGamma()` prior) is now evaluated at every dispersion draw: the previous
  `DIC_Info()` call used only the first, so `extractAIC()` on such fits gives
  the corrected value. `summary.rglmb()` objects now have class
  `c("summary.rglmb", "glm", "lm")`, without `"rglmb"` (added when the
  function moved from glmbayes in June 2026, where it was `"glmb"`): a
  summary is not a fit, and the `rglmb` methods dispatched back to
  themselves on it. `extractAIC()` and `deviance()` have methods for the
  summary class.
* **DIC for mixed models**: `summary()` of `rlmerb()` and `rglmerb()` fits
  now reports the DIC (expected deviance, pD, DIC), and `extractAIC()`
  returns `c(pD, DIC)` for both. The deviance is observation-level
  (conditional): -2 times the full log density of each observation given its
  group's effects, the common effects, the offset and the dispersion, with
  prior weights read under the fit's weight type. That is the deviance of
  `lmb()` / `glmb()`, so the DIC of pooled, hierarchical and per-group fits on
  the same data can be compared. A sampled pooled sigma^2 enters per draw
  (plug-in: its posterior mean); `rglmerb()` ridge draws are
  importance-weighted to `rwt = 0`, as in `summary()`. It is computed when
  asked for; the samplers are unchanged.
* **Common effects in Gaussian mixed models (part 2 of 3)**: `rlmerb()` now
  samples them. The exact Gaussian system behind the fixed-sigma^2 iid route,
  the pooled `dGamma()` sigma^2 route and `rlmerb(simulate = FALSE)` works in
  (gamma, alpha), with each group's coefficients eliminated as before, so the
  common effects alpha are drawn jointly with gamma and the draws stay exact.
  Fits gain `commonef`, `commonef.mode` and `commonef.means`, shown by
  `print()` and `summary()` (with the reference fit's estimate). The matrix
  engines (`rLMMNormal_reg*()`, `rLMMindepNormalGamma_reg*()`) take the
  design as a new `X_common` argument and its prior as the `.commonef`
  element of `pfamily_list`. `rglmerb(family = gaussian())` uses the same
  routes (and `rglmerb_combine()` pools the common-effect draws); other
  families and the two-block Gibbs route (`sim_method = "TWO_BLOCK_GIBBS"`)
  stop with common effects.
* **Common effects in Gaussian mixed models (part 1 of 3)**: a level-1
  covariate without a random slope (for example `Days` in
  `Reaction ~ Days + (1 | Subject)`) is now a *common effect*, a coefficient
  shared by every group, instead of an error in `model_setup()`. So are the
  fixed intercept and group-level main effects of a model without a random
  intercept (for example `Reaction ~ Days + (0 + Days | Subject)`); before,
  `model_setup()` silently dropped them, so the model had no intercept
  although lme4 estimates one. The design
  carries `X_common` and `commonef.names`; `check_identifiability()` checks
  that these columns are identified after the group effects are removed (a
  covariate that is constant within every group, or collinear with others
  within groups, is reported with the absorbing groups), and
  `print.model_setup()` shows the result. `Prior_Setup_GLMM()` builds a
  `dNormal()` prior for them from the reference fit (new `commonef.pwt` and
  `commonef.nprior` arguments; the intercept's mean follows
  `pop.intercept_source`, from the null model `lm(y ~ 1)` by default, and the
  other columns' follow `pop.effects_source`, 0 by default), calibrates sigma^2 and tau^2 with the common effects held
  at their reference values, and `pfamily_list()` returns it as the element
  `.commonef`. Non-Gaussian families stop. The samplers (`rlmerb()`,
  `rglmerb()` and their point-estimate paths) stop with a clear message until
  part 2.
* glmmTMB reference fits honour `subset`: glmmTMB() has no such argument, so
  the subset is now applied to the data (and to full-length weights and
  offset) before the fit. Before, `model_setup()` with a subset failed
  wherever it fitted a glmmTMB reference (non-Gaussian models, per-group
  dispersion, Gaussian frequency weights).
* **Prior weights and offsets in non-Gaussian mixed models**: `rglmerb()`,
  its point-estimate path and `rGLMM_reg_known_vcov()` no longer refuse them.
  Weights are read as in `glm()` (binomial trials with a proportion response,
  Poisson likelihood weights, Gamma precision weights) and, with the offset,
  enter every Block 1 likelihood, the ICM start and the curvature behind the
  convergence certificates. Fixed along the way: the internal design of the
  sampling pipeline did not carry them; the curvature at the mode (rate,
  ridge bound and pilot upper rate) omitted them; and the logit/probit
  offset bounds of Proposition F.3 counted one trial per row.
* Frequency weights (`weight_type = "frequency"`) for non-Gaussian mixed
  models too. Binomial and Poisson likelihoods are the same under both
  types; for Gamma the coefficient posterior at a given phi is the same, and
  the type sets the glmmTMB reference phi (`weights = w`, as on the
  replicated rows) and the DIC constant.
* **Frequency weights for Gaussian mixed models**: `model_setup()`,
  `Prior_Setup_GLMM()`, `rlmerb()` and the `rLMMindepNormalGamma_reg*()`
  engines accept `weight_type = "frequency"` (each row counts as w_i
  identical rows). The reference fit is then glmmTMB with `weights = w`
  (lmer() reads weights as precision weights; the lmer fit is kept for
  comparison), the priors are calibrated on that scale, and a pooled
  `dGamma()` sigma^2 counts sum(w) observations. Fits and priors match the
  same model on the replicated rows.
* `Prior_Setup()` and `Prior_Setup_GLMM()` record the weight convention on
  the dispersion values they calibrate (attribute `glmbayes_weight_type`,
  non-unit weights only); the pfamily constructors carry it, and `rglmb()`,
  `rlmb()` and `rlmerb()` give a message when it differs from the fit's
  `weight_type`. Hand-built priors are never checked.
* **Single-level models now default to precision weights** (`weight_type =
  "precision"`, as in `lm()` and `glm()`), in `rglmb()`, `rlmb()`,
  `Prior_Setup()`, `rNormalGamma_reg()`, `rindepNormalGamma_reg()`,
  `rGamma_reg()`, `rGamma_Conjugate_reg()` and the `multi_*` functions (mixed
  models already did). Unweighted fits are unchanged. What changes with
  non-unit weights:
  - Gaussian fits with a sampled sigma^2: its shape gains n/2 instead of
    sum(w)/2, so sigma^2 is on `lm(weights)`'s scale.
  - `Prior_Setup()`: n_effective is n, which changes the Gaussian dispersion
    estimate and, for Gaussian and Gamma models, the shape and rate of the
    dispersion prior. For Gamma models with large weights (such as claim
    counts) this prior is now much weaker: it carries the information of the
    n rows, not of sum(w) observations.
  - The `dGamma()` dispersion sampler for `family = Gamma()` supports
    frequency weights only for now, so with non-unit weights it stops and
    asks for `weight_type = "frequency"`.
  Use `weight_type = "frequency"` (in both `Prior_Setup()` and the fitting
  function) for the previous behaviour; the old envelope sampler requires it
  for non-unit weights.
* With `weight_type = "frequency"`, the log-likelihood behind DIC, `logLik()`
  and `summary()` now counts each observation w_i times for Gaussian and Gamma
  (log link) models, so it equals the log-likelihood of the data with each row
  repeated w_i times. Before, these used precision weights whatever the
  sampler did. The deviance is unchanged.
* glmmTMB reference fits (`model_setup()`, `Prior_Setup_GLMM()`, lmebayes)
  now use precision weights, as the mixed-model samplers do; glmmTMB's own
  `weights` are frequency weights. Gaussian (per-group dispersion): the
  weights are rescaled to average 1 within each group and the dispersion is
  mapped back (exact; reproduces `lmer(weights = )`). Gamma: the weights
  enter the dispersion model as `offset(log(w))` (shape w_i / phi; checked
  against direct maximum likelihood). Binomial / Poisson are unchanged.
  This also fixes the frequency-weighted Block 2 calibration of
  `Prior_Setup_GLMM(..., dispformula = ~group, weights = )`.
* Per-group residual variances read from a glmmTMB reference
  (`Prior_Setup_GLMM()`'s per-group reference, `summary()` comparisons) were
  standard deviations: `predict(type = "disp")` returns sigma, not sigma^2,
  in all glmmTMB versions. They are now squared.
* `weight_type` ("precision" or "frequency") for prior weights. Only the
  count entering the dispersion's shape differs: n under precision weights
  (observation i has variance sigma^2 / w_i, as in `lm()` / `lmer()`), sum(w)
  under frequency weights (w_i copies of the observation). Defaults keep the
  current behaviour, so no results change:
  - single-level (default "frequency"): `rglmb()`, `rlmb()`, `Prior_Setup()`
    (n_effective and the dispersion estimate's denominator, Gaussian and Gamma
    only), `rNormalGamma_reg()`, `rindepNormalGamma_reg()`; fits record it as
    `weight_type`. The old envelope sampler supports frequency weights only.
  - mixed models (default "precision"): `model_setup()` stores it on the
    design; `Prior_Setup_GLMM()` passes it on, calibrates under it and
    records it; the pooled `dGamma()` sigma^2 route reads it from the design.
    "frequency" is not available for mixed models yet.
* Prior weights must be finite and strictly positive. `model_setup()` (and
  so `Prior_Setup_GLMM()`, `lmerb()`, `glmerb()`), `rlmerb()` / `rglmerb()`,
  `Prior_Setup()`, `rglmb()` and `rlmb()` stop on zero, negative or
  non-finite weights; to leave observations out, use `subset`. (Zero weights
  used to be accepted and, in some routines, treated as observations left
  out.)
* `residuals()` for `rglmb`, `rlmb` and `summary.rglmb` objects:
  - plain `rglmb()` / `rlmb()` fits store no fitted values, and the residuals
    rebuilt them without the offset; the offset is now included
    (`summary()` objects and `glmb()` fits were already correct);
  - new `type = c("deviance", "pearson", "response")`, as in
    `residuals.glm()`; the default stays `"deviance"` for `rglmb` and
    `summary.rglmb` objects. For `rlmb` objects the default is now
    `"response"` (y - mu), as `residuals.lm()` and glmbayes' `lmb()`.
* `summary.rglmb()` / `summary.rlmb()`: with a fixed Gaussian or Gamma
  dispersion, DIC and pD were computed as if the dispersion were 1. The
  dispersion is now folded into the weights, as `glmb()` and `lmb()` do.
* `model_setup()`, `Prior_Setup_GLMM()` and `Prior_SetupGroup()` look up
  `weights` and `offset` (and, for `Prior_SetupGroup()`, `subset`) the way
  `lm()`, `glm()`, `lmer()` and `glmer()` do: in `data` first, then in the
  calling environment. Before, `weights = w` used an object `w` from the
  calling environment even when `data` had a column `w`. Calls that pass
  vectors are unchanged.
* When `lme4::lFormula()` cannot set up a mixed model (for example
  "variable lengths differ" from mismatched weights), its own error is
  now reported; it used to be masked as "requires exactly one grouping
  factor".
* `Prior_Setup_GLMM()`: the Gaussian sigma^2 calibration (pooled
  `group.dispersion` / `group.ing_prior`, and the per-group calibration)
  now uses the prior weights and offset. The within-group fits used to
  hard-code unit weights and a zero offset, so a weighted model got the
  unweighted sigma^2 center. As in `lmer()`, observation i has variance
  sigma^2 / w_i, the offset is subtracted, and zero-weight observations are
  left out. Unweighted models are unchanged.
* The pooled `dGamma()` sigma^2 route reports the mode of the marginal
  posterior density of sigma^2 (`group.dispersion.mode`).
  `summary.rlmerb()`'s Residual prior row now shows the prior E[sigma^2]
  (rate / (shape - 1)) instead of the posterior mean of the draws.
* The pooled `dGamma()` residual-variance route for Gaussian mixed models
  (`rlmerb()`, and `lmerb()` in lmebayes) now draws sigma^2 with the proven
  `phi1d` precision envelope (Core-05). With the population coefficients
  integrated out, the sigma^2 marginal is exactly the single-level
  independent Normal-Gamma problem in stacked form; its statistics are built
  group by group. The previous hand-built envelope had no proof and could
  fail ("target exceeded the envelope after repeated rebuilds"). The
  coefficients are still drawn exactly given each sigma^2. The route now
  stops with an explicit message unless shape + (n - r)/2 > 0 (r = rank of
  the stacked group design), which always holds with a positive prior shape.
  Internally, `phi1d`'s preparation is split into a data wrapper and a
  statistics-based core; single-level results are unchanged (identical draws
  for the same seed).
* `model_setup()` passed prior `weights` and `offset` to its `glmmTMB`
  reference fit twice, so any model with a `glmmTMB` reference (binomial,
  Poisson and Gamma models, and Gaussian models with per-group dispersion)
  failed to set up when given weights or an offset.
* Prior `weights` and an `offset` in the mixed-model samplers. Before this
  release they were silently ignored in sampling, while the reference fits
  and `Prior_Setup_GLMM()` used them.
  - Gaussian models now use them on every route, with lme4's convention
    (observation variance sigma^2 / w_i; the offset is subtracted from the
    response): the exact and two-block routes for a fixed dispersion (the
    two-block route's certified start, Theorem 3 rate and group steps all
    include them), the pooled `dGamma()` route (the marginal posterior of
    sigma^2 and its sampling bound use the weighted residuals), and
    `lmerb_posterior_mean()` / `lmerb_posterior_covariance()`.
  - Every non-Gaussian model (`rglmerb()`, `rGLMM_reg_known_vcov()`) and the
    per-group ING route of `rLMMindepNormalGamma_reg_known_vcov()` now stop
    when weights or an offset are present, instead of ignoring them.
  - Explicit `weights` / `offset` arguments to `rlmerb()` must match the
    design's.
  - `check_identifiability()` gains `weights` and `offset`: zero-weight
    observations are left out of the per-group checks, and the per-group
    `glm` fits use them. Its binomial check now flags only all-zero or
    all-one responses, so equal proportions with trials as weights count as
    estimable.
  - The ICM steps pass each group's weights and offset to `rglmb()`.
* Version incremented after 0.6.0 was submitted to CRAN (December 2026),
  so further changes do not reuse a submitted version number.
* The ICM posterior mode for non-Gaussian mixed models now uses the same
  convergence tolerance (`1e-6`) on the point-estimate path
  (`rglmerb(simulate = FALSE)`, used by `lmebayes::glmerb(simulate = FALSE)`)
  as on the sampler path. It was `1e-10`, which the iteration can fall short
  of after 200 iterations even when it has converged, giving a spurious
  non-convergence warning.
* `rglmerb()`: the automatic top-up now shows a progress bar whenever the
  main stage does (`progbar = TRUE` or `verbose = TRUE`). Previously it
  followed `progbar` alone, so a run with `progbar = FALSE` and the default
  `verbose = TRUE` showed a bar for the main stage but none for the top-up.
* Gamma generalized linear mixed models now run: the fixed observation-level
  dispersion (required for `Gamma()`) is passed to the posterior-mode (ICM)
  step and to the curvature weights behind the convergence certificate
  (including the pilot-stage bound). Before, the dispersion check required it while
  `glmerb_posterior_mode()` rejected it, so no Gamma GLMM could be fitted.
* `model_setup()` and `Prior_Setup_GLMM()`: a reference `lmer`/`glmer` fit
  that ends with a convergence warning is refitted once from its own
  estimates, as `?lme4::convergence` recommends (for `glmer`, with the
  `bobyqa` optimizer unless `control` was given); the restart is used when it
  converges cleanly (with a message), and the warning is shown only if it
  does not.
* `Prior_Setup_GLMM()` checks the reference fit's fixed-effect covariance
  against the `RX`-based one. If they differ by more than a factor of 2, it
  warns and builds the prior covariances from the one with the larger
  standard errors. Before, an unreliable numerical Hessian could give a far
  too strong "weak" prior. The check is stored as `reference.vcov_check`.
* `Prior_Setup_GLMM(start = )` no longer passes the starting values to the
  random-intercept-only null model, which has fewer parameters.
* `Prior_Setup_GLMM()` now stops when the population (level-2) design,
  restricted to the estimable groups, is not full column rank
  (`design$popef.rank_ok`, from `check_identifiability()`). This was
  documented as required but not enforced. The data then do not identify
  those population coefficients, so the reference-fit estimates behind the
  default priors are likely invalid; informative priors can still be set
  directly.
* Gamma models: `model_setup()` now also fits a `glmmTMB` reference model,
  and `Prior_Setup_GLMM()` calibrates the priors from it
  (`calibration_source = "glmmTMB"`) and returns its maximum-likelihood
  dispersion as `group.dispersion`, to pass to the samplers. `glmer()`
  reports a moment-type dispersion for Gamma models that it does not use in
  its own conditional modes (they are those of dispersion 1).
* Binomial (all links) and Poisson models now also calibrate their priors
  from the `glmmTMB` reference fit. For canonical links (logit, Poisson log)
  `glmer()` and `glmmTMB` give the same fit; for probit and cloglog
  `glmmTMB` reaches a higher Laplace log-likelihood and converges without
  warnings where `glmer()`'s default optimizer can stop short. A `glmer()`
  convergence problem is then only a warning. Gaussian models keep `lmer()`
  (with `dispformula = ~1`). In `glmmTMB` reference fits,
  `(a || g)` terms are written as `diag(a | g)`, and non-Gaussian models
  are fitted by maximum likelihood rather than REML.

# glmbayesCore 0.6.0

This release adds Bayesian linear and generalized linear mixed models to
glmbayesCore. It covers all changes since the CRAN release 0.5.4.

## Bayesian mixed models (new)

* `summary()` for `rlmerb()`/`rglmerb()` fits now compares against the
  classical fit stored on the `model_setup()` design, whatever the source of
  the priors (`glmmTMB` for binomial, Poisson and Gamma models, `lmer` for
  Gaussian ones; the fit `Prior_Setup_GLMM()` calibrates from), labels its
  columns with that fit's name,
  and records it as `reference_label`. For `rglmerb()` fits the reference
  fixed-effect columns were `NA` before, because the summary looked only for
  an `lmer` fit. The Gamma `Residual` row now shows `glmmTMB`'s
  maximum-likelihood dispersion.
* `rlmerb()` and `rglmerb()` simulate from the posterior of linear and
  generalized linear mixed models with a single grouping factor and known
  between-group variances (`dNormal()` population priors). They come with
  `print()` and `summary()` methods, and `print_groupef()` shows the
  group-level draws. These are the engines behind the formula interfaces in
  **lmebayes**. Estimated between-group variances, and a separate random
  residual variance for each group (a `dGamma_list()` prior), are not yet
  supported: no convergence bound is available for their samplers.
* A setup pipeline prepares the model and its priors: `model_setup()` (an
  `lmer`-style formula, including `dispformula` for Gaussian models),
  `check_identifiability()`, `Prior_Setup_GLMM()`, `pfamily_list()`,
  `dGamma_list()`, `Prior_SetupGroup()` and `normalize_group()`. The groupwise
  samplers `rNormal_reg_group()` and `rNormalGLM_reg_group()` provide the
  group-level building block.
* The underlying engines are exported for developers:
  `rLMMNormal_reg()`, `rLMMindepNormalGamma_reg()` (with their `_known_vcov`
  variants) and `rGLMM_reg_known_vcov()`.
* New dependencies: **lme4**, **Matrix**, **reformulas** and **glmmTMB** for
  model setup and reference fits (public APIs only), and **loo** for Pareto
  smoothed importance sampling.

## Sampling algorithms for mixed models

* Gaussian models with a fixed residual variance, or a single pooled
  `dGamma()` residual dispersion, are sampled with independent draws from the
  exact posterior; no Markov chain is run. With a fixed residual variance,
  `sim_method = "TWO_BLOCK_GIBBS"` runs a two-block Gibbs sampler instead,
  whose run length is set from the total-variation bounds of Nygren (2020).
* Non-Gaussian models use a two-block Gibbs sampler started at the joint
  posterior mode. The number of sweeps is certified by explicit convergence
  bounds for a ridge-modified posterior (Nygren 2026), and Pareto smoothed
  importance weights carry the draws to the true posterior.
* `two_block_rate()`, `two_block_tv_bound()` and `two_block_l_for_tv()`
  compute the convergence rate and the sweep count for a target accuracy.
  `plot_mean_convergence()` and `plot_var_convergence()` show convergence
  across replicate chains.

## Regression samplers

* `rindepNormalGamma_reg()` (independent Normal–Gamma prior) now uses a new
  one-dimensional sampler for the precision by default and, with the default
  `max_disp_perc = 1`, samples the full dispersion support rather than a
  truncated window. The earlier envelope sampler remains available through
  `options(glmbayesCore.ing_sampler = "envelope")`.
* New prior simulation functions `rNormal_prior()`, `rGamma_prior()`,
  `rGamma_Conjugate_prior()`, `rNormal_Gamma_prior()`,
  `rIndependent_Normal_Gamma_prior()` and `rBeta_prior()` draw from a
  `prior_list`. `pfamily` objects now carry the matching function as `pfun`,
  for prior predictive checks.
* Binomial likelihoods are computed with the new `dbinom_raw()`, which is more
  accurate when fitted probabilities are near 0 or 1. Non-integer weights are
  now used as given instead of being rounded; results for integer counts are
  unchanged.

## Documentation

* Vignettes are renamed to a single `Core-NN` series (the former
  `Chapter-A02` to `Chapter-A12` become `Core-02` to `Core-10`), with a new
  package overview in `Core-01` and the OpenCL installation guide in
  `Core-11`.
* New vignettes cover the mixed models: mixed-model design and priors
  (`Core-20` and its supplements S01–S04), the two-block Gibbs implementation
  (`Core-25`, `Core-26`), convergence theory and implementation for Gaussian
  models (`Core-27`, `Core-28` with S01–S03) and for log-concave models
  (`Core-29` with S01–S03, `Core-30`).
* Help pages are grouped into families (modeling, simulation, mixed-model
  setup, mixed-model distribution and simulation functions, two-block
  convergence tools) and point to the vignettes that derive each method.

# glmbayesCore 0.5.4

## Bug fixes

* **`residuals.rglmb()` / `residuals.rlmb()` / `residuals.summary.rglmb()`:**
  Fixed the `ysim` argument to substitute for the **observed response** `y`
  (fitted value held fixed at each draw), not the reverse. The previous
  behavior substituted `ysim` for the fitted value while holding `y` fixed,
  which does not correspond to a standard posterior-predictive residual check
  and contradicted this function's own `ysim` ("simulated responses")
  documentation. The corrected convention matches **glmbayes**'s
  `residuals.glmb()` (simulate new response data, recompute residuals against
  the same fitted values, and compare to the actual residuals for outlier
  diagnostics) — the two packages' `ysim` semantics were inconsistent since
  this function was added post-split; they are now aligned. Behavior for the
  default case (`ysim = NULL`) is unchanged.

* **Configure (Linux/macOS):** `-DUSE_OPENCL` is set only when a **non-PoCL**
  OpenCL platform exposes at least one **GPU** device (same policy as
  **glmbayes** 0.9.75). PoCL-only ICD stacks (typical on CRAN debian-gcc
  incoming) no longer enable OpenCL at compile time, so kernel builds do not
  touch `~/.cache/pocl` (avoids incoming NOTE on `tempfile_*` there). Real GPU
  installs (NVIDIA/AMD/Intel) are unchanged. `configure.win` is unaffected
  (Windows never ran a runtime OpenCL probe).

* **Configure policy:** Removed `tools/rcpp_include.R` / `tools/patch_rcpp_function_h.R`
  and the `glmbayes_getRegisteredNamespace` compatibility shim (`src/glmbayes_getRegisteredNamespace.{cpp,h}`)
  from `configure` and `configure.win`. Builds now rely on standard
  **`LinkingTo: Rcpp`** and the CRAN **Rcpp (>= 1.1.1)** requirement instead of
  probing/patching `Rcpp/Function.h` or recommending a GitHub install of Rcpp
  (same policy fix as **glmbayes** 0.9.73/0.9.75).

* **CI:** Replaced `.github/workflows/rhub.yaml` with the current
  **glmbayes** version, removing dead matrix/report logic that referenced the
  now-removed `tools/patch_rcpp_function_h.R` script.

# glmbayesCore 0.5.3

## Bug fixes

* Windows builds now link against the TBB libraries provided by
  **RcppParallel** (`RcppParallel::RcppParallelLibs()` and
  `-DRCPP_PARALLEL_USE_TBB=1` in `configure.win`). This fixes undefined
  reference errors to `tbb::detail::r1::wait_on_address` /
  `notify_by_address_one` seen on current Windows toolchains
  (win-builder).

* Cap RcppParallel to 2 threads in the `pfamily`, `Prior_Setup`, and
  `simfuncs` examples (`\dontshow{setThreadOptions(numThreads = 2)}`)
  so CRAN checks do not report “CPU time > 2.5 times elapsed time”.
  Default parallel sampling for users is unchanged.

# glmbayesCore 0.5.2

## Initial CRAN submission

* First CRAN release of **glmbayesCore**. This package provides the compiled
  sampling engine and related “core” R interfaces (prior families, matrix-level
  samplers such as `rglmb` / `rlmb`, envelope construction, and optional OpenCL
  acceleration) that previously lived inside **glmbayes** and are now packaged
  separately for reuse.

* End users of Bayesian GLM/LM modelling should continue to use **glmbayes**
  for the formula interface and S3 methods. **glmbayesCore** is the developer
  / backend layer those packages build on.

* Future work includes pointing **glmbayes** (and other downstream packages)
  at this Core package as their shared sampling engine, so that the iid
  envelope stack is maintained in one place.

* Version **0.5.2** (rather than 0.1.0) reflects that the engine API is already
  substantially complete from its prior life inside **glmbayes**, while leaving
  room for integration-driven releases before a 1.0.0 freeze.
