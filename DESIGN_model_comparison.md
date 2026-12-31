# Comparable likelihood methods across glmbayes / glmbayesCore / lmebayes

Plan, 30 Dec 2026. Goal: the same data fitted with a pooled model, a
hierarchical model and separate per-group models must give DIC (and related
criteria) that can be compared directly:

| Pooling | Gaussian | GLM (binomial, Poisson, Gamma) |
|---|---|---|
| complete (one coefficient vector) | `lmb()` / `rlmb()` | `glmb()` / `rglmb()` |
| partial (hierarchical) | `lmerb()` / `rlmerb()`, `glmerb(gaussian())` / `rglmerb(gaussian())` | `glmerb()` / `rglmerb()` |
| none (one fit per group) | `lmbBlock()` | `glmbBlock()` |
| (several responses) | `lmb(cbind(...))` (`mlmb`) | n/a |

## 1. Decision: one observation-level deviance

DIC is computed for every function from the same observation-level deviance

    D(theta) = -2 * sum_i log p(y_i | eta_i(theta), phi, w_i)

where `eta_i` is the observation's linear predictor (offset included) under
the model's own parameterisation, `phi` the dispersion (Gaussian sigma^2,
Gamma phi; 1 otherwise) and `w_i` the prior weight read under the fit's
`weight_type`. The three pooling levels differ only in how `eta_i` is
parameterised (one `beta`; `beta_j ~ N(W_j gamma, Psi)`; separate `beta_j`).

Why this focus and not the marginal one (integrating `beta_j` out): the
no-pooling model has no population distribution to integrate over, so a
marginal DIC cannot be compared across all three. At the observation level,
pD of the hierarchical model lies between that of complete pooling (about p)
and no pooling (about J q), and moves towards either as Psi shrinks or grows
(Spiegelhalter et al. 2002, their hierarchical example). This is the
criterion for predicting new observations in the same groups (the conditional
AIC of Vaida and Blanchard 2005); prediction for new groups is a different
question that the no-pooling model cannot answer.

### 1.1 The contract (every function, enforced by one helper)

1. **Density**: the full log density including constants, from
   `glmbfamfunc(family)$f1` (Gaussian identity; binomial logit, probit,
   cloglog; Poisson log; Gamma log), as today in `DIC_Info()`.
2. **Weights**: read under the fit's `weight_type`. Precision: `wt = w / phi`
   in `f1`. Frequency: plus the (w, phi, y) term of
   `.glmbayes_frequency_ll_correction()`, added once on the full data
   (never through a wrapper applied to subsets; see the `.glmerb_dic()` fix of
   30 Dec).
3. **Offset**: inside `eta`.
4. **Plug-in for D(theta-bar)**: the posterior mean of each coefficient vector
   at its own level (`beta`; each `beta_j`), and the posterior mean of `phi`
   when it is sampled (mean of `phi`, not of `1/phi`), as `DIC_Info()` does.
5. **Draw weights**: importance weights when the sampler provides them
   (`glmerb()` ridge, PSIS-smoothed, targeting `rwt = 0`), otherwise equal.
6. **Data identity**: the comparison is valid only for the same rows, response
   representation, weights, offset and `weight_type`. Aggregated binomial
   (proportion plus trials) and the Bernoulli rows differ by the
   `log choose(n_i, y_i)` constant, so compare fits of the same
   representation.

### 1.2 What must also match between fits being compared

- **Dispersion treatment.** A sampled phi adds about 1 to pD; a fixed phi
  adds nothing. `lmbBlock()` / `glmbBlock()` fit each block with its own
  prior, so a sampled phi is a separate phi_j per block: that is part of the
  no-pooling model being compared, and the summary should say so.
- **Priors.** pD depends on prior strength; the comparison is of models
  including their priors. Defaults from `Prior_Setup()` / `Prior_Setup_GLMM()`
  / `Prior_SetupGroup()` are the reference.

## 2. One shared engine (glmbayesCore)

New internal helpers (one file, `R/obs_loglik.R`):

- `.glmbayes_obs_loglik(eta, y, family, wt, phi, weight_type, lik_shape)`:
  pointwise log-likelihood, `S x n` (draws by observations) from an `S x n`
  matrix of linear predictors and a length-1 or length-S `phi`. Built on
  `f1` row by row (or vectorised per family), plus the frequency term.
- `.glmbayes_dic_from_pointwise(ll, ll_bar, w = NULL)`: Dbar, Dthetabar, pD,
  DIC from the pointwise matrix and the plug-in row, with optional draw
  weights.
- Linear-predictor builders per model type:
  - pooled: `eta = offset + X beta_s` (from `coefficients`);
  - hierarchical: `eta_i = offset_i + z_i' beta_{j(i), s}` (from `groupef`,
    long format with `draw` and the group column);
  - blocks: per block as pooled, then stacked in the original row order.

Everything downstream reads the pointwise matrix: DIC, `logLik()` (row sums
or the matrix itself), WAIC and PSIS-LOO.

Memory: S x n doubles (for example 4000 x 10^4 = 320 MB) is too large to keep
on a fit. The helpers compute in chunks of draws and return only sums, except
when a pointwise matrix is asked for explicitly (`logLik(fit, pointwise =
TRUE)`, WAIC, LOO).

## 3. Per-function changes

### 3.1 Gaussian families

| Function | Today | Change |
|---|---|---|
| `lmb()` / `rlmb()` | DIC via `DIC_Info()` (contract holds; frequency term via `famfunc$f1` wrapper on the full data) | Move to the engine; numbers must not change (reference script and a test against today's values). |
| `lmb(cbind(...))` (`mlmb`) | DIC table per response | Same engine per response; `extractAIC()` / `logLik()` per response and summed. |
| `lmerb()` / `rlmerb()` | **no DIC** | New: hierarchical builder from `groupef`; phi fixed, or sampled pooled sigma^2 (`group.dispersion` draws; plug-in its mean); weights, offset, both weight types. `extractAIC.lmerb()`, DIC in `print()` / `summary()`. |
| `glmerb(gaussian())` | returns NULL | Same as `lmerb()`. |
| `lmbBlock()` | sum of block DICs | Same engine per block, stacked; label the per-block sigma^2. Check: `weights` / `offset` are forced in `lmbBlock()`'s frame (as `lmb()` did before 29 Dec), so a column of `data` is likely not found; `weight_type` is not passed to the blocks. |

**Common effects (added 30 Dec 2026).** `lmerb()`, `rlmerb()` and
`glmerb(gaussian())` now fit common effects (`commonef`: fixed effects
without a matching random effect; `PLAN_likelihood_fixed_effects_gaussian.md`).
The observation-level mean is then `offset + X_common alpha + D beta_j`, so
the deviance builder must add `design$X_common %*% alpha` per draw (from
`fit[["commonef"]]`, read with `[[ ]]`; `commonef.mode` / `commonef.means`
for the plug-in), and pD counts alpha with the other parameters. A check:
with alpha moved into the offset at a fixed value, the DIC must not change
except through pD.

### 3.2 GLM families

| Function | Today | Change |
|---|---|---|
| `glmb()` / `rglmb()` | DIC via `DIC_Info()` | Move to the engine; numbers unchanged. Quasi families keep their current handling (no likelihood; DIC not comparable, say so). |
| `glmerb()` / `rglmerb()` | `.glmerb_dic()` (observation level, PSIS weights) | Move to the engine; numbers unchanged (within the PSIS weighting). |
| `glmbBlock()` | sum of block DICs | As `lmbBlock()`, including the weights / offset / `weight_type` check. |
| Gamma dGamma fits (`rGamma_reg`) | coefficients fixed, phi sampled | Engine with S draws of phi and one coefficient vector (as `logLik.glmb()` now does). |

### 3.3 Methods to add (both families)

| Method | lmb / glmb | mlmb | lmerb / glmerb | blmb / bglmb |
|---|---|---|---|---|
| `extractAIC()` (pD, DIC) | exists | add | add for lmerb | add |
| `logLik(pointwise = FALSE)` | exists (per draw) | add | add | add |
| `nobs()` | exists (sum(w) under frequency) | add | add | add |
| `residuals()`, `fitted()` | exist | add | add (conditional on group draws; defaults response for Gaussian, deviance for GLM, as lmer / glmer) | add (stacked) |
| `waic()`, `loo()` | add | add | add | add |

`waic()` / `loo()`: through the **loo** package (Suggests; `loo::waic()` and
`loo::loo()` on the pointwise matrix, with `r_eff` from the draws, which are
independent for the iid samplers). glmerb's ridge draws need the importance
weights; `loo` supports weighted draws only through `E_loo`/manual
reweighting, so for glmerb we report LOO on the PSIS-reweighted pointwise
matrix and say so.

### 3.4 The engine classes in glmbayesCore (`rlmb`, `rglmb`, `rlmerb`, `rglmerb`)

The engines are used directly (and by lmebayes), so they get the same
methods in glmbayesCore itself, not only through the glmbayes / lmebayes
wrappers.

**Principle: the engines stay lightweight.** `rlmb()`, `rglmb()`,
`rlmerb()` and `rglmerb()` are built to be called inside Gibbs samplers
(for example `rlmb(n = 1, ...)` once per sweep), so they compute no DIC,
log-likelihood or residual summaries during a run and store nothing extra.
Every method below is computed **on demand**, when it is called, from what
the fit already carries (draws, design or `y` / `x` / weights / offset,
prior, dispersion). The wrappers (`lmb()`, `glmb()`, `lmerb()`, `glmerb()`)
keep computing DIC at fit time, as `glmb()` and `glmerb()` do today, by
calling the same on-demand functions. Today:

| Class | In glmbayesCore | Elsewhere |
|---|---|---|
| `rlmb`, `rglmb` | `print`, `summary` (with DIC), `residuals` | `extractAIC.rglmb`, `deviance.rglmb` registered by **glmbayes**; `logLik`, `nobs` only through the `glmb` class when glmbayes is loaded |
| `rGamma_reg` | `print`, `summary` | `glmb` methods through the class when glmbayes is loaded |
| `rlmerb`, `rglmerb` | `print`, `summary`, convergence plots | nothing (no DIC, `logLik`, `nobs`, `residuals`, `fitted`) |

Changes:

- `rlmb` / `rglmb` / `rGamma_reg`: `extractAIC()`, `deviance()`, `logLik()`
  (with `pointwise`), `nobs()`, `fitted()` in glmbayesCore on the engine.
  `extractAIC.rglmb` and `deviance.rglmb` move from glmbayes to glmbayesCore
  (glmbayes drops its registrations, so the method is not registered twice;
  `glmb` / `lmb` methods stay in glmbayes and call the same engine).
- `rlmerb` / `rglmerb`: on-demand `extractAIC()` (DIC), `logLik()`,
  `nobs()`, `residuals()`, `fitted()`, and DIC in `summary()` (computed when
  `summary()` is called, as `summary.rglmb()` does; `print()` stays as it
  is). For `rglmerb` the DIC is PSIS-reweighted to `rwt = 0`, as `glmerb()`
  does now; the computation moves from lmebayes' `.glmerb_dic()` into a
  glmbayesCore function that both use.
- `lmerb()` / `glmerb()` (lmebayes) compute their DIC at fit time with that
  same function, and their methods delegate to the glmbayesCore ones, so
  `rlmerb()` and `lmerb()` on the same design give identical values (and
  likewise `rglmerb()` / `glmerb()`, `rlmb()` / `lmb()`, `rglmb()` / `glmb()`).
- Nothing is added to the engines' run path. The one existing per-call
  addition, the frequency-weight wrapper on `famfunc$f1` in `rglmb()` /
  `rlmb()` (a closure, no computation), stays; if even that matters inside a
  Gibbs loop it can move to the methods as well.
- `waic()` / `loo()` for all four engine classes.

Tests: each engine against its wrapper on the same design and draws (identical
DIC, `logLik`, `nobs`), and each engine's methods with glmbayes and lmebayes
not loaded.

### 3.5 A comparison helper

`compare_fits(...)` (lmebayes, which depends on all three packages):
one row per fit with n, sum of weights, weight type, pooling level,
dispersion treatment, pD, DIC and, when asked, WAIC / LOO. It checks that the
fits share rows, response, weights, offset and weight type, and stops (or
warns, with `strict = FALSE`) when they do not.

## 4. Validation

All with the packages' own data and default priors (`Prior_Setup()`,
`Prior_Setup_GLMM()`, `Prior_SetupGroup()`):

1. **Regression**: `lmb`, `glmb`, `glmerb` DIC unchanged after moving to the
   engine (reference script components plus stored values).
2. **Pooling ladder, Gaussian** (sleepstudy, random intercept and slope;
   sigma^2 fixed at one value in all three so pD is about coefficients only):
   pD(lmb) close to p; pD(lmbBlock) close to J q; pD(lmerb) strictly between.
   Limits: lmerb with Psi scaled towards 0 approaches lmb's DIC; with Psi
   scaled up approaches lmbBlock's.
3. **Pooling ladder, GLM** (Poisson and binomial with the package demo data):
   same ordering and limits with `glmb`, `glmerb`, `glmbBlock`.
4. **Exact invariances** (as for the weights work): frequency weights equal
   replicated rows; binomial trials vs Bernoulli rows differ by the known
   choose constant only; offset handled identically across the three.
5. **WAIC / LOO**: agree with `loo` on a hand-built pointwise matrix; in the
   ladder, ordering consistent with DIC on the default examples.

## 5. Rounds

1. **Engine and DIC**: `R/obs_loglik.R`; migrate `lmb`/`rlmb`, `glmb`/`rglmb`,
   `glmerb`/`rglmerb` (no numeric change); an on-demand DIC function in
   glmbayesCore for hierarchical fits (taking over `.glmerb_dic()`), used by
   the `rlmerb` / `rglmerb` methods and at fit time by `lmerb()` /
   `glmerb()` (including `glmerb(gaussian())`); nothing added to the
   engines' run path; `extractAIC()` for `rlmb`, `rglmb`, `rlmerb`,
   `rglmerb`, `lmerb` (moving `extractAIC.rglmb` / `deviance.rglmb` from
   glmbayes to glmbayesCore); blocks on the engine plus the weights /
   offset / `weight_type` fix. Tests 1, 2, 3 (DIC part) and the
   engine-vs-wrapper tests of 3.4.
2. **Methods**: `logLik(pointwise)`, `nobs`, `residuals`, `fitted` for the
   engine classes (`rlmb`, `rglmb`, `rGamma_reg`, `rlmerb`, `rglmerb`) in
   glmbayesCore, and for the mixed, multi-response and block classes in
   lmebayes / glmbayes delegating to them. Tests 4.
3. **`compare_fits()`** and a vignette section (the pooling ladder on
   sleepstudy and on a GLM example). (WAIC / LOO dropped, section 6.)

## 5a. Progress and changes to the rounds (30 Dec 2026)

Round 1 is split by package:

- **1a (glmbayesCore) -- done.** `R/obs_loglik.R`:
  `.lmebayes_hier_dic(fit, w)` (conditional DIC of a hierarchical fit: all
  families, fixed / per-group / sampled pooled phi, precision and frequency
  weights, offset, common effects, importance weights; computed in a loop over
  groups, no pointwise matrix), `extractAIC.rlmerb()`,
  `extractAIC.rglmerb()` (PSIS weights by default), and `dic` in
  `summary.rlmerb()` / `summary.rglmerb()`. Tests against the base R
  densities on hand-built fits (`tests/testthat/test-dic-hierarchical.R`).
- **1b (lmebayes):** `lmerb()` / `glmerb()` compute their DIC at fit time with
  `.lmebayes_hier_dic()`; `.glmerb_dic()` becomes a call to it; `extractAIC()`
  for `lmerb`; DIC in `lmerb`'s print / summary.
- **1c, glmbayesCore part -- done** (so the next glmbayesCore release has
  everything glmbayes needs): `pooled_dic()` (exported, keywords internal) and
  `.rglmb_dic_info()` in `R/obs_loglik.R` (`summary.rglmb()` uses them,
  values unchanged), and `extractAIC.rglmb()` / `deviance.rglmb()` registered
  in glmbayesCore. Found on the way: glmbayes's versions of both methods
  recurse without end on `rglmb` / `rlmb` fits (the summary object is itself
  class `rglmb`); and `DIC_Info()` with one coefficient row and dispersion
  draws (`dGamma()` fits, `lmb()` / `glmb()`) used only the first draw -- the
  new function replicates the row. Tests: `tests/testthat/test-dic-pooled.R`.
- **1c, glmbayes part:** after the glmbayesCore CRAN release; the steps are in
  glmbayes `TODO.md`.
- **1d (blocks): no move to the engine.** `lmbBlock()` / `glmbBlock()`
  already sum per-block DICs from `lmb()` / `glmb()`, which equals the stacked
  observation-level DIC (the blocks are independent), so moving them changes
  nothing. 1d is only the suspected `weights` / `offset` / `weight_type` bug
  in the block functions: confirm, then fix.

## 6. Decisions (confirmed 30 Dec 2026)

Confirmed by Kjell on 30 Dec: items 0-4 and 6 as written; item 5 changed:
**DIC only for now** -- no WAIC / LOO (and no `loo` dependency) in this plan.
The WAIC / LOO parts of sections 2, 3.3, 3.4, 4 (test 5) and 5 (round 3) are
dropped; the pointwise engine keeps them possible later.


0. The engine classes (`rlmb`, `rglmb`, `rGamma_reg`, `rlmerb`, `rglmerb`)
   carry the methods in glmbayesCore, computed on demand only; the engines'
   run path is unchanged; the wrappers compute DIC at fit time with the same
   functions.

1. Observation-level (conditional) DIC as the single criterion, as above.
2. Plug-in: posterior means of the coefficients at each level and of phi
   (not 1/phi).
3. glmerb: DIC and LOO reweighted to `rwt = 0` with the PSIS weights (as now).
4. Block models: keep per-block phi (it is part of the no-pooling model), and
   report it in `compare_fits()`.
5. ~~WAIC / LOO through `loo` in Suggests.~~ Not now (DIC only).
6. `predict()` / `simulate()` for the mixed classes (existing vs new groups)
   stay out of this plan.
