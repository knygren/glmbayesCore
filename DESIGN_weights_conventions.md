# Prior weights: precision versus frequency conventions

Design note for glmbayesCore / lmebayes (not part of the package build).
Status: **decision pending**. This note records what the code and the
reference packages do today, so the choice can be made once and applied
everywhere.

## 1. The two conventions

For a Gaussian (or Gamma) response with prior weights w_i, there are two
self-consistent readings.

**Precision (variance) weights.** Observation i has variance sigma^2 / w_i:

  y_i ~ N(mu_i, sigma^2 / w_i),
  log L = sum_i [ 0.5 log w_i - 0.5 log(2 pi sigma^2) - w_i r_i^2 / (2 sigma^2) ].

Each observation contributes -0.5 log sigma^2 once, so the sigma^2 term is
-(n/2) log sigma^2, with n the number of (positive-weight) observations. For
integer weights, y_i can be read as the mean of w_i unit-weight
observations.

**Frequency (replication, case) weights.** Observation i stands for w_i
identical copies:

  log L = sum_i w_i [ -0.5 log(2 pi sigma^2) - r_i^2 / (2 sigma^2) ].

The sigma^2 term is -(sum_i w_i / 2) log sigma^2.

**Where they agree and differ.**
- Both give the same weighted quadratic sum_i w_i r_i^2 / sigma^2, so the
  posterior of the coefficients *given* sigma^2 (or phi) is identical.
- They differ only in the exponent of sigma^2 (n against sum w), and hence
  in sigma^2's posterior, and therefore in the coefficients' marginal
  uncertainty.
- Binomial (trials) and Poisson weights have no dispersion parameter, so
  only df-based quantities differ for them.

## 2. What R's reference fits do (checked empirically)

Every weight set to 2, on `lme4::sleepstudy` (`Reaction ~ Days`, with
`(1 | Subject)` for the mixed models). Under the precision reading the
dispersion doubles; under the frequency reading it is the same as fitting
the data stacked twice.

| Fit | unweighted | weights = 2 | ratio | convention |
|---|---|---|---|---|
| `lm()` | 2276.69 | 4553.39 | 2.000 | precision |
| `glm(gaussian)` | 2276.69 | 4553.39 | 2.000 | precision |
| `lmer()` (ML) | 954.53 | 1909.06 | 2.000 | precision |
| `glmmTMB(gaussian)` | 954.53 | 904.29 | 0.947 | frequency (stacked data: 904.29) |
| `glm(Gamma(log))` (phi) | 0.02 | 0.05 | 2.000 | precision |
| `glmmTMB(Gamma(log))` (phi) | 0.01 | 0.01 | 0.948 | frequency |

(glmmTMB 1.1.8, lme4 1.1.35.1. Worth rechecking on current versions.)

- R's `lm()` documentation describes weights as inversely proportional to
  the variances, or, for integer weights, each y_i as the *mean* of w_i
  unit-weight observations.
- glmmTMB's documentation says "weights, as in glm"; in fact it multiplies
  each observation's log-likelihood by its weight. Its developers describe
  it that way on R-sig-mixed-models (2019).
- So **R itself is split**: lm / glm / lmer use precision weights, and
  glmmTMB uses frequency weights.

## 3. What glmbayesCore does today

### Single-level models: frequency weights throughout

| Path | Where | Dispersion shape term |
|---|---|---|
| `Prior_Setup()` | `R/prior.R` ~l.405–422 | `n_effective = sum(weights)`; comment: "Gaussian/Gamma treat weights as replication weights" |
| Conjugate Normal–Gamma (`rNormalGamma_reg`) | `src/rNormalGammaReg.cpp` l.58–66 | `a_post = shape + sum_wt / 2` |
| Independent Normal–Gamma, `phi1d` (default) | `R/ing_phi1d.R` l.6, 50, 62, 396–397 | `n_w = sum(weights)` |
| Independent Normal–Gamma, envelope (legacy; being phased out, see §8) | `src/block_rIndepNormalGammaReg.cpp` l.1721, 1796–1801; `src/EnvelopeCentering.cpp` l.99; `src/EnvelopeOrchestrator.cpp` l.67 | `shape + n_w / 2`, `n_w = sum(wt)` |
| Conjugate Gamma (identity link) | `R/simfunction.R` ~l.776–780 | `shape0 + sum_w * lik_shape` |
| Prior guard | `R/ing_prior_guard.R`, `R/simfunction.R` l.1287–1298 | `n_prior <= n_w = sum(weights)` |

### Mixed models: mixed conventions

| Path | Convention |
|---|---|
| Gaussian reference fit (`lmer`) | precision |
| Non-Gaussian reference fits and Gaussian per-group dispersion (`glmmTMB`) | frequency |
| Pooled `dGamma()` sigma^2 route (`R/lmm_pooled_sigma2.R`, as changed on 27 Dec) | precision: `n_obs` counts positive-weight observations |
| Per-group dispersion calibration (`R/mer_prior_helpers.R`, `n_j` = group sizes) | precision (counts); the route itself is not supported |
| Coefficients given the dispersion (exact and two-block routes) | the same under both |

### Found while auditing

- **`Prior_Setup_GLMM()`'s Gaussian sigma^2 prior barely responds to the
  weights.** With the test weights (mean about 2), `group.dispersion` moved
  from 748.6 to 749.3, and `group.ing_prior` (shape, rate, window) was
  essentially unchanged. Meanwhile the posterior mode of sigma^2 under the
  precision convention moved from 651 to 1145. So the sigma^2 calibration
  appears to ignore the weights. This needs checking under whichever
  convention is chosen.
- **The pooled mixed-model sigma^2 route does not use `phi1d`.** It was
  written on 19 Dec, three hours after `phi1d` became the default and three
  days before Core-05's proof was written up. Its interior envelope (chords
  raised by the excess at finitely many check points) has no proof, and it
  failed in practice ("target exceeded the envelope after repeated
  rebuilds", n = 4000). The mixed-model sigma^2 marginal is exactly
  `phi1d`'s problem in stacked form: design `blockdiag(Z_j)`, prior mean
  `H mu_gamma`, prior covariance `I_J (x) Psi + H Sigma_gamma H'`. So the
  fix is to call `phi1d`, and the weights convention must be settled first,
  because `phi1d` uses sum(weights).

## 4. Fitting frequency weights in the reference packages

- **`lm()` / `glm()` / `lmer()`:** a known limitation. Weights are
  precision weights. With frequency weights the coefficients are right, but
  sigma^2, the standard errors, the residual df, logLik and AIC are not.
  Standard workarounds: expand the data (`d[rep(seq_len(nrow(d)), w), ]`),
  or for `lm()` correct the df by hand. Binomial and Poisson models are
  affected only through df-based quantities.
- **`glmmTMB()`:** frequency weights, as the default behaviour.
- **Sampling (survey) weights** are a third concept: the `survey` package,
  not `weights =`.

## 5. Options

**A. Precision weights everywhere** (match lm / glm / lmer).
- Change the sigma^2 / phi shape terms in §3 from sum(w) to the number of
  positive-weight observations, single-level code included.
- `phi1d` and its Core-05 lemmas need re-checking with n in place of n_w
  (Assumption A's shape_floor uses sum(weights) - rank).
- glmmTMB reference fits would then disagree on the dispersion when weights
  are present. That affects Gamma models (phi from glmmTMB) and per-group
  Gaussian dispersion, so it would need a precision-weights reference or an
  adjustment.
- Breaking change for existing glmbayes users who pass weights to Gaussian
  or Gamma models.

**B. Frequency weights everywhere** (match glmmTMB and the current
single-level code).
- Change only the mixed-model pooled sigma^2 route back to sum(w) (it then
  reuses `phi1d` unchanged).
- The Gaussian reference fit is `lmer`, so its sigma^2 would disagree with
  the Bayesian fit when weights are present. Either fit the Gaussian
  reference with glmmTMB when weights are present, or calibrate from
  frequency-weighted quantities.
- No change for existing single-level users.

**C. Support both, with an explicit argument** (for example
`weights_type = c("frequency", "precision")`).
- Most general, but every path in §3 gains a branch, and each reference fit
  must match the chosen type.

**Documentation in all cases.** State the convention on every function that
takes `weights` (`glmb`, `lmb`, `rglmb`, `rlmb`, `lmerb`, `glmerb`,
`rlmerb`, `rglmerb`, `model_setup`, `Prior_Setup`, `Prior_Setup_GLMM`),
with the sigma^2 consequence spelled out, and how to obtain the other
reading (expand the data, or rescale).

## 6. Open questions

1. Which option (A, B or C)?
2. If A: does Core-05's proof go through with n in place of n_w? (It should;
   it only needs the shape floor to be positive.)
3. Whatever the choice: fix `Prior_Setup_GLMM()`'s sigma^2 calibration to
   use the weights consistently (§3, "Found while auditing").
4. Replace the pooled mixed-model sigma^2 envelope with `phi1d` (§3).

## 7. Further findings (27 Dec, afternoon)

### 7.1 When the conventions coincide (Gaussian)

- The two log-likelihoods differ only in the exponent on sigma^2 (n_+
  against sum w) and in the constant 0.5 sum log w. So when sum w = n_+ the
  posteriors are identical.
- In general, with w* = w / mean(w), the precision likelihood in sigma^2
  equals the frequency likelihood with weights w* in sigma*^2 = sigma^2 /
  mean(w). Frequency code fed normalized weights therefore gives the exact
  precision posterior, provided the sigma^2 prior is rescaled by mean(w) on
  the way in and the draws are multiplied by mean(w) on the way out.
- Gamma has no such equivalence: lgamma(w_i/phi) against
  w_i * lgamma(1/phi).
- Poisson and binomial have no dispersion, so the coefficient posterior is
  the same under every reading (frequency, trials or rate).

### 7.2 How lm / glm / lmer actually use weights (verified)

- None of them rescales the weights.
- `lm()`: `lm.wfit` multiplies the rows of X and y by sqrt(w).
  - sigma^2 = sum w r^2 / (n_+ - p); zero weights are dropped from df and
    logLik.
  - logLik = 0.5 [sum log w - N (log 2 pi + 1 - log N + log sum w r^2)],
    i.e. the precision density (-955.8803 both ways in the check).
- `glm()`: IRLS working weights = prior weight x (dmu/deta)^2 / V(mu).
  - Pearson dispersion / (n_+ - p): precision.
  - AIC is inconsistent: gaussian()$aic is precision (-sum log w), but
    Gamma()$aic is -2 sum w dgamma(y; 1/disp, mu disp) with disp =
    dev / sum(w), i.e. frequency.
- `lmer()`: sqrt(w) scales y, X and Z in the penalized least-squares step,
  so the residual covariance is sigma^2 W^-1.
  - The ML logLik equals the exact precision marginal density,
    N(X beta, tau^2 Z Z' + sigma^2 diag(1/w)): -895.9494 both ways.
- glmbayes equivalent of precision: keep sum w r^2, use n_+ in the sigma^2
  shape, and add 0.5 sum log w only in reported likelihood quantities.

### 7.3 Recent changes in R and lme4

- Neither R nor lme4 has changed the precision convention.
- lme4 2.1-1 treats zero prior weights as observations left out (GH #880;
  previously they changed estimates and gave logLik = -Inf), and
  `simulate()` for weighted lmer now uses residual variance sigma^2 / w
  (GH #1057).
- lme4 2.1-0 changed the scoping of weights and offset objects.
- R-devel 2026: `weighted.residuals()` for glm now returns working
  residuals; `model.frame.glm()` now follows the lm logic.
- Zero weights are an edge case. Keep dropping them (= observation left
  out) and document it.

## 8. Option C (`weight_type`) specification

Scope: the old independent Normal-Gamma envelope code
(`block_rIndepNormalGammaReg.cpp`, `EnvelopeCentering.cpp`,
`EnvelopeOrchestrator.cpp`) is being phased out and is excluded. While it is
still reachable it runs with frequency weights only and stops on
`weight_type = "precision"`.

**Branches on `weight_type`** (through one quantity, `n_eff` = sum(w) for
frequency, n_+ for precision):

1. Gaussian sigma^2 shape: `rNormalGammaReg.cpp` (`a_post = shape +
   n_eff/2`) and `phi1d` (`n_w` -> `n_eff`). The pooled mixed-model sigma^2
   route inherits it once it calls `phi1d` in stacked form.
2. Prior guard: `n_prior <= n_eff`.
3. Calibration:
   - `Prior_Setup()`: `n_effective`, and the dispersion estimate
     sum w r^2 / (n_eff - p).
   - `Prior_Setup_GLMM()` and the per-group `n_j` in `mer_prior_helpers`:
     the same, and fix the calibration that currently ignores the weights.
4. Reference fits:
   - Precision: lm / glm / lmer.
   - Frequency, single-level: the same coefficients, with the dispersion
     rescaled exactly by (n_+ - p) / (sum w - p).
   - Frequency, mixed: glmmTMB. There is no simple rescaling, because tau^2
     changes as well.
   - Gamma phi: glm Pearson for precision, glmmTMB for frequency.
5. Reported likelihood metrics, simulation and df: see section 9.
6. Gamma with phi sampled (roadmap item 4): reject precision until a sampler
   with the lgamma(w_i/phi) terms has its own certificate.

**Does not branch:**
- coefficients given the dispersion (exact iid, two-block, fixed-dispersion
  rlmerb/rglmerb, Gaussian and Gamma with known phi);
- the conjugate Gamma path (shape0 + sum w * k, same kernel in mu);
- the Poisson and binomial posteriors;
- identifiability checks, offsets, zero-weight handling.

**Plumbing:**
- The argument goes on every function that takes `weights`: glmb, lmb,
  rglmb, rlmb, lmerb, glmerb, rlmerb, rglmerb, model_setup, Prior_Setup,
  Prior_Setup_GLMM.
- The type is stored on the design and on the prior object, and fitting
  functions stop if the prior's type differs from the fit's.
- Default: frequency, so existing results don't change.

**Tests:**
- Frequency with integer weights = the fit to data expanded with `rep()`.
- Precision matches lm / lmer.
- With sum w = n_+, both types give identical posteriors.

## 9. Impact on reported metrics

Key finding: glmbayes's **likelihood metrics already use precision
weights**, while its **Gaussian dispersion samplers use frequency
weights**. A weighted Gaussian fit with sigma^2 sampled therefore mixes the
two conventions today. A weighted Gamma fit will do the same once phi is
sampled.

### 9.1 glmbayes (and the glmbayesCore code it calls)

**The same under both conventions (no change):**
- Deviance residuals (`residuals.glmb`, `.residuals_rglmb_draws`):
  sign(y - mu) sqrt(dev.resids(y, mu, w)) = sqrt(w) x unit deviance.
- Pearson residuals, and the reported `deviance` (sum w d, which `glmb()`
  fills from those residuals).
- Poisson f1 (w x -log dpois) and binomial f1 (dbinom with w trials).

**Precision form today:**

| Item | Where | Precision form | Frequency form needed |
|---|---|---|---|
| Gaussian f1 | `src/famfuncs_gaussian.cpp` `f1_gaussian` | -sum log N(y; mu, sd = 1/sqrt(wt)), wt = w/sigma^2 (includes 0.5 sum log w) | -sum w log N(y; mu, sigma) |
| Gamma f1 | `src/famfuncs_Gamma.cpp` `f1_gamma` | dgamma(shape = w/phi, scale = mu phi / w) | sum w log dgamma(y; 1/phi, mu phi) |
| logLik | `glmbayes/R/logLik.glmb.R` | -f1(wt = w/dispersion) | via f1 |
| DIC, pD, Dbar, Dthetabar | `DIC_Info()` (glmbayesCore and glmbayes `R/dic_info.R`), called from `glmb()`, `lmb()`, `summary.rglmb()` | via f1 | via f1 |
| Residual df | `summary.glmb` (`length(y) - pD`), `anova.glmb` (`nobs - pD`) | n | sum w - pD |
| `simulate.glmb` | `glmbayes/R/simulate.glmb.R` | Gaussian sd = 1/sqrt(w); Gamma shape = w; Poisson rpois(mu) (frequency reading) | see below |

**What changes under each convention:**
- **DIC, fixed dispersion:** Dbar and Dthetabar shift by the same constant,
  so DIC shifts and pD is unchanged.
- **DIC, sampled dispersion:** the log sigma^2 term enters with coefficient
  sum w instead of n, so pD itself changes.
- **`simulate()`:**
  - Gaussian: precision draws one observation with sd sigma/sqrt(w).
    Frequency draws one replicated copy with sd sigma, so that the observed
    residual sqrt(w)(y - mu) is comparable in a posterior predictive check.
  - Gamma: shape w/phi (precision) against 1/phi (frequency).
  - Poisson: the posterior is the same, but simulation is not. Under the
    rate reading y is a mean count and the draw is rpois(w mu)/w; the
    current rpois(mu) matches the frequency reading.
  - Binomial: weights are trials either way.

### 9.2 lmebayes

- `lmerb()` reports no DIC, logLik, residuals or simulation (no such
  methods exist in lmebayes or in glmbayesCore's mixed-model code). Weights
  reach only the sigma^2 sampler (the pooled route's `n_eff`); the fixed
  sigma^2 modes are the same under both conventions.
- `glmerb()` DIC (`lmebayes/R/glmerb.R`, about l.680-728) uses the same f1
  with wt (wt/phi for Gamma, phi fixed):
  - Poisson and binomial: the same under both.
  - Gamma: precision form; a frequency branch shifts DIC by a constant and
    leaves pD unchanged.
  - No effect today: `glmerb()` still stops on non-default weights
    (step 4 pending).
- `Prior_SetupGroup` / `mer_prior_helpers`: per-group sigma^2 =
  rss / (n_j - p) and df_j = n_j - p_re (precision counting).
- `summary.rlmerb` reference comparisons: the reference dispersion must
  match the type (lmer for precision, glmmTMB for frequency).

### 9.3 Effort for each option

- **Precision everywhere** is the cheapest consistent state, because the
  metrics already use it. It changes only the shape term (`rNormalGammaReg`,
  `phi1d`) and `Prior_Setup`'s `n_effective`. Cost: existing weighted
  Gaussian sigma^2 posteriors change.
- **Frequency everywhere** keeps those posteriors. Cost: Gaussian and Gamma
  f1 (C++), `simulate()` and df change, and DIC/logLik stop lining up with
  lm / glm / lmer.
- **`weight_type`** needs both. Most of the new code is the frequency branch
  of f1, simulate and df (Gaussian, Gamma; simulate also for Poisson).

## 10. Pre-existing bugs found (independent of the decision)

1. **`simulate.glmb` ignores the dispersion** for Gaussian and Gamma (sd =
   sqrt(1/wt), shape = wt, wt = raw prior weights). The Gaussian draws are
   wrong unless the caller passes w/sigma^2 as `prior.weights`. The
   documented examples pass `weights(fit)` and are binomial.
2. **`glmb()` computes DIC differently with and without an offset.** With an
   offset and a fixed dispersion it multiplies DIC by `sim$dispersion`
   (`glmbayes/R/glmb.R`, about l.361-376); without an offset that line is
   commented out (about l.415). For Gaussian with fixed sigma^2 != 1, or
   Gamma with fixed phi, plus an offset, DIC is scaled by sigma^2 or phi.
