# glmbayesCore

![GitHub release (latest by date)](https://img.shields.io/github/v/release/knygren/glmbayesCore?label=version)
![License: GPL-2](https://img.shields.io/badge/license-GPL--2-blue.svg)
![GitHub Workflow Status](https://img.shields.io/github/actions/workflow/status/knygren/glmbayesCore/R-CMD-check.yaml?label=R%20CMD%20Check)

**glmbayesCore** is the compiled sampling engine that powers the glmbayes
ecosystem. It holds the C++/OpenCL envelope samplers, the family-function
infrastructure, and the R-level prior and simulation interfaces that
downstream packages depend on. End users should install
[glmbayes](https://github.com/knygren/glmbayes) rather than this package
directly. Backend documentation is in the package vignettes (see
[Vignettes](#vignettes)).

The relationship to the broader ecosystem parallels how `StanHeaders` /
`rstan` serve as the compiled backbone for `rstanarm`: **glmbayesCore** is
the infrastructure layer; **glmbayes** and the in-development **lmebayes**
are the user-facing packages built on top of it.

**Current status.** This package holds the iid GLM/LM engine used by
**glmbayes** and the mixed-model layer used by **lmebayes** when the
between-group variances are known: design and prior setup, the two-block
Gibbs drivers `rlmerb()` and `rglmerb()`, and their engines. Estimated
between-group variances are still developed in the temporary
[lmebayesCore](https://github.com/knygren/lmebayesCore) package and will move
here once they are stable.

---

## Installation

**GitHub / R-Universe** (recommended for developers):

```r
install.packages("glmbayesCore",
                 repos = c("https://cloud.r-project.org",
                           "https://knygren.r-universe.dev"))
```

**From source** (required for OpenCL GPU support):

```r
install.packages("glmbayesCore", type = "source",
                 repos = "https://knygren.r-universe.dev")
```

OpenCL requires a source install of **glmbayesCore** with GPU-capable drivers; see
[Core 11 — GPU acceleration using OpenCL](https://knygren.r-universe.dev/articles/glmbayesCore/Core-11.html)
and [Core 08](https://knygren.r-universe.dev/articles/glmbayesCore/Core-08.html)
in [Vignettes](#vignettes) below.

**Dependencies that must be installed first:**

```r
install.packages(c("Rcpp", "RcppArmadillo", "RcppParallel", "MASS", "Rdpack"))
install.packages(c("opencltools", "nmathopencl"),
                 repos = "https://knygren.r-universe.dev")
```

---

## Package Ecosystem

**Dependency layers:**

```
                ┌─────────────────────────────────────────┐
                │           End-user packages             │
                │   glmbayes  ·  lmebayes  ·  (others)    │
                └──────────────────┬──────────────────────┘
                                   │ Imports / LinkingTo
                ┌──────────────────▼──────────────────────┐
                │              glmbayesCore               │
                │  iid GLM/LM · LMM/GLMM · OpenCL         │
                │  pfamily · simfunctions · rglmb/rlmb    │
                └──────────────────┬──────────────────────┘
                                   │ Imports
                ┌──────────────────▼──────────────────────┐
                │   opencltools  ·  nmathopencl            │
                │   Rcpp · RcppArmadillo · RcppParallel   │
                └─────────────────────────────────────────┘
```

**glmbayes** adds the formula interface (`glmb()`, `lmb()`), MCMC
diagnostics, and the S3 methods that mirror base R's `lm()` / `glm()`.
**lmebayes** (in development) adds the formula interface for linear and
generalized linear mixed models (`lmerb()`, `glmerb()`). Both import
**glmbayesCore**. **lmebayesCore** holds the remaining mixed-model work,
estimated between-group variances, until it moves here.

---

## Vignettes

The **glmbayesCore** vignettes are grouped into **Parts**, following the
same scheme as **glmbayes**. Vignette numbers (`Core-NN`) are permanent
identifiers and are not renumbered, so a Part need not use consecutive
numbers. Subsections use the `Core-NN-S0M` pattern, as in
**glmbayes** `Chapter-02-S0M`. Appendix-style **`Chapter-A*`** names belong
to **glmbayes** only.

After installing from [R-Universe](https://knygren.r-universe.dev/glmbayesCore), use the
links below or in R: `vignette("Core-01", package = "glmbayesCore")`,
`browseVignettes("glmbayesCore")`.

### Part 1: Orientation

- **Core 01 — Overview of the glmbayesCore package**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-01.html

### Part 2: Estimation and accept–reject sampling

How the iid samplers draw from each posterior, and how `Prior_Setup()`
calibrates the priors they use.

- **Core 02 — Overview of Estimation Procedures**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-02.html

- **Core 03 — Simulation Methods - Likelihood Subgradient Densities**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-03.html

- **Core 04 — Accept–Reject Sampling for Dispersion in Gamma Regression**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-04.html

- **Core 05 — Accept–Reject Sampling for gaussian Regression models with independent normal-gamma priors**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-05.html

- **Core 09 — Implementation Companion for Independent Normal-Gamma**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-09.html

- **Core 10 — Technical Derivations for Priors Returned by `Prior_Setup()`**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-10.html

### Part 3: Envelopes, parallel CPU, and OpenCL

How envelopes are built and how that work is spread across CPU threads or a
GPU.

- **Core 06 — Overview of Envelope Related Functions**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-06.html

- **Core 07 — Parallel Sampling Implementation using RcppParallel**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-07.html

- **Core 08 — Accelerated EnvelopeBuild Implementation using OpenCL**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-08.html

- **Core 11 — Large models: GPU acceleration using OpenCL (backend installation)**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-11.html

### Part 4: Mixed-model design and priors (enabling lmerb)

The setup layer behind `lmerb()` / `glmerb()` in **lmebayes**: design,
identifiability, two-block prior calibration, and conversion to `pfamily`
objects. The user-level tutorials are **glmbayes** Chapters 17 and 18.

- **Core 20 — Mixed-model design and priors in glmbayesCore: overview**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-20.html

  - **Core 20-S01 — Model setup and identifiability** (`model_setup()`, `check_identifiability()`)  
    https://knygren.r-universe.dev/articles/glmbayesCore/Core-20-S01.html

  - **Core 20-S02 — Calibrating mixed-model priors** (`Prior_Setup_GLMM()`)  
    https://knygren.r-universe.dev/articles/glmbayesCore/Core-20-S02.html

  - **Core 20-S03 — From calibrated priors to pfamily objects** (`pfamily_list()`, `dGamma_list()`)  
    https://knygren.r-universe.dev/articles/glmbayesCore/Core-20-S03.html

  - **Core 20-S04 — Row-group priors and samplers** (`Prior_SetupGroup()`, `normalize_group()`, `rNormal_reg_group()`, `rNormalGLM_reg_group()`)  
    https://knygren.r-universe.dev/articles/glmbayesCore/Core-20-S04.html

### Part 5: Two-block Gibbs samplers

The engines behind `lmerb()` / `glmerb()` in **lmebayes**. Each model class
has a theory vignette and an implementation companion. Numbers **Core 25–31**
are reserved for this Part. Estimated between-group variances are still
developed in [lmebayesCore](https://github.com/knygren/lmebayesCore).

**Shared infrastructure**

- **Core 25 — Two-block Gibbs helpers (R)**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-25.html

- **Core 26 — Two-block Gibbs engine (C++)**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-26.html

**Gaussian mixed models with known variance components (`rlmerb()`)**

- **Core 27 — Total-variation bounds for Gaussian two-block Gibbs samplers (Nygren 2020)**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-27.html

- **Core 28 — Implementation companion for `rlmerb()`: overview, model and routes**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-28.html

  - **Core 28-S01 — The exact iid route** (`sim_method = "DEFAULT"`)  
    https://knygren.r-universe.dev/articles/glmbayesCore/Core-28-S01.html

  - **Core 28-S02 — The two-block route and `m_convergence`** (`two_block_rate()`, `two_block_l_for_tv()`, pilot planning)  
    https://knygren.r-universe.dev/articles/glmbayesCore/Core-28-S02.html

  - **Core 28-S03 — Sweep history and convergence plots** (`plot_mean_convergence()`, `plot_var_convergence()`; also for `rglmerb()` fits)  
    https://knygren.r-universe.dev/articles/glmbayesCore/Core-28-S03.html

**Log-concave group likelihoods (`rglmerb()`)**

- **Core 29 — Convergence bounds for two-block Gibbs samplers with log-concave group likelihoods**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-29.html

  - **Core 29-S01 — Supporting lemmas and proofs** (Appendix A, with proof lineage and the external results used)  
    https://knygren.r-universe.dev/articles/glmbayesCore/Core-29-S01.html

  - **Core 29-S02 — Starting values at the ICM point** (Appendix F: joint mode, a priori offsets, Monte Carlo certificate, Newton step)  
    https://knygren.r-universe.dev/articles/glmbayesCore/Core-29-S02.html

  - **Core 29-S03 — Assumptions for common GLM families** (Appendix E: logit, probit, cloglog, Poisson, Gamma)  
    https://knygren.r-universe.dev/articles/glmbayesCore/Core-29-S03.html

- **Core 30 — Implementation companion for `rglmerb()`: ridge weight, certified run length and importance weights**  
  https://knygren.r-universe.dev/articles/glmbayesCore/Core-30.html

- **Core 31 — Piecewise-quadratic approximation of group likelihoods** *(reserved)*

**Reading order.** For the theory alone, read Core 27 and then Core 29;
Core 29 builds on the Gaussian rate of Core 27. For one engine, read its
pair: Core 27 → 28 for `rlmerb()`, or Core 29 → 30 for `rglmerb()`. Core 25
and 26 are reference material for the shared code.

**Core 12** is reserved for a developer guide on adding a new `pfamily`
(today in `inst/ADDING_PFAMILY.md`).

---

## Function overview

Symbols below are exported from **glmbayesCore** today. End users typically
load **glmbayes** (or **lmebayes** for mixed models). The mixed-model setup
functions and the known-variance two-block Gibbs engines are exported here.

### Shared with **glmbayes** (iid GLM / LM)

#### Retain as **glmbayes** re-exports

| Function | Role |
|----------|------|
| `Prior_Setup()`, `Prior_Check()` | Default prior calibration and prior predictive checks |
| `pfamily()`, `dNormal()`, `dNormal_Gamma()`, `dIndependent_Normal_Gamma()`, `dGamma()`, `dBeta()` | Prior-family constructors |
| `multi_prior_setup()`, `multi_rlmb()` | Multi-response Gaussian prior setup / LM sampler |
| `rglmb()`, `rlmb()` | Matrix-level Bayesian GLM / LM samplers |
| `diagnose_glmbayes()` | OpenCL / GPU diagnostic report |

#### Phase out of **glmbayes** (stay in **glmbayesCore**)

| Function | Role |
|----------|------|
| `compute_gaussian_prior()` | Internal Gaussian calibration used inside `Prior_Setup()` |
| `simfunction()`, `glmbfamfunc()` | Simulation registry and GLM family pipeline helpers |
| `rNormal_reg()`, `rNormalGamma_reg()`, `rindepNormalGamma_reg()`, `rGamma_reg()`, `rBeta_reg()`, … | Low-level `simfunction` samplers |
| `rNormalGLM_std()`, `rIndepNormalGammaReg_std()`, `glmb.wfit()`, `glmb_Standardize_Model()` | Standardized envelope path and fitter hooks |
| `EnvelopeBuild()`, `EnvelopeOrchestrator()`, `EnvelopeSize()`, … | Accept–reject envelope machinery |
| `pnorm_ct()`, `rnorm_ct()`, `pinvgamma_ct()`, `rgamma_ct()`, … | Truncated-distribution C++ callbacks |

### Mixed-model setup (exported; used by **lmebayes**)

These functions prepare a single-grouping-factor mixed model for the
two-block Gibbs samplers. They are documented in vignette Part 4
([Core 20](#part-4-mixed-model-design-and-priors-enabling-lmerb)).

| Function | Role |
|----------|------|
| `model_setup()` | `lmer`-style formula → sampler design (`y`, `D`, `group`, `W`), reference `lmer`/`glmer` (and optional per-group-dispersion `glmmTMB`) fit |
| `check_identifiability()` | Within-group (Block 1) and across-group (Block 2) identifiability checks |
| `Prior_Setup_GLMM()` | Calibrated Block 2 (`pop.*`) and Block 1 (`group.*`) priors from the reference fit |
| `pfamily_list()` | Block 2 `dNormal` / `dIndependent_Normal_Gamma` priors, one per random-effect coefficient (also a `Prior_SetupGroup` method) |
| `dGamma_list()` | Per-group measurement-dispersion `dGamma` priors (Gaussian, `dispformula = ~group`); setup only, since the samplers here do not accept them (see below) |
| `Prior_SetupGroup()`, `normalize_group()` | Independent per-group `Prior_Setup()` and row-group partitions |
| `rNormal_reg_group()`, `rNormalGLM_reg_group()` | Conditionally independent groupwise draws (Block 1 building block) |

### Mixed-model engines (exported; known between-group variances)

Documented in vignette Part 5 (Core 25 to Core 30).

| Area | Functions |
|------|-----------|
| Matrix drivers | `rlmerb()`, `rglmerb()` |
| Gaussian engines | `rLMMNormal_reg()`, `rLMMNormal_reg_known_vcov()` and its `_iid()` / `_two_bg()` routes, `rLMMindepNormalGamma_reg()`, `rLMMindepNormalGamma_reg_known_vcov()` |
| Log-concave engine | `rGLMM_reg_known_vcov()` |
| Rate and bounds | `two_block_rate()`, `two_block_rate_from_pfamily_list()`, `two_block_tv_bound()`, `two_block_l_for_tv()` |
| Diagnostics | `plot_mean_convergence()`, `plot_var_convergence()`, `print_groupef()` |

Estimated between-group variances (`dIndependent_Normal_Gamma` population
components) are not accepted by these engines; they remain in
**lmebayesCore**.

### Typical workflows

```r
## iid GLM (what glmbayes::glmb() wraps)
ps  <- Prior_Setup(y ~ x1 + x2, family = poisson(), data = dat)
fit <- rglmb(y = ps$y, x = ps$x, n = 1000,
             pfamily = dNormal(mu = ps$mu, Sigma = ps$Sigma),
             family  = poisson())

## Mixed model (what lmebayes::glmerb() wraps)
design <- model_setup(form, data = dat, family = binomial())
ps     <- Prior_Setup_GLMM(form, data = dat, family = binomial())
fit    <- rglmerb(n = 1000, design = design,
                  pfamily_list = pfamily_list(ps), family = binomial())
```

For a Gaussian mixed model, use `rlmerb()` with `dispprior_list` for the
observation variance: a fixed value (one, or one per group) or a pooled
`dGamma()` prior. A separate random variance per group (`dGamma_list(ps)`)
is not accepted by the samplers in this package, because no convergence
bound is available for that sampler yet; it remains in **lmebayesCore**.

---

## Architecture

### How pfamilies route to simulation functions

A `pfamily` object is a self-contained prior specification. Every constructor
bundles the hyperparameters into a `prior_list` **and** embeds a `simfun`
function pointer. When `rglmb()` draws samples, it calls
`pfamily$simfun(y, x, prior_list, family, ...)` — there is no internal
`switch` on prior type.

```
rglmb(y, x, pfamily = dNormal(...), family = poisson())
          │
          └─► pfamily$simfun  ──►  rNormal_reg()
                                       │
                              family == gaussian?
                              ├── Yes ──► conjugate multivariate normal draw
                              └── No  ──► envelope sampling (Nygren & Nygren, 2006)
                                              │
                                              └──► rNormalGLM (C++)
```

| pfamily constructor | Embedded `simfun` | Posterior path |
|---|---|---|
| `dNormal()` | `rNormal_reg()` | Conjugate MVN draw (Gaussian); subgradient envelope sampling (other families) |
| `dNormal_Gamma()` | `rNormalGamma_reg()` | Conjugate Normal-Gamma draw (Gaussian only) |
| `dIndependent_Normal_Gamma()` | `rindepNormalGamma_reg()` | Exact draw of the precision from its one-dimensional marginal, then the coefficients (Gaussian; non-conjugate) |
| `dGamma(Inv_Dispersion = TRUE)` | `rGamma_reg()` | Gamma prior on inverse dispersion |
| `dGamma(Inv_Dispersion = FALSE)` | `rGamma_Conjugate_reg()` | Conjugate Gamma–Poisson or Gamma–Gamma (intercept-only, identity link) |
| `dBeta()` | `rBeta_reg()` | Conjugate Beta–Binomial (intercept-only, identity link) |

`Prior_Setup()` fits an auxiliary GLM and returns calibrated hyperparameters
on the same scale as the design matrix.

### How simulation functions route to C++ samplers

#### `rNormal_reg()`

```
rNormal_reg(y, x, prior_list, family, ...)
       │
  family$family == "gaussian"?
  ├── Yes ──► direct MVN draw via backsolve / Cholesky
  └── No  ──► EnvelopeOrchestrator (R)
                   ├── EnvelopeBuild (C++)
                   └── rNormalGLM (C++)   [accept-reject; optional OpenCL envelope]
```

#### `rindepNormalGamma_reg()`

```
rindepNormalGamma_reg(n, y, x, prior_list, ...)
       │
  getOption("glmbayesCore.ing_sampler")
  ├── "phi1d" (default) ──► .ing_phi1d_sample()  (R)
  │                              ├── one-dimensional envelope for log precision
  │                              └── accept-reject for tau, then beta | tau ~ normal
  └── "envelope"        ──► rIndepNormalGammaReg (C++)
                                 ├── EnvelopeBuild_Ind_Normal_Gamma per dispersion grid point
                                 └── joint accept-reject over (beta, dispersion)
```

See Core 05 (theory) and Core 09 (implementation).

#### `rGamma_reg()`

```
rGamma_reg(y, x, prior_list, family, ...)
       │
  family$family == "gaussian"?
  ├── Yes ──► rGammaGaussian (C++)
  └── No  ──► rGammaGamma (C++)
```

### How `rglmb()` orchestrates a draw

`rglmb()` validates the `family × pfamily` combination and delegates sampling
to the `simfun` embedded in the `pfamily` object. In **glmbayes**, `glmb()` and
`lmb()` wrap `rglmb()` / `rlmb()` with formula parsing.

```
rglmb(y, x, family = poisson(), pfamily = dNormal(mu, Sigma), n = 1000)
  │
  ├─ 1. Resolve family
  ├─ 2. Unpack pfamily (okfamilies, plinks, prior_list, simfun)
  ├─ 3. Validate combination
  ├─ 4. outlist ← simfun(...)
  └─ 5. Post-process → class c("rglmb", "glmb", "glm", "lm")
```

Adding a new prior family requires a new pfamily constructor and simulation
function — not changes to `rglmb()` itself.

### How the mixed-model drivers route to engines

`rlmerb()` and `rglmerb()` take a `model_setup()` design and a
`pfamily_list()` of population priors. Every population component must be
`dNormal()`, so the between-group variances are known.

```
rlmerb(n, design, pfamily_list, dispprior_list, sim_method, ...)
  │
  REG_ROUTE_TABLE
  ├── fixed sigma^2   ──► rLMMNormal_reg_known_vcov()
  │                        ├── sim_method = "DEFAULT"         ──► exact iid draws         (Core 28-S01)
  │                        └── sim_method = "TWO_BLOCK_GIBBS" ──► certified Gibbs sweeps  (Core 28-S02)
  └── dGamma sigma^2  ──► rLMMindepNormalGamma_reg_known_vcov()  (Gibbs with a dispersion step)

rglmerb(n, design, pfamily_list, family, rwt, tv_tol, ...)
  │
  └──► rGLMM_reg_known_vcov()                                                      (Core 30)
          ├── joint mode by ICM; ridge weight rwt, raised if lambda*_ridge > cap
          ├── sweep count certified for the ridge posterior                       (Core 29)
          ├── n independent chains through the compiled sweep                     (Core 26)
          └── importance weights to the rwt = 0 posterior; optional top-up
```

Each stored draw is the final state of one independent chain, so the draws
are analysed as an iid sample. Estimated between-group variances are rejected
by these drivers and remain in **lmebayesCore**.

---

## For developers

### What is inside

#### C++ sampling engine (`src/`)

The core is organized under the `glmbayes::` namespace:

| Sub-namespace | Key files | Role |
|---|---|---|
| `glmbayes::fam` | `famfuncs.h`, `famfuncs_*.cpp` | Negative log-posterior (`f2`) and gradient (`f3`) for gaussian, poisson, binomial, Gamma |
| `glmbayes::env` | `EnvelopeBuild*.cpp`, `EnvelopeEval.cpp`, `EnvelopeSort.cpp`, `EnvelopeSize.cpp`, `Set_Grid.cpp`, `Set_LogP.cpp` | Piecewise-exponential envelope construction (Nygren & Nygren, 2006) |
| `glmbayes::sim` | `rNormalGLM.cpp`, `rIndepNormalGammaReg.cpp`, `rNormalGammaReg.cpp`, `rNormalReg.cpp`, `rGammaGamma.cpp`, `rGammaGaussian.cpp` | Posterior samplers |
| `glmbayes::sim::group` | `simfuncs_groups.h`, `group_utils.cpp`, `rNormalRegGroups.cpp`, `rNormalGLMGroups.cpp` | Row-group partition, prior layout, groupwise draws |
| `glmbayes::rng` | `rng_utils.cpp` | Thread-safe RNG wrappers for parallel sampling |
| `glmbayes::progress` | `progress_utils.cpp` | Optional progress bar support |
| `glmbayes::sim::twoblock` | `twoBlockGibbs.cpp`, `two_block_groups*.cpp`, `two_block_population*.cpp`, `two_block_sweep.cpp`, `two_block_index_spec.cpp`, `simfuncs_twoblock*.h` | Two-block Gibbs group and population updates and the compiled sweep |

Export wrappers in `export_wrappers.cpp` and `kernel_wrappers.cpp` expose
selected entry points to R via Rcpp.

#### OpenCL kernels (`inst/cl/`)

For systems with an OpenCL-capable device, envelope construction can be
offloaded to the GPU. The `inst/cl/` tree contains family/link `f2`/`f3`
kernels, an OpenCL port of R Mathlib probability functions, and shim headers.
Kernel loading for exploration uses **opencltools**; runtime GPU assembly uses
`kernel_loader.cpp` and `kernel_runners.cpp`.

#### R-level infrastructure (`R/`)

| File | Role |
|---|---|
| `pfamily.R` | Prior-family constructors (`dNormal`, `dNormal_Gamma`, `dIndependent_Normal_Gamma`, `dGamma`, `dBeta`) and the `pfamily()` generic |
| `prior.R` | `Prior_Setup()`, `Prior_Check()`, and helper utilities for default hyperparameters |
| `simfunction.R` | Low-level simulation functions (`rNormal_reg`, `rNormalGamma_reg`, `rindepNormalGamma_reg`, `rGamma_reg`, …) and the `simfunction()` introspection generic |
| `ing_phi1d.R` | One-dimensional precision sampler, the default for `rindepNormalGamma_reg()` |
| `simulationpipeline.R` | `glmbfamfunc()`, envelope R exports, standardized samplers |
| `rglmb.R` / `rlmb.R` | Matrix-input samplers — the primary R-level interface for **glmbayes** |
| `envelopeorchestrator.R` | R orchestration of multi-step envelope building and optional GPU dispatch |
| `compute_gaussian_prior.R` | Gaussian-specific prior calibration utilities |
| `model_setup.R` / `check_identifiability.R` | Mixed-model design extraction, reference `lmer`/`glmer` fit, two-level identifiability |
| `Prior_Setup_GLMM.R` | Block 1 / Block 2 prior calibration for mixed models |
| `pfamily_list*.R` / `dGamma_list*.R` | Calibrated setups → named lists of `pfamily` objects |
| `Prior_SetupGroup.R` / `normalize_group.R` / `simfunction_group.R` | Row-group priors, partitions and groupwise samplers |
| `rlmerb.R` / `rglmerb*.R` | Matrix drivers for Gaussian and log-concave mixed models |
| `rLMM_reg.R` / `rLMMNormal_joint_iid.R` / `rGLMM_reg.R` / `rGLMM_sweep.R` | Mixed-model engines: exact iid route, two-block Gibbs routes, sweep driver |
| `two_block_*.R` / `lmebayes_posterior_icm.R` | Rate and total-variation bounds, pilot planning, posterior mean and mode, sweep history |
| `plot_convergence.R` | `plot_mean_convergence()` and `plot_var_convergence()` |

C++ → R callback inventory (both packages): see **glmbayes**
[`data-raw/CPP_R_CALLBACK_INVENTORY.md`](https://github.com/knygren/glmbayes/blob/main/data-raw/CPP_R_CALLBACK_INVENTORY.md).
Re-scan with `Rscript data-raw/cpp_r_callback_inventory.R` in either package tree.

### Interface levels

#### Level 1 — C++ (via `LinkingTo`)

```cpp
#include "glmbayesCore/famfuncs.h"
#include "glmbayesCore/Envelopefuncs.h"
#include "glmbayesCore/simfuncs.h"
#include "glmbayesCore/R_interface.h"
```

#### Level 2 — R simulation functions

```r
library(glmbayesCore)
fit <- rindepNormalGamma_reg(
  y = y, x = X, n = 2000,
  prior_list = dIndependent_Normal_Gamma(mu, Sigma, shape, rate)$prior_list,
  family = gaussian()
)
```

Level 3, `rglmb()` / `rlmb()` with `pfamily` objects, is the iid workflow in
[Typical workflows](#typical-workflows).

### Extending glmbayesCore

#### Adding a new pfamily

See `inst/ADDING_PFAMILY.md`. In summary:

1. Write a constructor in `pfamily.R` that builds `prior_list` and sets `simfun`.
2. Implement or reuse a simulation function in `simfunction.R`.
3. If a new C++ sampler is needed, add it under `src/`, register via
   `Rcpp::compileAttributes()`, and expose it through `export_wrappers.cpp`.
4. For GPU support, add the corresponding `f2`/`f3` OpenCL kernel under
   `inst/cl/src/` and register it in `kernel_loader.cpp`.

#### Block Gibbs / mixed-model engines

The two-block engines are documented in vignette Part 5, and their routing in
[How the mixed-model drivers route to engines](#how-the-mixed-model-drivers-route-to-engines).

---

## Key References

- Nygren, K.N. and Nygren, L.M. (2006). Likelihood Subgradient Densities. *Journal of the American Statistical Association*, 101(475), 1144–1156. — The accept-reject envelope method at the heart of the non-Gaussian samplers.
- Lindley, D.V. and Smith, A.F.M. (1972). Bayes estimates for the linear model. *Journal of the Royal Statistical Society B*, 34, 1–41. — Conjugate Normal-Gamma foundations.
- Nygren, K.N. (2020). On the total variation distance between multivariate normal densities with applications to two-block Gibbs samplers. Manuscript. — The convergence bounds behind `rlmerb()` (Core 27).
- Nygren, K.N. (2026). Explicit convergence bounds for two-block Gibbs samplers in hierarchical models with log-concave likelihoods. Working paper, draft. — The convergence bounds behind `rglmerb()` (Core 29).
- Gelman, A. et al. (2013). *Bayesian Data Analysis*, 3rd ed. — Reference for prior specifications and dispersion modeling.

A complete bibliography is in `inst/REFERENCES.bib`.

---

## Future plans

- **Reintegrate estimated between-group variances from lmebayesCore:**
  The setup layer and the known-variance engines (`rlmerb()`, `rglmerb()`)
  are now in **glmbayesCore**, and **lmebayes** imports this package. Next,
  merge the estimated-variance (independent Normal–Gamma population) engines
  once their theory is in place, and retire **lmebayesCore**.
- **Sweep-outer drivers and `sweep_history` on all two-block paths:**
  Mixed-model sampling should use a **sweep-outer** loop (all chains
  complete inner sweep `m`, then `m+1`, …) on every route, for consistency
  with `rGLMM_sweep()` / `rGLMM_reg_*`. Each stored draw should attach
  **`sweep_history`** (class `two_block_sweep_history`) so `print()` and
  `plot_mean_convergence()` / `plot_var_convergence()` can diagnose inner-Gibbs convergence.
  Sweep-outer R drivers and ING pilot/main paths already capture history in
  the **lmebayesCore** fork; gaps remain on some Gaussian fixed-τ² / fixed-σ²
  routes that still use a chain-outer C++ driver without per-sweep
  cross-chain stats.
- **C++ inner-chain loops and within-block parallel sampling:** Per-sweep
  **inner chain** loops (Block~1 + Block~2 updates across replicate chains)
  should migrate from R orchestration into **`src/*.cpp`** drivers.
  Parallelism should be **within-block, across chains** at fixed inner
  sweep `m` (not parallel inner sweeps): **Block~1** random-effect updates
  over replicate chains first (**higher priority**); **Block~2** fixed-effect
  / hyperparameter updates over chains where safe (**ideal follow-on**).
  Use native threading (e.g. `RcppParallel`) so large `n` does not pay full
  R-loop overhead.
- **OpenCL loader alignment with glmbayes:** `LinkingTo: opencltools`, thin
  manifest-based loader.
- **CRAN path for the iid engine:** Submit the slim backend, point
  **glmbayes** at **glmbayesCore**, and strip duplicated backend code from
  **glmbayes** — then grow mixed-model features back into Core.

---

## License

GPL-2. See the `LICENSE` file and `inst/COPYRIGHTS` for attribution of
incorporated R Mathlib sources.
