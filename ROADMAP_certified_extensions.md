# Roadmap: certified extensions to the mixed-model samplers

Planning note for glmbayesCore / lmebayes (not part of the package build).
Ground rule for every item: **only procedures with a certificate** — either
exact (iid) draws, or a run length fixed before sampling that guarantees a
total-variation distance to the posterior (or to a ridge posterior whose
distance to the true posterior is bounded).

## What the current certificates rest on

| Route | Certificate | Where |
|---|---|---|
| Gaussian, known variances | Exact iid draws, or two-block Gibbs with the exact rate of Nygren (2020, Theorem 3) | Core 27, Core 28-S01/S02 |
| Gaussian, pooled `dGamma()` on sigma^2, known Psi | Exact: sigma^2 from its 1-D marginal posterior, then the coefficients from the exact normal given sigma^2 | Core 28 |
| Log-concave GLM likelihoods (logit, probit, cloglog, Poisson, Gamma-log with fixed phi), known Psi | Two-block Gibbs; contraction at rate rho_hi (Theorem 3.1) on the ridge model, plus a bias bound / PSIS reweighting back to rwt = 0 | Core 29, Core 29-S03, Core 30 |

Core 29's argument needs two things, and they decide where each item below
falls:

- **(LC)** each group log-likelihood is concave in the group effects, so the
  group block can be drawn exactly (likelihood-subgradient accept–reject,
  Nygren and Nygren 2006);
- **(G)** the population block's update is *exactly Gaussian*: the
  contraction comes from the tilt structure of the group conditionals, and the
  total-variation bound from a one-shot coupling through that Gaussian update.

Core 29 already lists random variance components as open problem 4.

## Summary, by tier

| # | Enhancement | Tier | Theory | Main work |
|---|---|---|---|---|
| 1 | Fixed effects in the likelihood, Gaussian | 1 | Exists (exact) | Design, priors, samplers, accessors |
| 2a | New log-concave families/links inside (LC) | 1 | Exists; per family, check Appendix E | Family code, constants, reference fits |
| 2b | Zero-inflated (mixture) models | 3 | None: not log-concave | Use hurdle models (2a) instead |
| 3 | Fixed effects in the likelihood, non-Gaussian | 2 | Extension needed: breaks (G) | New TV lemma, or a workaround |
| 4 | Sampled dispersion, Gamma / negative binomial | 2 | Extension needed | Coupling with a dispersion block |
| 5 | Estimated variance structure (Psi) | 3 (Gaussian: 2) | Open (Core 29 open problem 4) | Gaussian exact-marginal route first |

Tier 1 = theory in hand, implementation only. Tier 2 = a plausible extension
of existing proofs. Tier 3 = no certified route known.

---

## Tier 1 — theory in hand

### 1. Fixed effects in the likelihood, Gaussian family

*What:* within-group covariates with a common coefficient alpha (no random
slope), y_ij = x_ij' alpha + d_ij' beta_j + e_ij. `model_setup()` rejects these
today ("Fixed effects must be constant within g ...").

*Why it is certified:* with known variances the joint posterior of
(alpha, beta, gamma) is multivariate normal.
- Exact route: extend the exact iid sampler (Core 28-S01) to the larger
  normal; with a pooled `dGamma()` on sigma^2, keep the 1-D marginal draw of
  sigma^2 first (Core 28).
- Two-block route: put alpha in the population block with gamma. Given beta,
  alpha (from the likelihood) and gamma (from the population layer) are
  conditionally independent and both Gaussian, so the scheme is still a
  two-block Gibbs sampler on a Gaussian target and Nygren (2020, Theorem 3)
  gives the exact rate.

*Work:*
- `model_setup()`: a likelihood-level design X (within-group covariates
  without random slopes), kept separate from D and W.
- `check_identifiability()`: the rank conditions with X included.
- `Prior_Setup_GLMM()`: a `dNormal` prior for alpha from the reference fit's
  fixed effects and covariance (same pwt logic).
- Samplers: the exact and two-block routes.
- Accessors, `summary()`, and the mapping to the reference fixed effects
  (alpha maps directly to `fixef()` entries).

*Risk:* low. This is mainly design and interface work. Its interface
decisions (how X is named, stored and printed) carry over to item 3.

### 2a. Additional log-concave families and links

Each candidate below satisfies (LC) with the population layer unchanged.
Adding one means: its Appendix E entry (concavity, curvature floor — 0 is
always valid — and C_i^Q at the reference point); the accept–reject density
and subgradient in glmbayesCore; the estimability (MLE-existence) check; ICM;
and a reference fit for `Prior_Setup_GLMM()`.

| Candidate | Concavity (in eta) | Reference fit | Notes |
|---|---|---|---|
| Binomial, `loglog` link | log F = -e^{-eta}; log(1-F) is the cloglog case mirrored | glmmTMB | Small step from probit/cloglog |
| Negative binomial (NB2), log link, **known** theta | l'' = -(y+theta) theta e^eta / (theta+e^eta)^2 < 0 | glmmTMB `nbinom2` | theta fixed (e.g. reference-fit MLE), as phi is for Gamma; sampling theta is item 4 |
| Zero-truncated Poisson, log link | A truncated exponential family is still an exponential family in eta, so the log-likelihood is concave | glmmTMB `truncated_poisson` | Gives **hurdle Poisson** models (below) |
| Multinomial logit (baseline category) | Linear term minus log-sum-exp: concave in the stacked beta_i | Needs checking (no glmmTMB multinomial) | Vector group effects; dimension (K-1)q per group |
| Exponential / Weibull survival, **known** shape, log link, right censoring | Weibull term -k eta - t^k e^{-k eta}: concave | Needs checking | Shape estimation is item 4 |

*Hurdle models:* a hurdle Poisson splits into a binomial model for
{y > 0} and a zero-truncated Poisson for the positive counts.
- Separate random effects for the two parts: two independent certified fits
  once the zero-truncated Poisson family exists.
- Correlated random effects across the parts: the group log-likelihood is a
  sum of two concave functions of disjoint coordinates, so it is still
  concave and (LC) holds. With Psi known (non-diagonal across the parts),
  Core 29 applies unchanged.

*Not candidates:*
- binomial `cauchit` (the Cauchy CDF is not log-concave);
- Poisson identity/sqrt links (concave only on a constrained domain, while LC
  needs a finite concave function on all of R^q);
- Gamma identity/inverse and inverse Gaussian (concave only for mu < 2y);
- beta regression (needs checking; not obviously concave in eta).

*Ordinal (cumulative link) models:* the log-likelihood is jointly concave in
(beta, cutpoints) for log-concave links (Pratt 1981). But the cutpoints are
shared across groups, so they are fixed effects in the likelihood: ordinal
models **depend on item 3**.

### 2b. Zero-inflated models (not certifiable now)

A zero-inflated Poisson or negative binomial is a mixture,
P(y = 0) = pi + (1 - pi) e^{-mu}, and its log-likelihood is not concave in
general, so (LC) fails. The usual data augmentation adds a discrete block,
which falls outside both (LC) and (G). No certified route is known; offer
**hurdle models (2a)** as the certified alternative for excess zeros.

---

## Tier 2 — plausible extensions of the existing proofs

### 3. Fixed effects in the likelihood, non-Gaussian families

*What breaks:* with alpha in the likelihood, the population block
(alpha, gamma) given beta is no longer Gaussian. gamma given beta stays
Gaussian, but alpha given beta is a GLM posterior with offsets d_ij' beta_j.
That breaks (G), the source of the TV bound. Also, beta_j given (alpha, gamma)
depends on alpha through the nonlinearity, not as a linear tilt, so the
contraction argument does not carry over directly either.

*Possible routes:*
- **A new conversion lemma.** Under the ridge, the alpha conditional is
  strongly log-concave and can be drawn exactly (accept–reject, as in
  `glmb()`). Bound the TV between two such conditionals that differ by their
  offsets, for example through KL and Pinsker for strongly log-concave tilts,
  in place of the Gaussian one-shot coupling. The contraction step needs a
  matching extension.
- **Random slopes with a tiny fixed variance.** Treat each fixed effect as a
  random slope with a small known variance. This is inside Core 29 as it
  stands, so it is certified, but the rate tends to 1 as the variance
  shrinks, so it is likely too slow to use. It may help as a check.

*Dependent items:* ordinal models (2a).

### 4. Sampled measurement dispersion (Gamma; negative binomial theta)

*Current state:*
- Gaussian pooled sigma^2 is exact through its 1-D marginal (Core 28).
- Gamma phi is fixed at the glmmTMB maximum-likelihood value.
- There is no closed-form marginal for phi in non-Gaussian models, so phi
  would become a third block.

*Useful facts:*
- **The Gamma shape conditional is log-concave.** With kappa = 1/phi, its
  log-likelihood is n kappa log kappa - n log Gamma(kappa) + kappa S, whose
  second derivative n/kappa - n psi'(kappa) is negative because
  psi'(kappa) > 1/kappa. So kappa given (beta, y) can be drawn exactly in
  1-D. The NB theta conditional needs the same check.
- **A two-sided truncated prior bounds the rate uniformly.** On a truncated
  prior phi in [phi_min, phi_max] (as you already use), the group curvature
  scales with 1/phi, so rho_hi can be bounded uniformly by its value at the
  worst end of the interval.

*Missing:* a coupling and TV argument for the chain with the dispersion block
(beta given (gamma, phi) depends on phi through the curvature scale, not as a
tilt). This is close to the variance-component question of item 5, and may
share its proof device.

*Fallback until then:* keep phi fixed, which is certified conditional on phi,
and report its sensitivity.

---

## Tier 3 — open

### 5. Estimated variance structure (Psi, and Lambda)

*Gaussian likelihood:* two candidate routes.
- **(i) Exact low-dimensional marginal.** With all coefficients integrated
  out, p(sigma^2, tau^2_1, ..., tau^2_K | y) is available up to a constant
  (Gaussian integrals). For diagonal (`||`) structures with few components,
  an exact accept–reject sampler on this low-dimensional marginal (extending
  the 1-D precision sampler idea) would give iid draws, so no run-length
  theory is needed. What's needed is an envelope construction, since the
  marginal is not log-concave in general.
- **(ii) Gibbs with restricted Gamma priors.** This builds on your
  variance-component work: truncating tau^2 bounds the rate away from 1, and
  the start at maximum precision is self-accelerating.

*Non-Gaussian likelihood:* open (Core 29, open problem 4). There's no
marginal route, and a Psi block interacts with the tilt structure.

*Unstructured Psi (Wishart-type priors):* the hardest case; leave it until
the diagonal Gaussian case is done.

---

## Suggested order

1. **Item 1** (Gaussian fixed effects): it sets the interface for item 3.
2. **2a, in this order:** loglog; NB2 with known theta; zero-truncated
   Poisson, then hurdle; multinomial logit and survival once a reference
   fit is settled.
3. **Item 4** for Gamma: start with the theory (the coupling with a
   dispersion block); in parallel, sensitivity reporting for fixed phi.
4. **Item 3:** the theory first; it unlocks ordinal models.
5. **Item 5:** the Gaussian exact-marginal route (i) for `||` structures.

## References

- Nygren, K. N. and Nygren, L. M. (2006). Likelihood subgradient densities. *Journal of the American Statistical Association* 101(475), 1144–1156. doi:10.1198/016214506000000357.
- Nygren, K. N. (2020). On the total variation distance between multivariate normal densities with applications to two-block Gibbs samplers. Working manuscript.
- Pratt, J. W. (1981). Concavity of the log likelihood. *JASA* 76, 103–106.
- Core 27, 28, 29 (with S01–S03) and 30 vignettes in glmbayesCore.
