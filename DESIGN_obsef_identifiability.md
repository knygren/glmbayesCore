# Identifiability with fixed effects in the likelihood

> **Naming (30 Dec 2026):** the likelihood fixed effects are now called
> **`commonef`** (common effects). The provisional `obsef.*` field names below
> become `commonef.*` (`commonef.within_rank`, `commonef.col_groups`,
> `commonef.rank_ok`, `commonef.estimable`, `commonef.null_dirs`,
> `commonef.absorbing_groups`), and the design matrix is `design$X_common`.
> See `PLAN_likelihood_fixed_effects_gaussian.md`, decision 1.
>
> **Status (30 Dec 2026):** implemented for Gaussian models (glmbayesCore
> `.lmebayes_commonef_identifiability()`; user docs in Core 20-S01, Section
> 2.4). The non-Gaussian parts (item 3) remain a design.

Design note for roadmap item 1 (fixed effects in the likelihood, Gaussian
family), written so it also covers item 3 (non-Gaussian families). Not part
of the package build.

## 1. Setup and notation

Groups j = 1, ..., J, with n_j observations each. The model is

- **Likelihood:** y_ij ~ family(eta_ij), with
  eta_ij = x_ij' alpha + d_ij' beta_j.
  - alpha (length p_alpha) holds the **likelihood fixed effects**: within-group
    covariates without random slopes. In the package these are the columns
    `extract_re_hyper_matrices()` currently rejects ("Fixed effects must be
    constant within g ...").
  - beta_j (length q) holds the **group effects**.
- **Population layer:** beta_j = W_j gamma + u_j, with u_j ~ N(0, Psi) and Psi
  known and positive definite.

Per group, X_j (n_j x p_alpha) and D_j (n_j x q) are the rows of X and D for
group j, and l_j(alpha, beta_j) is group j's log-likelihood. For a set of
groups G, write

  M_G = [ X_G | blockdiag(D_j, j in G) ],

the joint design of (alpha, beta_G) on the observations of the groups in G.

**Identifiable from the likelihood** means a unique, finite maximum-likelihood
estimate exists.
- *Gaussian data:* this reduces to full column rank.
- *Discrete families:* it also needs no separation (binomial) and no
  degenerate all-zero patterns (Poisson).
- *Gamma (log link, fixed dispersion):* the likelihood is coercive in eta
  when every y > 0, so full rank is enough.

## 2. The check procedure

1. **Candidate groups.** Keep every group whose D_j has full column rank and,
   for non-Gaussian families, whose conditional MLE of beta_j exists (the
   current level-1 check). Call these groups G*.
   This step does not depend on alpha: the term x_ij' alpha is a fixed offset
   for group j, and an offset changes neither the rank of D_j nor whether
   group j's data are separated. So G* is well defined before anything is
   known about alpha.
2. **The likelihood fixed effects on their own.** Check that X restricted to
   the observations of G* has full column rank. If not, **stop**: the alpha
   columns are collinear in the data that is left.
3. **The likelihood fixed effects jointly with the groups.** Check that M_{G*}
   has full column rank and, for non-Gaussian families, that the joint MLE of
   (alpha, beta_{G*}) exists.
   - *Pass:* continue to step 4.
   - *Fail:* **stop**. Report the unidentified alpha directions and the groups
     that absorb them (Section 5).
4. **Population effects.** Check that the population design W restricted to
   G* has full column rank (the current level-2 check, `popef.rank_ok`). If
   not, **stop**. This is what "enough identified groups" means for the
   population effects: each W_k restricted to G* needs at least p_k groups,
   with enough variation in the group-level covariates across them. The check
   is monotone too: adding groups adds rows to W, and adding rows cannot
   lower the rank. So G*, the largest candidate set, is also the most
   favourable set for this check, and a failure on G* is final.

Two notes on the procedure:
- **Step 2 is implied by step 3.** Full column rank of M_{G*} forces X_{G*}
  to have full rank. Step 2 is kept as its own check for the error message: a
  failure there means the alpha columns are collinear. A pass at step 2 with
  a failure at step 3 means an alpha column varies only *between* groups, so
  the group effects absorb it. That is the more common modelling error.
- **No search over subsets of groups is needed after a failure at step 3.**
  By Proposition 1 below, if any subset of G* passed step 3, all of G* would
  pass. A failure on G* is therefore final, and using all of G* is both the
  best and the canonical choice.

## 3. Proposition 1: adding a conditionally identifiable group keeps joint identifiability

**Proposition 1.** Let G' be a set of groups such that M_{G'} has full column
rank, and let k be a group not in G' with D_k of full column rank. Then
M_{G' + k} has full column rank.

*Proof.* Take any null vector (a, b_{G'}, b_k) of M_{G' + k}. Its rows say

- X_j a + D_j b_j = 0 for every j in G', and
- X_k a + D_k b_k = 0.

The equations for the groups in G' are exactly the null-vector equations of
M_{G'}, which has full column rank, so a = 0 and b_{G'} = 0. Group k's
equation then reads D_k b_k = 0, and since D_k has full column rank, b_k = 0.
So the only null vector is zero. ∎

The order of the argument matters. Group k needs no information about alpha
itself: alpha is already determined by G', and group k only has to identify
its own beta_k given alpha. That is exactly conditional identifiability.

**Corollary 1 (monotonicity).** If M_{G'} has full column rank for some
G' ⊆ G*, then M_{G*} has full column rank. To see this, add the remaining
groups of G* one at a time, applying Proposition 1 at each step.
Equivalently: if M_{G*} is rank-deficient, so is M_{G'} for every
G' ⊆ G*. Removing groups cannot repair a joint failure.

**Corollary 2 (the null vector involves alpha).** If every D_j (j in G) has
full rank and M_G is rank-deficient, every null vector has a ≠ 0. If a = 0,
each D_j b_j = 0 forces b_j = 0. So a joint failure is always an alpha
direction that the group effects can absorb, never a failure of the group
effects alone.

### Existence of the MLE (non-Gaussian families)

The same argument applies with separating directions in place of null
vectors. Write z = X_G a + blockdiag(D_j) b for a direction (a, b). It is
*separating* if it weakly separates the data:
- *Binomial:* z_i >= 0 where y_i = 1, z_i <= 0 where y_i = 0, with z not
  identically zero.
- *Poisson:* z_i <= 0 where y_i = 0, z_i = 0 where y_i > 0, with z not
  identically zero.

**Proposition 1'.** Suppose the joint MLE of (alpha, beta_{G'}) exists, and
the conditional MLE of beta_k exists for a group k not in G'. Then the joint
MLE of (alpha, beta_{G' + k}) exists.

*Proof.* Let (a, b_{G'}, b_k) be a separating direction for the data of
G' + k. Restricted to the observations of G', the direction (a, b_{G'}) is
still separating, or identically zero there, because removing observations
only removes constraints. Joint existence on G' (which includes full rank of
M_{G'}) rules out both a non-zero separating direction and a non-zero null
vector, so a = 0 and b_{G'} = 0. What is left, b_k, would separate group
k's data on its own, which conditional existence for group k rules out. So
there is no separating direction. ∎

So joint existence is monotone in the same way as joint rank.

## 4. Proposition 2: the four conditions give identifiability without priors

Suppose that, with G = G*:
- (C1) every D_j (j in G) has full rank and each conditional MLE exists;
- (C2) M_G has full rank and the joint MLE of (alpha, beta_G) exists;
- (C3) W restricted to G has full rank;
- (C4) every l_j is concave and bounded above. This holds for discrete data,
  and for Gaussian and log-link Gamma likelihoods with fixed dispersion.

Put flat (improper) priors on alpha and gamma. The log-posterior is

  F(alpha, gamma, beta) = sum_j l_j(alpha, beta_j)
                          - 1/2 sum_j (beta_j - W_j gamma)' Psi^{-1} (beta_j - W_j gamma).

**Proposition 2.** Under (C1)–(C4), F tends to minus infinity along every ray
(a, c, b) ≠ 0. Since F is concave, its upper level sets are bounded. So the
joint posterior mode exists, and the posterior is proper: a concave
log-density with bounded level sets has exponential tails. If F is strictly
concave, the mode is unique.

*Proof sketch.* Take a ray in direction (a, c, b) ≠ 0.
1. **a ≠ 0 or b_G ≠ 0:** by (C2), sum over j in G of l_j is coercive in
   (alpha, beta_G), so it tends to minus infinity. The groups outside G have
   l_j bounded above (C4), and the penalty terms are <= 0. So F tends to
   minus infinity.
2. **a = 0, b_G = 0, c ≠ 0:** the likelihood terms for G stay constant along
   the ray. The penalty over G grows like ||W_G c||^2, which is positive by
   (C3). The other terms are bounded above.
3. **a = 0, b_G = 0, c = 0, and b_j ≠ 0 for some j outside G:** l_j is
   bounded above (C4), and the penalty b_j' Psi^{-1} b_j grows quadratically.
   ∎

Groups outside G get finite modes through the population layer, as in Lemma
2.13 of Core 29. This is the counterpart, with likelihood fixed effects, of
Core 29's Assumption ML and Lemma 2.13, and it rests on the same assumption
that each l_j is bounded above.

## 5. Computation

### Step 3, joint rank, reduced to per-group pieces

Eliminate the beta_j. For a direction a in alpha-space, the equations
X_j a + D_j b_j = 0 have a solution b_j exactly when X_j a lies in the column
space of D_j. So, when every D_j has full rank,

  M_G has full column rank  <=>  R = stack_j R_j has rank p_alpha,
  where R_j = (I - P_{D_j}) X_j,

the part of X_j that group j's own effects cannot absorb.

- **Within each group:** take a thin QR of D_j and form
  R_j = X_j - Q_j (Q_j' X_j). With prior weights, use sqrt(w)-scaled rows.
  The cost is O(n_j (q + p_alpha) q) per group.
- **Global rank:** stack the small R factors of each R_j and do one pivoted
  QR (tall-skinny QR, TSQR), at cost O(n p_alpha^2) overall. Do not sum
  R_j' R_j: that squares the condition number.
- **Tolerance:** deleting rows can only lower the smallest singular value
  (interlacing). So a borderline case also cannot flip from fail to pass when
  groups are removed, consistent with Corollary 1.

### Diagnostics, computed along the way

- **Per group:** r_j = rank(R_j), the number of alpha directions group j
  carries information about. Groups with r_j = 0 are fine (for example, x
  constant within the group under a random intercept); they just contribute
  nothing to alpha.
- **Per alpha column k:** the number of groups with ||R_j[, k]|| > tol. This
  gives messages like "x2 varies within 0 of 40 estimable groups after
  removing the group effects".
- **On a failure at step 3:** the null space of R gives the unidentified
  alpha directions; name the X columns with non-zero loadings. For each null
  direction a, the **absorbing groups** are those with
  b_j = -(D_j' D_j)^{-1} D_j' X_j a ≠ 0: the groups whose effects trade off
  against that alpha direction.

### Step 3, joint existence (non-Gaussian)

The per-group checks in step 1 already rule out every separating direction
with a = 0. What is left is a separating direction with a ≠ 0 over the data
of G*.

- **The check:** a linear programme in (a, b) with the constraints of
  Section 3. For binomial data this is Konis's (2007) formulation, as used in
  detectseparation and safeBinaryRegression. It has p_alpha + q |G*|
  variables but is sparse, and it only needs to run when p_alpha > 0.
- **Implementation:** write the LP in-house (it is small), or put
  detectseparation in Suggests. Fitting the no-pooling GLM on G* and looking
  for diverging alpha estimates is cheaper but less reliable.
- **On a failure:** report the alpha columns with non-zero a, and the groups
  where z ≠ 0.

## 6. Fields on the design

| Field | Meaning |
|---|---|
| `groupef.rank`, `groupef.estimable` | per-group conditional status (step 1), as now |
| `obsef.within_rank` | r_j per group |
| `obsef.col_groups` | per alpha column, the number of groups with within-group variation |
| `obsef.rank_ok` | R has rank p_alpha (step 3, rank) |
| `obsef.estimable` | the joint-existence LP passed (step 3, non-Gaussian) |
| `obsef.null_dirs`, `obsef.absorbing_groups` | on failure: unidentified directions and the groups absorbing them |
| `popef.rank_ok` | W restricted to G* has full rank (step 4), as now |

`Prior_Setup_GLMM()` stops when `obsef.rank_ok`, `obsef.estimable` or
`popef.rank_ok` is `FALSE`. Its message names the alpha columns and, for a
joint failure, the absorbing groups. The names (`obsef`) are provisional,
pending the naming decision: "fixef" already refers to the population effects
gamma in lmebayes.

## 7. Example

Model: y ~ x + (1 | g), with no random slope on x, so x is a likelihood fixed
effect.

- **Group A, x varies within the group.** With A alone, alpha is identified
  from A's within-group variation and beta_A from A's mean. M_{A} has full
  rank.
- **Group B, x constant within the group.** On its own, B cannot separate
  alpha from beta_B, because both shift every observation by the same amount.
  But once A has fixed alpha, B's mean identifies beta_B. Adding B keeps full
  rank (Proposition 1).
- **The failing case.** If every group is of type B (x constant within every
  group), alpha trades off against all the intercepts and step 3 fails. No
  subset can pass, since no group carries within-group information about x
  (Corollary 1). Every group is an absorbing group, and the report names x.
- **Step 2 still passes** whenever x takes at least two values across groups.
  That is why steps 2 and 3 give different messages.

## 8. Relation to the sampler

Condition (C2) is about identifiability, but full rank of the alpha part also
matters to the sampler for item 3 (non-Gaussian families): the ridge for the
alpha block needs positive curvature X' W X > 0, the counterpart of
C_i^Q > 0 in Core 29. In the Gaussian case (item 1), (C1)–(C4) with known
variances make the joint posterior a proper multivariate normal, so the exact
route needs nothing further.
