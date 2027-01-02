# Core 29: formal verification (Lean)

## Targets, assumptions and scope

Status (1 Jan 2027): **agreed.** Decisions: general q from the start, with E1
assumed (a specialized q = 1 result can follow later); cited results live
in `lean/Literature/`. Build order in `PLAN.md`.
Checked against `vignettes/Core-29.Rmd` and its subsections Core 29-S01
(Appendices A–D), S02 (Appendix F) and S03 (Appendix E).

---

## 0. Does Core 29 need Core 03?

**Not for its theorems.** Core 29 defines the two-block sampler through its
exact conditionals: block 1 draws βᵢ ~ fᵢ(· | γ) ∝ e^{ℓᵢ(βᵢ)} φ_q(βᵢ; Hᵢγ, Ψᵢ)
(Section 2.3). Every result is about that Markov kernel. How the draw
is made is not used anywhere in the proofs; Nygren and Nygren (2006) is cited
only for the fact that such draws are possible (Section 2.3, "block 1 can be
drawn exactly by likelihood-subgradient accept–reject"; Core 30, Section 3.8).
Core 29 cites none of Core 03's results anywhere in its proofs.

**Where the two meet.** Only an end-to-end statement about the *package*
would need both: "the accept–reject step of `.rGLMM_sweep_cpp()` draws from
fᵢ(· | γ), so the implemented sweep is the kernel of Theorem 3.1". That is
a short composition theorem once both exist, like Theorem 1 of Core 05 on
top of its Theorem 2. So Core 29 can start now, and Core 03 can be done
before, after or in parallel.

(Core 03 itself is an implementation companion; the results to formalize
for it are those of the 2006 paper: the likelihood-subgradient envelope is
valid and the accept–reject draws are exact. That would be
`AcceptReject/LogConcaveGLM/`.)

---

## 1. Target results

Core 29's own results, grouped by what they need. "Own" means proved in
Core 29 or its appendices; the cited external results are in §2.

### Part I: finite-dimensional facts (no probability)

- **Definition 2.10, Lemma 2.11** (ρ^G, when Condition R holds),
  **Corollaries 4.2–4.4** (proper prior; zero floor; strong LB):
  linear algebra on Ã(C) = P₀^{-1/2}[Σ Aᵢᵀ(Cᵢ + Ψᵢ⁻¹)⁻¹Aᵢ]P₀^{-1/2}.
  Reuses `StatFoundations/LinearAlgebra`.
- **Lemma 2.9** (curvature floor and ceiling of the ridge-modified
  likelihood): convexity only.
- **Lemma 2.8** (smoothness from UB): convex analysis; uses E6–E7.

### Part II: strongly log-concave densities (Appendix A.1–A.2)

- **Lemma A.5** (each block-1 conditional is a tilt of a K_lo-strongly
  log-concave base): algebra plus convexity.
- **Lemma A.2** (i) integration by parts E[∂U(X)ᵀ(X − c)] = d; (ii)
  E‖X − x*‖²_K ≤ d; (iii) Cov(X) ⪯ K⁻¹ (uses Lemma A.1 when d ≥ 2).
- **Lemma A.1** (one-dimensional projections of a K-strongly log-concave
  law are (aᵀK⁻¹a)⁻¹-strongly log-concave): **E1**.
- **Lemma A.3** (quantile Lipschitz bound for a one-dimensional tilt):
  proved in Core 29; real analysis and differentiation under the integral.
- **Lemma A.4** (tilts in W₂): (i) the KL bound is proved in Core 29
  (Bregman form); (ii) is **E2**; (iii) is **E3–E4**.
- **Lemma A.6** (1) Cov(βᵢ | γ) ⪯ (K_lo)⁻¹; (2) the Cramér–Rao lower
  bound, under UB.

### Part III: the chain (Appendix A.3–A.4, Section 3)

- **Lemma A.7** (Tweedie-type identities; π_γ is (P₀ − R_hi)-strongly
  log-concave): differentiation under the integral (Mathlib).
- **Lemma A.8** (the mode–mean segment is admissible).
- **Lemma A.9** (Gaussian smoothing; convexity of TV). Its first part is
  already proved: `StatFoundations.tv_gaussian_same_cov` (Core 27's
  Lemma 1).
- **Theorem 3.1**
  - (1) contraction at rate ρ_hi. **Rank-one Aᵢ (automatic when q = 1 or
    p = 1): pathwise, from Lemmas A.1 and A.3.** General Aᵢ: from
    Lemma A.4, hence E2–E4.
  - (2) total variation, from (1), Lemma A.9, Definition 2.14 and
    Lemma A.8.
  - (3) ρ⋆ ≤ ρ_hi, from (1) through Lemma A.10 (**E5**).
  - (4) ρ⋆ ≥ ρ_lo, under UB.
- **Lemma A.10** (spectral bound from W₁-contraction): **E5**, plus the
  reversibility K = TT* (proved in Core 29).

### Part IV: starting values and run lengths (Section 4, Appendix F)

- **Corollary 4.1** (start in the admissible set; run length),
  **Lemma 4.5** (gradient certificate), **Corollary 4.6** (start at any
  computed point), **Propositions F.2, F.3, A.11**,
  **Corollaries 4.7–4.8**.
- **Lemma F.1** (the joint mode exists; ICM converges): existence by
  strong convexity; the convergence of ICM is **E8**.
- Out of scope, as implementation choices: **Procedure 4.9**,
  **Proposition F.4** (Monte Carlo certificate), **Procedure 5.4**.

### Part V: the ridge and the true posterior (Section 5)

- **Proposition 5.2** (rigorous bias bounds), **Theorem 5.3** (end-to-end
  bound): elementary inequalities, the triangle inequality for TV,
  Corollary 4.1 and Lemma 2.9. **Proposition 5.1** (first order) is an
  asymptotic statement; lower priority.
- **Lemma 2.13** (existence and continuity of the mode-centred ridge model
  as the prior vanishes): real analysis; lower priority.

### Part VI: the families (Appendix E)

The curvature floors, ceilings and third-derivative bounds for logit,
Poisson, probit, cloglog and Gamma. One-variable calculus; independent of
the rest, and a natural test of the assumption definitions.

---

## 2. External results (cited in Core 29, Appendix C)

| ID | Result | Source | Used in | In Mathlib / Statlib / Stat-Lean? | Proposal |
|---|---|---|---|---|---|
| E1 | Marginals of strongly log-concave densities are strongly log-concave, with the marginal covariance parameter | Saumard and Wellner (2014), Theorem 3.8 (Brascamp and Lieb 1976, Theorem 4.3) | Lemma A.1, hence A.2(iii), A.4, A.6, A.7(2), A.8 and Theorem 3.1 **when q ≥ 2** | No. But Stat-Lean has the n-dimensional **Prékopa–Leindler inequality** (`AsymptoticStatistics/ForMathlib/PrekopaLeindler.lean`, Mathlib-only imports), from which E1 follows with Gaussian algebra: write the density as g·φ_Σ, complete the square in the integrated coordinates, and apply Prékopa–Leindler to the log-concave remainder | Assume first; then prove (medium) |
| E2 | Transportation inequality W₂² ≤ (2/c)·KL for uniformly convex potentials, any norm | Bobkov and Ledoux (2000), Proposition 4.2 | Lemma A.4(ii), hence Theorem 3.1(1) **when some Aᵢ has rank ≥ 2** | No (Mathlib has KL, `InformationTheory.klDiv`, but no Wasserstein distance or optimal transport) | Assume; proving needs transport theory (hard) |
| E3 | Existence of an optimal coupling | Villani (2009), Theorem 4.1 | Lemma A.4(iii), same scope as E2 | No | Assume (hard: needs Prokhorov-type compactness) |
| E4 | Measurable selection of optimal plans | Villani (2009), Corollary 5.22 | Lemma A.4(iii), Theorem 3.1(1), same scope as E2 | No | Assume (very hard) |
| E5 | W₁-contraction gives an L² spectral-radius bound for reversible chains | Ollivier (2009), Proposition 29 | Lemma A.10, hence **Theorem 3.1(3) only** | No | Assume; or look for a direct proof for this chain |
| E6 | A differentiable convex function on ℝᵈ is C¹ | Rockafellar (1970), Corollary 25.5.1 | Lemma 2.8, hence everything under UB | Partly (Mathlib has convexity and derivatives, not this corollary as far as found) | Assume; then prove (medium) |
| E7 | For convex C¹ functions, the quadratic upper bound ⇔ L-Lipschitz gradient | Nesterov (2004), Theorem 2.1.5 | Lemma 2.8, as E6 | No, as far as found | Assume; then prove (medium) |
| E8 | Block coordinate descent converges | Tseng (2001) | Lemma F.1 (convergence of ICM only) | No | Out of scope (an algorithm); existence of the mode is proved without it |

**Not needed**, although Core 29 mentions them: the Brascamp–Lieb variance
inequality (Lemma A.2(iii) proves the needed case), Tweedie's formula
(Lemma A.7 proves the identity directly), Liu, Wong and Kong (1994)
(Lemma A.10 proves K = TT* directly), Aleksandrov's theorem (used in no
proof).

**Already in our library:** the Gaussian TV formula of Lemma A.9
(`StatFoundations.tv_gaussian_same_cov`), TV and its basic properties
(`StatFoundations.Probability.TotalVariation`), affine images of normals
(`StatFoundations.Probability.Gaussian`). Mathlib supplies KL divergence,
differentiation under the integral, `StrongConvexOn` (scalar modulus with
the ambient norm) and Markov kernels.

**Definitions we must make ourselves**, because Mathlib lacks them: K-strong
log-concavity (Definition 2.6; Mathlib's `StrongConvexOn` uses a scalar
modulus, so a K-norm version is needed); curvature floors and ceilings
(Definition 2.7); couplings and W₁, W₂ (Definitions 2.3–2.4, needed only for
E2–E5); the L² rate ρ⋆ of a Markov kernel (Definition 2.5, needed only for
Theorem 3.1(3)–(4)); and the hierarchical model, its conditionals and the
γ-chain kernel.

### The dependency that matters: q = 1

For **random-intercept models (q = 1)**, every Aᵢ has rank one and every
block-1 conditional is one-dimensional. Then:

- Lemma A.1 is not needed (the conditional is already one-dimensional), so
  **E1 drops out**;
- Theorem 3.1(1) has the pathwise quantile-coupling proof (Lemma A.3), so
  **E2–E4 drop out**;
- Lemma A.2(ii) for π_γ (p-dimensional) is proved directly, without E1.

So **Theorem 3.1(1)–(2), Corollaries 4.1–4.6 and Theorem 5.3 for q = 1
need none of the external results**, only Core 29's own lemmas, Mathlib
and `StatFoundations`. With E1 (assumed, then proved from Prékopa–Leindler)
the same holds for every q when the Aᵢ have rank one (in particular p = 1).
Only general Aᵢ with rank ≥ 2 need the optimal-transport results E2–E4.

---

## 3. Where cited results live: a `Literature/` library (proposal)

Core 27 kept its cited facts in `Core27/Assumptions.lean`. For Core 29 the
cited results are general (E1–E7 are about log-concave densities, transport
and Markov chains, not about Core 29), and Core 03 or later results may use
the same ones. Proposal:

```
lean/Literature/                       library "Literature"
  README.md                            one row per cited result: source, exact numbering,
                                       how the statement was checked, status
  SaumardWellner2014.lean              def SaumardWellner2014.Theorem38 : Prop := ...
  BobkovLedoux2000.lean                def BobkovLedoux2000.Proposition42 : Prop := ...
  Villani2009.lean                     Theorem41, Corollary522
  Ollivier2009.lean                    Proposition29
  Rockafellar1970.lean, Nesterov2004.lean
```

- Each statement is a named `Prop`, with the source's hypotheses, in the
  source's numbering, and a docstring saying how it was checked (Core 29,
  Appendix D already records this). It is never an `axiom`.
- Core 29's theorems take the ones they use as explicit hypotheses
  (`(hE1 : SaumardWellner2014.Theorem38)`), so `#print axioms` stays
  clean and every use is visible in the statement.
- When one is proved, the proof goes to `StatFoundations` if it is general
  (E1, E6, E7 would be), a theorem `saumardWellner2014_theorem38 :
  SaumardWellner2014.Theorem38` is added next to the statement, and each
  Core 29 result gets a hypothesis-free version. The README's status
  column changes from *assumed* to *proved*.
- `Literature` imports only Mathlib (and `StatFoundations` for shared
  definitions); result libraries import `Literature`, never the reverse.

This matches the Statlib/Stat-Lean policy in `UPSTREAM.md`: a proof of E1
from Stat-Lean's Prékopa–Leindler would use a patched Stat-Lean file (module
header only), and the proof itself is a candidate contribution.

---

## 4. Proposed order (to be turned into `PLAN.md`)

| Round | Targets | External results | Risk |
|---|---|---|---|
| 1 | Definitions: the model, conditionals, γ-chain kernel; Definitions 2.6, 2.7, 2.10; `Literature/` statements E1–E7 | none | medium (setup) |
| 2 | Part I: Lemma 2.9, Lemma 2.11, Corollaries 4.2–4.4 | none | low |
| 3 | Lemma A.5; Lemma A.2; Lemma A.6(1) (q = 1, then any q with E1) | E1 for q ≥ 2 | medium |
| 4 | Lemma A.3; Theorem 3.1(1) for rank-one Aᵢ | E1 for q ≥ 2 | medium–high |
| 5 | Lemmas A.7–A.9; Definition 2.14; Theorem 3.1(2); Corollary 4.1 | as above | medium–high |
| 6 | Lemma 4.5, Corollary 4.6, Propositions F.2, A.11, Lemma F.1 (existence) | as above | medium |
| 7 | Section 5: Proposition 5.2, Theorem 5.3 | as above | low–medium |
| 8 | Lemma A.4 and Theorem 3.1(1) for general Aᵢ | E2–E4 (assumed) | medium given the assumptions |
| 9 | Lemma 2.8, UB results, Theorem 3.1(3)–(4), F.3, Corollaries 4.7–4.8 | E5–E7 | medium |
| 10 | Prove E1 from Prékopa–Leindler (and E6–E7) | — | medium; **E1 done (Round 10a)**, E6–E7 not needed |
| — | Appendix E (families) | none | low; can be done any time |

Rounds 1–7 with q = 1 give a complete, assumption-free certificate for
random-intercept models, which is the main use of `rglmerb()`. Rounds 1–7
with E1 cover every q when the Aᵢ have rank one.

---

## 5. Decisions (1 Jan 2027)

1. **Cited-results folder:** `lean/Literature/`.
2. **First milestone:** general q, with E1 (`Literature.SaumardWellner2014.Theorem38`)
   as an explicit hypothesis where it is used. A q = 1 specialization
   without E1 can be added later.
3. **Rank.** Aᵢ = Ψᵢ⁻¹Hᵢ is q × p; for q = 1 it has rank one. For q ≥ 2 it
   typically has rank min(q, p), so the general-rank route (E2–E4) matters
   for random-slope models (round 8).
4. **Theorem 3.1(3)–(4)** (the L² rate) are not used by the run length;
   they come last (round 9).
