# Core 28-S02: formal verification (Lean)

## Targets, assumptions and scope

Status: **revised draft for review** (1 Jan 2027), checked against
`vignettes/Core-28-S02.Rmd`. Replaces the draft of 31 Dec 2026 (folder
`Core28-S02`, renamed `Core28S02` because Lean module names cannot contain
`-`). No Lean yet.

### Scope: general properties, not implementation choices

Core 28-S02 explains how `rlmerb()` turns the Core 27 bound into a sweep
count. Two kinds of statements are mixed there:

- **General properties** of the bound and of the chain: the bound is a
  valid envelope, more sweeps never hurt, the stored joint draw is
  covered, the cost grows like log(1/tol), how tight the bound is. These
  hold for every spectrum and every implementation, and they are the
  targets here.
- **Implementation choices**: the doubling-and-bisection search, its step
  sizes, `l_max` and the fallback, the pilot size. Other choices would
  trade speed against how closely they approach the least sufficient l.
  They are **not** formalized. The general results say what any such
  choice needs to satisfy: whatever l it returns is certified as soon as
  B(l) ≤ tol (E1), and stays certified for every larger run length (E3).

Core 27's results are imported from `lean/Core27/` as proved theorems
(`theorem3_core`, `corollary1_core`, `geomErgodic_core`, `gibbsX1_eq_comp`,
`remark7`), never assumed. Ground rules as in `lean/Core27/ASSUMPTIONS.md`:
only cited standard results may be assumed, each as an explicit
hypothesis, never an `axiom`. As in Core 27, the aim is to prove those too.

**Notation.** Core 27's x₁, the block updated second, is Core 28-S02's
Block 2 (γ, dimension q); x₂ is Block 1 (the stacked b). π is the joint
posterior N(μ, P⁻¹), π₁ = N(μ₁, Σ₁₁) its γ-marginal. B(l) is the Theorem 3
bound at l sweeps, with spectrum 0 ≤ a₁ ≤ … ≤ a_q < 1 of A and start
distance D₀; λ* = max aᵢ.

---

## 1. Targets

### The envelope

**E1. The bound is a valid envelope.** For every l ≥ 1,
TV(law of γ after l sweeps, π₁) ≤ B(l), and B(l) is at most the
Corollary 1 envelope. So any procedure that returns an l with B(l) ≤ tol
certifies that run length.
- Core 27 `theorem3_core`, `corollary1_core`; here only restated in the
  package's terms.

**E2. More sweeps never hurt.** TV(law after l + 1 sweeps, π₁) ≤
TV(law after l sweeps, π₁), for every start.
- Proof: π₁ is invariant under the x₁-kernel (G3), and kernels do not
  increase TV (G1).
- Note: this is about the TV itself, not the bound B.

**E3. The running minimum is also a valid envelope.** For every l ≥ 1,
TV(l) ≤ B̄(l) := min_{1 ≤ l′ ≤ l} B(l′), and B̄ is nonincreasing. Hence a
certificate at l holds for every m ≥ l (for example after a top-up), and
"the least l with B̄(l) ≤ tol" is well defined and equals the least l with
B(l) ≤ tol.
- From E1 and E2. Needs no monotonicity of B itself (see S4).

**E4. The stored joint draw.** Let J⁽ˡ⁺¹⁾ be the joint law of the stored
draw (b, γ) after l + 1 sweeps. Then TV(J⁽ˡ⁺¹⁾, π) ≤ TV(law of γ after l
sweeps, π₁) ≤ B(l). So `m_convergence = l + 1` certifies **both blocks
jointly**, which is stronger than the vignette's "both blocks" claim.
- Proof: the b-update is a kernel (G1); then the joint law and π are the
  same b-marginal combined with the same γ | b kernel (G2, G4).

**E5. Starting at the posterior mean.** If the start is μ₁, then D₀ = 0,
the mean term of B vanishes and B(l) = Σᵢ dᵢ⁽ˡ⁾.
- Immediate from E1 (`erfN 1 0 = 0`).

**E6. The cost is logarithmic in 1/tol.** With D₀ = 0, the least l with
B(l) ≤ tol is at most ⌈log(K/tol) / (2 log(1/λ*))⌉ for an explicit K
depending only on the spectrum (from Corollary 1). Holds for every
procedure that finds that least l, and bounds the l of any procedure
that stops at the first l it tests with B(l) ≤ tol only up to its step
size.

### Tightness

**T1. A lower bound of the same form.** With D₀ = 0, for every l ≥ 1,

    dTerm 1 (1/(1 − λ*^{2l})) ≤ TV(law after l sweeps, π₁) ≤ B(l),

where the left side is the exact TV between two one-dimensional normals
with variance ratio 1 − λ*^{2l}.
- Proof: project onto the top eigendirection of A (after whitening);
  projections do not increase TV (G1), and the one-dimensional TV is
  exact (Core 27's Lemma 2 machinery, `sphericalTV` in dimension 1).

**T2. Exactness for a single eigenvalue.** If all aᵢ are equal (in
particular if q = 1), then with D₀ = 0 the bound is exact: B(l) = TV.
- Lemma 2's telescoping has one nonzero step, which is an exact TV.

**T3. The rate is exact.** With D₀ = 0 and λ* > 0, there are constants
0 < c ≤ C, depending only on the spectrum, with

    c · λ*^{2l} ≤ TV(law after l sweeps, π₁) ≤ C · λ*^{2l}   for all l ≥ 1.

So log TV / l → 2 log λ*: the geometric rate λ*² per sweep cannot be
improved, and no other bound can have a better rate. (From a start with
D₀ > 0 the upper rate is λ*ˡ, from the mean term.)
- Upper: Corollary 1. Lower: T1 and dTerm 1 (1/(1 − ε)) ≥ c′ ε for small
  ε, a one-variable estimate of erf₁.

### Computing the rate

**S1. Computing A without forming P₂₂.** If P₂₂ = blockdiag_j(Bⱼ) with
each Bⱼ invertible and P₁₂ = [−H₁ᵀP_b | … | −H_JᵀP_b] with P_b symmetric,
then P₁₂ P₂₂⁻¹ P₂₁ = Σⱼ Hⱼᵀ P_b Bⱼ⁻¹ P_b Hⱼ. So the rate computed by
`two_block_rate()` is the rate of Core 27.
- Linear algebra only (block-diagonal inverse, block products).

### Open, and no longer needed for the certificate

**S4. B is nonincreasing in l.** Asserted in the vignette ("the bound is
decreasing in l, so inverting it is exact"). Numerically true (20,000
random spectra, largest one-step increase 1e−15), but not proved: the
terms aᵢ^{2l} − aᵢ₋₁^{2l} can increase with l. The Corollary 1 envelope
is nonincreasing term by term.
- E3 makes S4 unnecessary for validity and for "least l" (with B̄). If S4
  holds, B̄ = B. Kept as a research item.

---

## 2. Assumptions (all to be proved)

**G1. Data processing.** For a Markov kernel K (or a measurable map),
TV(μK, νK) ≤ TV(μ, ν). Reference: Levin, Peres & Wilmer (2017), Ch. 4;
Polyanskiy & Wu (2025), f-divergences. Provable from Definition 2; a
measurable-map version is already proved (`tv_map_le`).

**G2. Common second kernel.** TV(μ ⊗ K, ν ⊗ K) = TV(μ, ν). Reference:
Polyanskiy & Wu (2025), chain rule. Provable from G1 and Fubini.

**G3. π₁ is invariant under the x₁-kernel.** `gibbsX1 ∘ₘ π₁ = π₁`.
Matrix algebra: with S = P₁₁ − M, T S⁻¹ Tᵀ + P₁₁⁻¹ + P₁₁⁻¹MP₁₁⁻¹ = S⁻¹,
and Core 27's `affineGaussKernel_comp`.

**G4. Gaussian conditioning** (Core 27's F6, first part, item 4.7): π is
the b-marginal combined with the γ | b update `upd1`, and the b-marginal
is `upd2 ∘ₘ π₁`. Needed only for E4. Source: Stat-Lean
`compProd_gaussianCondKernel` (Anderson 1958, Thm 2.5.1), translated from
covariance to precision blocks by Core 27's Remark 12. Using it needs six
more Stat-Lean files patched to the module system (headers only), as was
done for the χ² files.

---

## 3. Outside the scope

- **The search** (`two_block_l_for_tv()`): doubling, bisection, step sizes,
  `l_max`, the uncertified fallback. Implementation choices; covered only
  through E1 and E3.
- **The pilot's D₀** ("Starting points and the D₀ term"). As written it
  assumes each pilot chain ends in an exact draw from π₁. Short chains
  started away from μ₁ have law N(μ₁ + Tᵐ(x⁽⁰⁾ − μ₁), Σ₁₁⁽ᵐ⁾) by Core 27,
  so the pilot mean has a bias Tᵐ(x⁽⁰⁾ − μ₁) and covariance Σ₁₁⁽ᵐ⁾/n_pilot.
  The stated D₀ is a confidence bound only once that bias is accounted
  for, and it is probabilistic, so it would enter a certificate
  differently from E5. To be reviewed against the code first. Applies to
  the non-Gaussian and sampled-variance routes, not to the known-variance
  route, which starts at the exact mean (E5).
- Floating-point evaluation of B in R.

---

## 4. Dependencies

| Target | Uses |
|---|---|
| E1 envelope | Core 27 `theorem3_core`, `corollary1_core` |
| E2 more sweeps | G1, G3 |
| E3 running minimum | E1, E2 |
| E4 joint draw | G1, G2, G4, E1 |
| E5 start at the mean | E1 |
| E6 cost | Core 27 `corollary1_core` |
| T1 lower bound | G1, Core 27 Lemma 2 machinery, `remark7`, `claim3_ratio` |
| T2 exactness, one eigenvalue | Core 27 Lemma 2 machinery |
| T3 exact rate | T1, Corollary 1, an erf₁ estimate |
| S1 rate without P₂₂ | linear algebra |
| S4 (open) | calculus |
