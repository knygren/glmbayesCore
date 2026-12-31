# Core 28-S02: formal verification (Lean)

## Stage 1a: target results and assumptions

Status: **draft for review** (31 Dec 2026), checked against
`vignettes/Core-28-S02.Rmd`. No Lean yet.

### Scope

Core 28-S02 is the package-side companion to Core 27. It covers how
`rlmerb()` turns the Core 27 bounds into `m_convergence`, and it makes
claims about computation and algorithms that Core 27 does not. This
document lists those claims.

Core 27's results are **imported** from `lean/Core27/` as proved theorems,
never assumed. In particular these are the spectrum of A (T-SP), Theorem 3
(T-T3) and Corollary 1 (T-Cor1).

The ground rules are the same as in `lean/Core27/ASSUMPTIONS.md`:

- the only things assumed are cited standard results;
- each assumption is an explicit hypothesis, never an `axiom`.

---

## 1. Target results

**S1. Computing A without forming P₂₂.** This is the section "Computing it
without forming P₂₂".

Suppose P₂₂ = blockdiag_j(Bⱼ) with Bⱼ = Zⱼᵀ Wⱼ Zⱼ + P_b, and
P₁₂ = [−H₁ᵀ P_b | … | −H_Jᵀ P_b]. Then

    P₁₂ P₂₂⁻¹ P₂₁ = Σⱼ Hⱼᵀ [P_b Bⱼ⁻¹ P_b] Hⱼ.

- Uses: linear algebra only (block-diagonal inverse, block products).
- Used by: `.two_block_rate_inputs()` and `two_block_rate()`.

**S2. The extra sweep.** This is the section "Why one extra sweep", where
`m_convergence = two_block_l_for_tv(rate, tv_tol) + 1`.

Let J⁽ˡ⁺¹⁾ be the joint law of the stored draw after l + 1 sweeps, (b, γ)
in the package's notation. Then

    ‖J⁽ˡ⁺¹⁾, π‖_TV ≤ ‖Q^{(l)}_{X₁}(x₁⁽⁰⁾, ·), π₁‖_TV.

So the Core 27 bound at l, run for l + 1 sweeps, certifies **both blocks
jointly**. The vignette claims this for each block separately ("so that
both blocks of every stored draw satisfy the tolerance"); the joint
version is stronger.

Proof:

1. Sweep l + 1 draws b from π(b | γ⁽ˡ⁾). So the law of b is the image of
   law(γ⁽ˡ⁾) under that kernel, and by G1 its TV to π_b is at most the TV
   of γ⁽ˡ⁾.
2. The sweep then draws γ⁽ˡ⁺¹⁾ from π(γ | b). The joint law of (b, γ⁽ˡ⁺¹⁾)
   is the law of b combined with this common kernel, so by G2 its TV to π
   equals that of b.

- Uses: G1, G2, and Core 27 T-T3.

**S3. Starting at the posterior mean.** This is the section "Starting
points and the D₀ term".

If x₁⁽⁰⁾ = μ₁, then D₀ = 0. The mean terms of Theorem 3 and Corollary 1
are then zero, and the bound is Σᵢ dᵢ⁽ˡ⁾ alone.

- Uses: Core 27 T-T3 and T-Cor1.
- That `lmerb_posterior_mean()` computes μ₁ exactly is a fact about the
  implementation. It is outside the Lean scope.

**S4. The bound is decreasing in l.** This is in the section "The
pipeline", which asserts it without proof. **It is open, but it matters
only for optimality and not for the certificate.** S5(a) and S7 hold
without it.

For every spectrum 0 ≤ a₁ ≤ … ≤ aₙ < 1 and every D₀ ≥ 0, the Theorem 3
bound B(l) = Σᵢ dᵢ⁽ˡ⁾ + erf₁(½ (λ*)ˡ √D₀ / √2) is nonincreasing in l.

The mean term is clearly nonincreasing. The variance sum is not obviously
so, because aᵢ^{2l} − aᵢ₋₁^{2l} can increase with l.

Numerical evidence: 20,000 random spectra (n ≤ 8, eigenvalues up to
0.999, l = 1…200) gave a largest one-step increase of 1e−15, which is
rounding error.

The Corollary 1 envelope is nonincreasing in l, term by term.

**S5. The run-length search.** `two_block_l_for_tv()` does the following:

- return 1 if B(1) ≤ tol;
- otherwise double l until B(hi) ≤ tol;
- then bisect, keeping B(lo) > tol ≥ B(hi).

These are statements about the algorithm on ℕ only.

(a) **Soundness, which holds without S4.** Every certified return value l
satisfies B(l) ≤ tol, because `hi` is only ever set to a value with
B(hi) ≤ tol. Theorem 3 holds for each l separately, so running that l
certifies TV ≤ tol. The uncertified fallback after `l_max` is a separate,
warned path.

(b) **Minimality, given S4.** The returned l is the least l ≥ 1 with
B(l) ≤ tol, whenever such an l ≤ `l_max` exists.

If S4 failed, the only effect would be that (b) fails: the search could
stop at a later crossing and return more sweeps than necessary.

**S7. More sweeps never hurt.** Because the target π is invariant under
the sweep kernel K,

    ‖μK^{m+1}, π‖_TV ≤ ‖μK^m, π‖_TV   for every starting law μ and m ≥ 0.

So a certificate for m sweeps also holds for every larger number of
sweeps, for example after a top-up. This does not need S4.

- Proof: πK = π and G1 (data processing).
- Uses: G1, and invariance of the target under the Gibbs kernel (Core 27,
  Definition 4, with F6).

**S6. The cost is logarithmic in 1/tol.** Optional. This is the claim
"the cost is logarithmic in 1/`tv_tol`".

From Corollary 1 with D₀ = 0: B(l) ≤ K (λ*)^{2l}, where K is an explicit
constant depending only on the spectrum. Hence

    two_block_l_for_tv(tol) ≤ ⌈ log(K/tol) / (2 log(1/λ*)) ⌉.

- Uses: Core 27 T-Cor1, S5.

---

## 2. Assumptions

**G1. Data processing.** For any Markov kernel K, ‖μK, νK‖_TV ≤ ‖μ, ν‖_TV.
- Reference: Polyanskiy & Wu (2025), *Information Theory: From Coding to
  Learning*, the chapter on f-divergences; Levin, Peres & Wilmer (2017),
  Ch. 4.
- Provable from Definition 2.

**G2. The common-kernel identity.** For any Markov kernel K,

    ‖μ ⊗ K, ν ⊗ K‖_TV = ‖μ, ν‖_TV,

where μ ⊗ K is the law of (X, Y) with X ~ μ and Y | X ~ K.
- Reference: Polyanskiy & Wu (2025), the chain rule for f-divergences.
- Provable from Scheffé's identity (Core 27 F2) and Fubini.

The kernels in S2 are the Gaussian conditionals of Core 27's
Definition 4, so the Gaussian facts are those of Core 27's F5 and F6.
They are imported, not restated.

---

## 3. A claim to review, not formalize yet

The section "Starting points and the D₀ term" (the pilot) states that the
pilot mean has covariance Σ₁₁/n_pilot, so that D₀ = χ²_{p,α}/n_pilot at
confidence level α. As written, this assumes that each pilot chain's final
state is an exact draw from π₁ and that the chains are independent.

Short pilot chains started away from μ₁ have law N(μ₁ + Tᵐ(x⁽⁰⁾ − μ₁),
Σ₁₁⁽ᵐ⁾) by Core 27 Claims 2–3, not N(μ₁, Σ₁₁). The pilot mean therefore
has:

- covariance Σ₁₁⁽ᵐ⁾/n_pilot, which is smaller than Σ₁₁/n_pilot;
- a bias of Tᵐ(x⁽⁰⁾ − μ₁).

The stated D₀ is then a confidence bound only once that bias is accounted
for. It is also probabilistic, not deterministic, so it would enter a
certificate differently from S3.

This applies to the non-Gaussian and sampled-variance routes, not to the
Gaussian known-variance route, which starts at the exact mean (S3).
Before formalizing it, I'd confirm how the code uses this D₀.

---

## 4. Dependencies

| Target | Uses |
|---|---|
| S1 computing A | linear algebra |
| S2 extra sweep | G1, G2, Core 27 T-T3 |
| S3 start at the mean | Core 27 T-T3, T-Cor1 |
| S4 monotone in l | Core 27 T-T3, calculus (**open**; optimality only) |
| S5(a) search is sound | ℕ only |
| S5(b) search is minimal | S4, ℕ |
| S6 cost in 1/tol | Core 27 T-Cor1, S5(a) |
| S7 more sweeps never hurt | G1, invariance of π |
