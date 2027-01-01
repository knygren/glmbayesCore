# Core 27: formal verification (Lean)

## Stage 1a: target results and assumptions

Status (1 Jan 2027): checked against `vignettes/Core-27.Rmd`. The
item-by-item map from Core 27 to the Lean declarations is `INDEX.md`. Layers 1–3
of `PLAN.md` are proved in Lean (Remarks 2–5, 8, 11, 12, 17, 18; Claims 2
and 3 as matrix identities; Lemmas 1 and 2; Theorem 2), with no cited
assumption: F7, the last one, was proved on 31 Dec 2026 from Stat-Lean's
χ² law.
Layer 4 is proved, also with no cited assumption: the chain's law
(Remarks 7 and 13, Claims 2–4), the sweep as the composition of the two
block updates (F6's second part, proved), Theorem 3 and Corollary 1, each
also from the blocks of P alone (`theorem3_core`, `corollary1_core`).
The block updates are defined by Remark 14's formulas; that these are the
conditionals of N(μ, Σ) (F6's first part) is not used by any bound and is
not formalized. Geometric ergodicity (Definition 7) is proved too
(`geomErgodic_core`). File names below are the current
ones; general results are in the `StatFoundations` library
(`LIBRARY_SPLIT.md`), and `SF/` abbreviates
`StatFoundations/Probability/`.

**Lean status of the assumptions (§3):**

| | Status | Where |
|---|---|---|
| F1 TV is a metric | proved | `SF/TotalVariation/Basic.lean` |
| F2 Scheffé (set form) | proved | `SF/TotalVariation/Basic.lean` |
| F3 invariance under bijections | proved | `SF/TotalVariation/Basic.lean` |
| F4 common independent factor | proved | `SF/TotalVariation/Basic.lean` |
| F5 Gaussian transformations | proved, or in Mathlib | `SF/Gaussian/Basic.lean`, `SF/Gaussian/Convolution.lean` |
| F6 Gaussian conditionals and kernels | second part (linear-Gaussian kernels) proved; first part (conditioning formulas) not used, not formalized | `SF/Gaussian/LinearKernel.lean`, `TwoBlockGibbs/GaussianTarget/GibbsKernel.lean` |
| F7 χ law of ‖Z‖ | proved, from Stat-Lean's χ² law (`chiNormLaw`, `chiNormLawAll`) | `SF/Gaussian/ChiLawProof.lean` |
| F8 spectral theorem | proved, from Mathlib | `StatFoundations/LinearAlgebra/SimultaneousDiag.lean` |
| F9 Φ(−t) = 1 − Φ(t) | proved | `SF/Gaussian/Basic.lean` |

### Scope

This document covers the results of **Core 27**, the vignette reproducing
Nygren (2020), *On the total variation distance between multivariate normal
densities with applications to two-block Gibbs samplers*. It uses the
vignette's own numbering.

Core 27 is model-free, and so is this document. The package-specific
claims of Core 28-S02 are in `lean/Core28-S02/ASSUMPTIONS.md`:

- computing A without forming P₂₂;
- `m_convergence = l + 1`;
- the bound decreasing in l;
- the run-length search;
- D₀ from a pilot.

Those results import the Core 27 theorems proved here.

### Ground rules

1. **Assumptions are cited standard results only.** Each assumption F*k* is
   a standard result with a published reference, stated no more strongly
   than its source.
2. **No vignette result is ever assumed.** Every numbered result of Core 27
   that the package relies on is a target. Another folder that needs one
   imports the proved Lean theorem; it does not restate it as an
   assumption.
3. **Assumptions are explicit arguments in Lean.** Each F*k* is a named
   `Prop` passed as an explicit argument, never an `axiom`. So
   `#print axioms` shows only Lean's standard axioms, and every signature
   shows which F*k* it relies on.
4. **Corrected displays.** Where a display in Core 27 is wrong as written
   (§4), the target is the corrected statement, which is the form the code
   evaluates. The correction is recorded in the theorem's docstring.

---

## 1. Definitions

These become Lean `def`s. They are not results.

| Core 27 | Content | Lean |
|---|---|---|
| Definition 1 | erfₙ(x) = ∫₀ˣ e^{−u²}u^{n−1}du / ∫₀^∞ e^{−u²}u^{n−1}du (Brown 1963) | `erfN n x`, via `intervalIntegral` |
| Definition 2 | ‖P, Q‖_TV = sup over measurable sets A of \|P(A) − Q(A)\| | `tv μ ν` |
| Definition 4 | the two-block Gibbs kernel Q: x₂ updated first, x₁ second | a kernel built from the two Gaussian conditionals |
| Definition 5 | the marginal kernel Q_{X₁}, and the conditional kernel for X₂ | `Kernel` composition and marginal |
| Definition 6 | the l-step kernel Q^{(l)}_{X₁} | l-fold composition |
| Definition 7 | geometric ergodicity for X₁ | `def GeomErgodic` |

In Definition 7 the exponent should be t^l; the display has t^k.

The notation is Core 27's:

- the target is N(μ, Σ), with precision P = Σ⁻¹ split into blocks 1 and 2;
- A = P₁₁^{−1/2}P₁₂P₂₂⁻¹P₂₁P₁₁^{−1/2} and T = P₁₁⁻¹P₁₂P₂₂⁻¹P₂₁;
- aᵢ are the eigenvalues of A in ascending order, a₀ = 0, and
  λ* = max aᵢ;
- D₀ = (x₁⁽⁰⁾ − μ₁)ᵀΣ₁₁⁻¹(x₁⁽⁰⁾ − μ₁).

---

## 2. Target results

The targets are in proof order. Each lists the results and assumptions it
uses. "Used by" names the R code that relies on it; unless stated
otherwise, that code is in `R/two_block_ergodicity.R`.

### Part A: error functions

**T-R2. Remark 2 (Lipschitz bound).** For n ≥ 1 and x₁ ≥ x₂ ≥ 0,

    erfₙ(x₁) − erfₙ(x₂) ≤ (x₁ − x₂) cₙ,   and   erfₙ(x) ≤ x cₙ,

where

    cₙ = e^{−(n−1)/2} [√((n−1)/2)]^{n−1} / ∫₀^∞ e^{−u²}u^{n−1}du.

- Proof: calculus. The integrand e^{−u²}u^{n−1} is largest at
  u* = √((n−1)/2).
- Uses: elementary facts only.
- Used by: the Corollary 1 envelope. In the code the constant is `c_m`,
  using ∫₀^∞ e^{−u²}u^m du = Γ((m+1)/2)/2.

**T-R3. Remark 3 (the χ² form).** If x ~ N(μ, Σ) has dimension n, then

    P( √((x−μ)ᵀΣ⁻¹(x−μ)) ≤ α ) = erfₙ(α/√2).

Equivalently, erfₙ(x) = P(χ²ₙ ≤ 2x²).

- Uses: F5 (standardization), then F7 (‖Z‖² ~ χ²ₙ) with a change of
  variables in Definition 1's integral.
- Used by: `.two_block_erfn()`, which computes `pchisq(2 x^2, df = n)`.

**T-R1. Remark 1 (closed forms).** Optional. Only the vignette's numerical
check uses it; the package does not.

### Part B: total variation between normal densities

**T-L1. Lemma 1 (same covariance).**

    ‖N(μ₁, Σ), N(μ₂, Σ)‖_TV = erf₁( ½ √((μ₂−μ₁)ᵀΣ⁻¹(μ₂−μ₁)) / √2 ).

Proof, as in Core 27:

1. Write δ = √((μ₂−μ₁)ᵀP(μ₂−μ₁)) and
   w = (x−μ₁)ᵀP(μ₂−μ₁)/δ.
2. The set where the first density is at least the second is the
   half-space {w ≤ δ/2}.
3. Under the two laws, w ~ N(0, 1) and w ~ N(δ, 1).
4. By Scheffé, the distance is Φ(δ/2) − Φ(−δ/2). By T-R3 with n = 1, this
   equals the right-hand side.

- Uses: F2, F5 (a linear functional of a normal is normal), F9, T-R3.
- **Lean (`TwoBlockGibbs/GaussianTarget/Lemma1.lean`, from `SF/Gaussian/TVSameCovariance.lean`
  and `SF/Gaussian/OneDim.lean`):** proved with no cited assumption, by a different
  route, since Mathlib has no density for a general N(μ, Σ). Whitening;
  a lower bound from projecting on the direction of μ₂ − μ₁; an upper bound
  from N(m, I) = N(m₁, I − bbᵀ) ∗ N(cb, bbᵀ) with a common convolution factor
  (F4 and data processing); Scheffé (F2) in one dimension; and
  2Φ(a) − 1 = erf₁(a/√2) proved directly, in place of T-R3 with n = 1. Uses
  F1–F5 and F9, all proved; F7 is not needed. Stated with δ = ‖W(μ₂ − μ₁)‖
  for any W with WΣWᵀ = I and a left inverse.
- Used by: the mean term of `.two_block_tv_bound_one()`.

**T-R4. Remark 4, with Remark 2 applied at index 1.** The erf₁ term of
Lemma 1 is at most its argument times c₁ = 2/√π.

Remark 4 applies Remark 2 to erf₁, so Remark 2's index is 1. The display
keeps the letter n, which in Lemma 1 is the dimension of the normals. Read
literally it is false for n ≥ 2, since cₙ < c₁ there: for example
erf₁(0.1) = 0.1125 > c₂ · 0.1 = 0.0858. c₁ is also the smallest constant
that works, because erf₁ is concave on [0, ∞) with erf₁′(0) = c₁. See §4.

- Uses: T-R2 with index 1.

**T-L2. Lemma 2 (same mean, ordered precisions).** Suppose
Σ₁⁻¹ − Σ₂⁻¹ ⪰ 0. Let 1 ≤ k₁ ≤ … ≤ kₙ be the eigenvalues of
Σ₂^{1/2}Σ₁⁻¹Σ₂^{1/2}, with k₀ = 1 and rᵢ = kᵢ/kᵢ₋₁. Define dᵢ as in
Core 27:

    dᵢ = erf_{n+1−i}(√(rᵢ/(rᵢ−1) · (n+1−i) ln rᵢ / 2))
         − erf_{n+1−i}(√(1/(rᵢ−1) · (n+1−i) ln rᵢ / 2))   if rᵢ > 1,
    dᵢ = 0                                                 otherwise.

Then ‖N(μ, Σ₁), N(μ, Σ₂)‖_TV ≤ Σᵢ dᵢ.

Proof, as in Core 27:

1. Whiten by Σ₂^{−1/2} and rotate by the eigenvectors C. The distance
   becomes ‖N(μ̃, Aₙ⁻¹), N(μ̃, A₀⁻¹)‖, where A₀ = I and Aᵢ is diagonal
   with entries kⱼ for j ≤ i and kᵢ for j ≥ i.
2. By the triangle inequality, the distance is at most
   Σᵢ ‖N(μ̃, Aᵢ⁻¹), N(μ̃, Aᵢ₋₁⁻¹)‖.
3. For each i, one density exceeds the other exactly when
   Σ_{j≥i} kᵢ₋₁(xⱼ − μ̃ⱼ)² ≤ (n+1−i) ln rᵢ / (rᵢ − 1). Equivalently, with
   kᵢ on the left, the bound is multiplied by rᵢ.
4. Under each law, the left-hand side is χ²_{n+1−i} after
   standardization. Scheffé and T-R3 then give dᵢ exactly.

- Uses: F1, F2, F3 (whitening and rotation are bijections), F5 (marginals
  of a normal), F8, T-R3.
- Used by: the variance term of `.two_block_tv_bound_one()`. It sorts the
  eigenvalues in ascending order, as Lemma 2 requires.
- **Lean (`TwoBlockGibbs/GaussianTarget/Lemma2.lean`):** proved, with no cited assumption (F7 is
  proved).
  Core 27's full-density Scheffé step is replaced by the diagonal chain:
  each step is the exact TV between two spherical normals
  (`SF/Gaussian/TVSpherical.lean`, `tv_pi_gaussianReal`), which is `dTerm`.
  `lemma2_core` states it with k the sorted eigenvalues of Σ₁⁻¹Σ₂ (similar
  to Σ₂^{1/2}Σ₁⁻¹Σ₂^{1/2}), from `exists_sorted_simultaneous_diag` (F8).

**T-R5. Remark 5 (envelope for dᵢ).** For rᵢ > 1,

    dᵢ ≤ erf_{n+1−i}(√(rᵢ(n+1−i)/2)) − erf_{n+1−i}(√((n+1−i)/(2rᵢ)))
       ≤ (√rᵢ − 1/√rᵢ) √((n+1−i)/2) c_{n+1−i}.

- Uses: 1 − 1/r ≤ ln r ≤ r − 1 (elementary, in Mathlib), monotonicity of
  erfₙ, and T-R2.

**T-T2. Theorem 2 (combined bound).** Under Lemma 2's hypotheses,

    ‖N(μ₁, Σ₁), N(μ₂, Σ₂)‖ ≤ Σᵢ dᵢ + erf₁( ½ √((μ₂−μ₁)ᵀΣ₂⁻¹(μ₂−μ₁)) / √2 ).

- Proof: pass through N(μ₁, Σ₂). Lemma 2 bounds the first step, and
  Lemma 1 with Σ₂ the second.
- Uses: F1, T-L1, T-L2.

**Out of scope**, because the package does not use them:

- Theorem 1 (Pinsker) and Claim 1 (the KL divergence between normals),
  which are cited only.
- Remark 6. Its mean-term constant needs Remark 2 at index 1, as do
  Remarks 4, 16 and 18 and Corollary 1 (§4).

### Part C: the two-block Gibbs sampler

**T-SP. The spectrum of A.** Core 27 uses this implicitly ("A is a
convergent matrix", in the proof of Claim 3), and Core 28-S02 states it.

If P ≻ 0, then:

- A is symmetric positive semidefinite;
- its eigenvalues lie in [0, 1);
- I − A = P₁₁^{−1/2} Σ₁₁⁻¹ P₁₁^{−1/2}.

Uses: F8 (spectral theorem), the Schur complement, T-R12.

**T-R12. Remark 12 (block-inverse identities).** Pure linear algebra:

- Σ₁₁⁻¹ = P₁₁ − P₁₂P₂₂⁻¹P₂₁;
- Σ₂₂⁻¹ = P₂₂ − P₂₁P₁₁⁻¹P₁₂;
- Σ₁₂Σ₂₂⁻¹ = −P₁₁⁻¹P₁₂;
- Σ₂₁Σ₁₁⁻¹ = −P₂₂⁻¹P₂₁.

**T-R14. Remark 14 (conditional means).** E[x₁ | x₂] and E[x₂ | x₁] are
given by the standard formulas.

- Uses: F6.

**T-R7. Remark 7 (the l-step kernel is normal).** Q^{(l)}_{X₁}(x₁⁽⁰⁾, ·)
is multivariate normal, with mean E[x₁⁽ˡ⁾ | x₁⁽⁰⁾] and covariance Σ₁₁⁽ˡ⁾.

- Proof: induction on l, using F6 (Gaussian conditionals, and the fact
  that a normal law pushed through a linear-Gaussian kernel is normal).

**T-C2 / T-C4. Claims 2 and 4 (mean recursion).**

    E[x₁⁽ˡ⁾ | x₁⁽⁰⁾] − μ₁ = T(E[x₁⁽ˡ⁻¹⁾ | x₁⁽⁰⁾] − μ₁) = Tˡ(x₁⁽⁰⁾ − μ₁).

Its squared Σ₁₁⁻¹-norm is at most (λ*)^{2l} D₀.

- Uses: T-R14, T-R12, T-R8, T-SP.

**T-R8. Remark 8 (computable rate).** The eigenvalues of
Σ₁₁^{−1/2}Σ₁₂Σ₂₂⁻¹Σ₂₁Σ₁₁^{−1/2} are those of A.

- Uses: T-R12 and similarity.
- Used by: `two_block_rate()`, which uses only the blocks of P.

**T-R13. Remark 13 (variance recursion).**

    Σ₁₁⁽ˡ⁾ = P₁₁⁻¹ + P₁₁⁻¹P₁₂P₂₂⁻¹P₂₁P₁₁⁻¹
             + P₁₁⁻¹P₁₂P₂₂⁻¹P₂₁ Σ₁₁⁽ˡ⁻¹⁾ P₁₂P₂₂⁻¹P₂₁P₁₁⁻¹.

- Uses: F6 (the law of total variance for linear-Gaussian kernels),
  T-R12.

**T-C3. Claim 3 (variance after l sweeps).**

    Σ₁₁⁽ˡ⁾ = P₁₁^{−1/2} (Σ_{i=1}^{2l} A^{i−1}) P₁₁^{−1/2},
    Σ₁₁^{−1/2} Σ₁₁⁽ˡ⁾ Σ₁₁^{−1/2} = I − A^{2l}.

- Proof, as in Core 27: induction on l with T-R13, then T-SP for the
  second identity.

**T-R11. Remarks 11 and 17 (the ratios after l sweeps).** With
kᵢ⁽ˡ⁾ = 1/(1 − aᵢ^{2l}),

    rᵢ⁽ˡ⁾ = (1 − aᵢ₋₁^{2l}) / (1 − aᵢ^{2l}).

For l ≥ 1,

    √rᵢ⁽ˡ⁾ − 1/√rᵢ⁽ˡ⁾ = (aᵢ^{2l} − aᵢ₋₁^{2l}) / (√(1−aᵢ^{2l}) √(1−aᵢ₋₁^{2l}))
                      ≤ aᵢ^{2l} / (√(1−aᵢ²) √(1−aᵢ₋₁²)).

- Uses: T-C3, T-SP, elementary facts (aᵢ^{2l} ≤ aᵢ² for l ≥ 1).

**T-T3. Theorem 3 (TV bound after l sweeps).**

    ‖Q^{(l)}_{X₁}(x₁⁽⁰⁾, ·), N(μ₁, Σ₁₁)‖ ≤ Σᵢ dᵢ⁽ˡ⁾ + erf₁( ½ (λ*)ˡ √D₀ / √2 ),

with rᵢ⁽ˡ⁾ as in T-R11.

- Proof, as in Core 27: T-R7, then T-T2 with Σ₁ = Σ₁₁⁽ˡ⁾ and Σ₂ = Σ₁₁,
  then T-C3, T-R11 and T-C2. The ordering hypothesis holds because
  I − A^{2l} ⪯ I.
- Used by: `two_block_tv_bound(method = "theorem3")`.

**T-R18. Remark 18 (envelope for the mean term), at index 1.**

    erf₁( ½ (λ*)ˡ √D₀ / √2 ) ≤ (λ*)ˡ √(D₀/(2π)).

The manuscript's constant is 1/∫₀^∞ e^{−u²}u^{n−1}du. With index 1 that is
1/∫₀^∞ e^{−u²}du = 2/√π = c₁, which gives the form above. Core 27's notes
on the implementation already read it this way, and so does the code.

- Uses: T-R4, which is T-R2 with index 1.

**T-Cor1. Corollary 1, as implemented.** For l ≥ 1,

    TV ≤ (λ*)ˡ √(D₀/(2π))
         + Σᵢ [ aᵢ^{2l} / (√(1−aᵢ²) √(1−aᵢ₋₁²)) ] √((n+1−i)/2) c_{n+1−i}.

Hence the sampler is geometrically ergodic for X₁, in the sense of
Definition 7 with t = λ*.

- Uses: T-T3, T-R5, T-R11, T-R18.
- Used by: `two_block_tv_bound(method = "corollary1")`.
- This form differs from the display in two places: the mean term uses
  Remark 2 at index 1, and the variance term includes Remark 5's
  √((n+1−i)/2) (§4).

---

## 3. Assumptions

Each assumption is stated at the strength used. The references are at
chapter level; exact theorem numbers are still to be pinpointed.

**F1. TV is a metric.** TV is a metric with values in [0, 1]; in
particular, it satisfies the triangle inequality.
- Reference: Levin, Peres & Wilmer (2017), *Markov Chains and Mixing
  Times*, 2nd ed., Ch. 4.
- **Proved** in `SF/TotalVariation/Basic.lean` (`tv_nonneg`, `tv_le_one`, `tv_self`, `tv_comm`,
  `tv_triangle`), via `tv_eq_half_tvDist` (Definition 2 = Mathlib's
  `tvDist / 2`).

**F2. Scheffé's identity.** If P = f·λ and Q = g·λ for a σ-finite
measure λ, then

    ‖P, Q‖_TV = P{f > g} − Q{f > g} = ½ ∫ |f − g| dλ,

and likewise with ≥ in place of >.
- References: Scheffé (1947), *Ann. Math. Statist.* 18, 434–438; Tsybakov
  (2009), *Introduction to Nonparametric Estimation*, §2.4.
- **Proved** in `SF/TotalVariation/Basic.lean`, set form (`scheffe`, `scheffe'`), with no
  σ-finiteness needed. The ½ ∫ |f − g| form is not proved; Core 27's proofs
  use only the set form.

**F3. Invariance under bijections.** If h is a measurable bijection with
measurable inverse, then ‖h#P, h#Q‖_TV = ‖P, Q‖_TV.
- Reference: Polyanskiy & Wu (2025), *Information Theory: From Coding to
  Learning*, the chapter on f-divergences (data processing).
- **Proved** in `SF/TotalVariation/Basic.lean` (`tv_map_equiv`), from data processing
  (`tv_map_le`).

**F4. A common independent factor.** TV(P ⊗ R, Q ⊗ R) = TV(P, Q).
- Needed for Lemma 1, after whitening and rotation: the two laws differ only
  in the first coordinate.
- **Proved** in `SF/TotalVariation/Basic.lean` (`tv_prod_right`, `tv_prod_left`).

**F5. Gaussian transformations.**
- Affine maps: x ↦ c + Mx maps N(μ, Σ) to N(c + Mμ, MΣMᵀ).
- Coordinate marginals of a normal are normal.
- N(0, I) is the product of univariate standard normals.
- References: Anderson (2003), *An Introduction to Multivariate Statistical
  Analysis*, 3rd ed., Ch. 2; Muirhead (1982), *Aspects of Multivariate
  Statistical Theory*, Ch. 1.
- Affine maps and whitening **proved** in `SF/Gaussian/Basic.lean`
  (`multivariateGaussian_map_affine`, `multivariateGaussian_whiten`).
  Sums of independent normals **proved** in `SF/Gaussian/Convolution.lean`
  (`multivariateGaussian_conv`), and diagonal normals as products in
  `SF/Gaussian/Diagonal.lean`.
  Marginals and the product structure are in Mathlib
  (`measurePreserving_eval_multivariateGaussian`,
  `stdGaussian_eq_map_pi_orthonormalBasis`).

**F6. Gaussian conditionals and linear-Gaussian kernels.**
- The conditionals of a joint normal are normal, with the standard mean
  and covariance formulas.
- If X ~ N(m, S) and Y | X ~ N(c + BX, R), then Y ~ N(c + Bm, BSBᵀ + R).
- References: Anderson (2003), Ch. 2; Muirhead (1982), Ch. 1.
- **Second part proved** (`affineGaussKernel_comp`, and for rectangular `B`
  `affineGaussKernelRect_comp`, in `SF/Gaussian/LinearKernel.lean`).
- **First part not used.** Lean defines the block updates by Remark 14's
  formulas (`upd2`, `upd1`), so no bound depends on it; it only connects
  those formulas to N(μ, Σ). Optional item 4.7 in `PLAN.md`.

**F7. The χ² law of ‖Z‖².** If Z ~ N(0, I_m), then ‖Z‖² ~ χ²_m, with
density t^{m/2−1} e^{−t/2} / (2^{m/2} Γ(m/2)) for t > 0.
- References: Johnson, Kotz & Balakrishnan (1994), *Continuous Univariate
  Distributions*, Vol. 1, 2nd ed., Ch. 18; Muirhead (1982), Ch. 1.
- Stated in Lean as the property `ChiNormLaw ι` (`SF/Gaussian/ChiLaw.lean`;
  `ChiNormLawAll` for every dimension ≥ 1), in the equivalent χ form for the
  norm: P(‖Z‖ ≤ α) = ∫₀^α 2^{1−m/2} r^{m−1} e^{−r²/2} / Γ(m/2) dr. This is
  the density above after t = r² (same reference, the χ distribution). The
  norm form makes the substitution into Definition 1 linear.
- **Proved** (31 Dec 2026) in `SF/Gaussian/ChiLawProof.lean`:
  `map_normSq_stdGaussian` (‖Z‖² ~ χ²_m) from Stat-Lean's
  `map_sum_sq_eq_chiSquared` (https://github.com/StatLean/Stat-Lean,
  `StatLean/MultipleTesting/ForMathlib/ChiSquared.lean`, χ²_m defined as
  Mathlib's Gamma(m/2, 1/2)), then `chiNormLaw` and `chiNormLawAll` by the
  substitution t = r². Remark 3 follows (`remark3`, wrapping
  `multivariateGaussian_ball`).
- `ChiNormLaw` is false for m = 0 (Mathlib sets Γ(0) = 0), so
  `ChiNormLawAll` requires m ≥ 1. Before 31 Dec 2026 it quantified over all
  dimensions, which made it unsatisfiable and Lemma 2 and Theorem 2
  vacuous as then stated; corrected and proved the same day.

**F8. Spectral theorem.** Real symmetric matrices are orthogonally
diagonalizable. For S, S′ ≻ 0, the matrix Σ₂^{1/2}Σ₁⁻¹Σ₂^{1/2} is
symmetric positive definite with real eigenvalues.
- Reference: Horn & Johnson (2013), *Matrix Analysis*, 2nd ed., Ch. 4 and
  §7.6.
- **Proved**, from Mathlib's spectral theorem
  (`Matrix.IsHermitian.eigenvectorUnitary`), in
  `StatFoundations/LinearAlgebra/SimultaneousDiag.lean` (`herm_diag`,
  `exists_simultaneous_diag`, `exists_sorted_simultaneous_diag`).

**F9. The 1-D normal CDF.** Φ is continuous and strictly increasing, and
Φ(−t) = 1 − Φ(t).
- Reference: Billingsley (1995), *Probability and Measure*, 3rd ed.
- Provable from Mathlib's `gaussianReal`.
- Symmetry **proved** in `SF/Gaussian/Basic.lean` (`Phi_neg`). Continuity
  and strict monotonicity turned out not to be needed.

**Elementary facts, proved rather than assumed:**

- 1 − 1/r ≤ ln r ≤ r − 1 for r > 0;
- ∫₀^∞ e^{−u²}u^m du = Γ((m+1)/2)/2;
- Γ(1/2) = √π.

F4 is used for Lemma 1, not Lemma 2: Core 27's proof of Lemma 2 applies
Scheffé to the full density, without a product step. Core 28-S02 can use
F4 and `tv_map_le` (its G1) from `SF/TotalVariation/Basic.lean`.

---

## 4. Displays in Core 27 that are wrong as written

These were checked against the 2020 manuscript
(`Multivariate_Normal_Distances_07_20_20.pdf`). The code uses the
corrected forms, and since 1 Jan 2027 so does Core 27: its displays are
corrected in place and listed in its section "Corrections to the
manuscript's displays".

Constants are labelled as in Core 27's implementation notes, by the
exponent: cₘ = 2e^{−m/2}(m/2)^{m/2}/Γ((m+1)/2) is Remark 2's constant for
erf_{m+1} (in Lean, `erfConst (m+1)`). So c₀ = 2/√π is the constant for
erf₁.

**1. The mean-term constant needs Remark 2 at index 1 (one slip, five
places).**
- Remark 2 is correct for erfₙ, where n is the index of the error
  function.
- The mean terms bound **erf₁**, so they need Remark 2 with index 1, which
  gives c₀ = 2/√π.
- The manuscript instead writes n, which in these results is the dimension
  of the normals. It does so in:
  - Remark 4: Remark 2's full constant with n;
  - Remark 6 and the mean term of Corollary 1: the full constant, with a
    free index i;
  - Remarks 16 and 18: 1/∫₀^∞ e^{−u²}u^{n−1}du.
- Read with the dimension n, the bounds fail:
  - Remark 4 for n ≥ 2, since c_{n−1} < c₀ there (c₁ = 0.858, c₂ = 0.830,
    …, tending to 2/√(2π) ≈ 0.798);
  - Remarks 16 and 18 for n ≥ 6, where 1/∫₀^∞ e^{−u²}u^{n−1}du drops below
    c₀; at n = 6 it equals 1.
- Read with index 1, all of them give c₀ and are correct.
- **Done:** Core 27 now states every mean-term constant as 2/√π.

**2. The variance-term constants are correct.** Remark 5 and Corollary 1
bound erf_{n+1−i} and use Remark 2 at index n+1−i, with exponent n−i.
There the index of the error function and the n in the formula agree.

**3. Other displays.**

| Display | Problem | Fix |
|---|---|---|
| Corollary 1, variance term | The factor √((n+1−i)/2) of Remark 5 is missing. | Include it. Already noted in Core 27. |
| Remark 16, variance term | Has (n+1−i)/2 where Remark 5 has √((n+1−i)/2). For m = n+1−i ≥ 2 this is weaker, so still valid. For m = 1 it is not justified by Remark 5's chain of inequalities, but checked numerically for r ∈ [1.001, 20] it still holds, because Remark 5 has slack (for example, at r = 2 the actual dᵢ is 0.166 against 0.399). | A typo; use √((n+1−i)/2). |
| Definition 7 | Has t^k. | Use t^l. |
| Remarks 6, 16, mean term | Σ⁻¹ | Σ₂⁻¹, as in Theorem 2. |
| Definition 4, x₂-update | Mean μ₂ + Σ₁₂Σ₂₂⁻¹(x₁ − μ₁); the dimensions do not match unless the blocks have the same size. | μ₂ + Σ₂₁Σ₁₁⁻¹(x₁ − μ₁) = μ₂ − P₂₂⁻¹P₂₁(x₁ − μ₁). Found while formalizing Layer 4. |
| Remarks 11, 17, Theorem 3 | "The ith eigenvalue", order not stated. | Ascending, as Lemma 2 needs. |
| Corollary 1, ergodicity | t = λ*. | Fails for λ* = 0 (Definition 7 needs t > 0); any t ∈ (0, 1) then. Lean uses max(λ*, ½). |

All of these are now corrected in Core 27 (1 Jan 2027).

---

## 5. Dependencies

| Target | Uses |
|---|---|
| T-R2 Remark 2 | elementary |
| T-R3 Remark 3 | F5, F7 |
| T-L1 Lemma 1 | F2, F5, F9, T-R3 |
| T-R4 Remark 4 (corrected) | T-R2 |
| T-L2 Lemma 2 | F1, F2, F3, F5, F8, T-R3 |
| T-R5 Remark 5 | T-R2, elementary |
| T-T2 Theorem 2 | F1, T-L1, T-L2 |
| T-R12 Remark 12 | linear algebra |
| T-SP spectrum of A | F8, T-R12 |
| T-R14 Remark 14 | F6 |
| T-R7 Remark 7 | F6 |
| T-C2/C4 Claims 2 and 4 | T-R14, T-R12, T-R8, T-SP |
| T-R8 Remark 8 | T-R12 |
| T-R13 Remark 13 | F6, T-R12 |
| T-C3 Claim 3 | T-R13, T-SP |
| T-R11 Remarks 11 and 17 | T-C3, T-SP |
| T-T3 Theorem 3 | T-R7, T-T2, T-C3, T-R11, T-C2 |
| T-R18 Remark 18 | T-R4 |
| T-Cor1 Corollary 1 | T-T3, T-R5, T-R11, T-R18 |

---

## 6. Open items

1. **Pinpoint references.** Exact theorem numbers for F6's first part,
   if it is ever formalized or cited. (Every assumption used is now
   proved, so the references are background only.)
2. ~~Core 27's list of corrections.~~ Done 1 Jan 2027: Core 27's displays
   are corrected and the corrections listed there (§4).
3. ~~The Lean definition of erfₙ.~~ Done: `erfN` is Definition 1 (Brown's
   integral), T-R2 is proved by calculus on it, and T-R3 is a theorem.
4. **Mathlib inventory (Stage 2).** Done for Layer 3
   (`MATHLIB_INVENTORY.md`); F7 was then proved via Stat-Lean. Still open:
   F6's first part against Stat-Lean's Gaussian conditioning results
   (only if 4.7 is taken up).
