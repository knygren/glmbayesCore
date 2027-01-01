# Core 27: Lean build plan

This file says **in which order** the Core 27 results will be formalized
and **which Lean file** will hold each one. The statements, assumptions and
references are in `ASSUMPTIONS.md`; IDs such as T-L2 and F7 refer to that
document.

Status (31 Dec 2026): **M1–M4 done.** Layers 1–3 are proved, built against Mathlib `a202af4c` with no `sorry`; every result depends only on `propext`, `Classical.choice` and `Quot.sound`, with F7 the only cited assumption (as the hypothesis `ChiNormLaw` / `ChiNormLawAll`).

- Layer 1: Remarks 2, 4, 5, 17 and 18 (`Remark2.lean`, `Envelope.lean`).
- Layer 2: Remark 12 and the two forms of T (`BlockInverse.lean`); the spectrum of A in [0, 1) and Remark 8 (`RateMatrix.lean`); Claim 3 and Remark 11 (`VarianceAlgebra.lean`); Claim 2's contraction (`Contraction.lean`). All stated for any whitening R of P₁₁ (Rᴴ P₁₁ R = I) instead of P₁₁^{-1/2}.
- Layer 3: Remark 3 (`Remark3.lean`, from F7); Lemma 1 with no cited assumption, also with Core 27's δ (`Lemma1.lean`, M3); Lemma 2, including `lemma2_eigen` (F8, from Mathlib's spectral theorem) and `lemma2_core` in Core 27's terms (`Lemma2.lean`); Theorem 2 and `theorem2_core` (`Theorem2.lean`, M4).

On 31 Dec 2026 the general results were moved to the `StatFoundations` library (`../LIBRARY_SPLIT.md`). Core 27's files keep the numbered results, thin wrappers under Core 27's names, and Core 27's own objects. File names below are the current ones.

Representation (`MATHLIB_INVENTORY.md` §3, agreed): N(μ, Σ) is `multivariateGaussian`; TV is `tvDist / 2`; F6 and F7 stay cited.

Next: Layer 4 (M5). Layer 4 is planned.

---

## 1. Project layout

```
lean/                              Lake project (excluded from the R build: ^lean$ in .Rbuildignore)
  lean-toolchain                   pinned Lean version
  lakefile.toml                    libraries StatFoundations and Core27; Statlib, then Mathlib
  README.md                        index of the libraries and vignette folders
  LIBRARY_SPLIT.md                 what is general and what is Core 27, and why
  STATLIB_INVENTORY.md             what Statlib offers us
  patches/                         the local Statlib patch
  StatFoundations.lean             library root
  StatFoundations/
    Misc.lean                      card_block, runMax
    SpecialFunctions/ErfN.lean     Definition 1 (erfN), its Γ form, the Lipschitz bounds
    LinearAlgebra/Schur.lean       block inverses and Schur complements
    LinearAlgebra/Spectral.lean    eigenvector and conjugation facts
    LinearAlgebra/SimultaneousDiag.lean   spectral theorem (F8); sorted simultaneous diagonalization
    Probability/TotalVariation/Basic.lean         Definition 2 (tv); F1–F4; Scheffé (F2); telescoping
    Probability/TotalVariation/StatlibBridge.lean Statlib results for tv (built separately)
    Probability/Gaussian/Basic.lean       F5 affine images and whitening; Φ and F9
    Probability/Gaussian/Convolution.lean sums of independent normals; the rank-one normal
    Probability/Gaussian/Diagonal.lean    diagonal normals as products; product densities
    Probability/Gaussian/ChiLaw.lean      F7 (cited) and ball probabilities
    Probability/Gaussian/OneDim.lean      TV between 1-D normals; 2Φ(a) − 1 = erf₁(a/√2)
    Probability/Gaussian/TVSameCovariance.lean  TV between normals with a common covariance
    Probability/Gaussian/TVSpherical.lean TV between centred spherical normals (sphericalTV)
  Core27.lean                      Core 27 root; #print axioms checks
  Core27/
    ASSUMPTIONS.md                 statements, assumptions, references
    PLAN.md                        this file
    MATHLIB_INVENTORY.md           the Stage 2 inventory (historical file names)
    Defs.lean                      dTerm (Lemma 2's dᵢ), GeomErgodic (Definition 7)
    Assumptions.lean               placeholder for sampler-specific cited assumptions
    Remark2.lean                   Remark 2 (wrappers)
    Envelope.lean                  Remarks 4, 5, 17, 18
    BlockInverse.lean              Remark 12 (wrappers); the two forms of T
    RateMatrix.lean                spectrum of A (T-SP); Remark 8
    VarianceAlgebra.lean           Claim 3 as a matrix identity; Remark 11
    Contraction.lean               Claim 2's contraction
    Remark3.lean                   Remark 3 (wrapper, F7)
    Lemma1.lean                    Lemma 1, erf₁ form and Core 27's δ
    Lemma2.lean                    Lemma 2: the chain, lemma2, lemma2_eigen, lemma2_core
    Theorem2.lean                  Theorem 2, theorem2_core
    GibbsKernel.lean               (Layer 4) Remarks 13, 14 and 7; Claims 2 and 4
    Theorem3.lean                  (Layer 4) Theorem 3
    Corollary1.lean                (Layer 4) Corollary 1; geometric ergodicity
  Core28-S02/                      its own ASSUMPTIONS.md, PLAN.md and Lean files
```

Lean module names follow the folders, for example `Core27.Lemma2`. A later
vignette imports what it needs, for example `import Core27.Theorem3`.

---

## 2. Build order

The work is in five layers. The first two use no measure theory at all.
They can be finished and fully checked before any decision about how
Gaussian measures are represented, and they cover every constant that §4
of `ASSUMPTIONS.md` corrects.

### Layer 0: definitions and assumptions

`Defs.lean`, `Assumptions.lean`

| ID | Content | Notes |
|---|---|---|
| D1 | `erfN n x`, Definition 1 (Brown's integral) | real analysis only |
| D2 | `tv μ ν`, Definition 2: sup over measurable sets | a probability measure on a measurable space |
| DN | `normal μ Σ`, the multivariate normal on `EuclideanSpace ℝ (Fin n)` | **Decision needed** (§3) |
| D4–D6 | the Gibbs kernel, its x₁-marginal and its l-step kernel | via Mathlib's `ProbabilityTheory.Kernel` |
| D7 | `GeomErgodic`, Definition 7 (with t^l) | |
| F-props | F2, F5, F6, F7, F8 as `def … : Prop`, with references | F1, F3, F9 are proved in Layer 2 |

Size: small for D1, D2 and D7. DN and D4–D6 are medium; they depend on the
decision in §3.

### Layer 1: error functions and envelopes (calculus only)

`Remark2.lean` (from `StatFoundations/SpecialFunctions/ErfN.lean`), `Envelope.lean`

| Order | ID | Result | Depends on | Size |
|---|---|---|---|---|
| 1.1 | — | erfₙ is in [0, 1], increasing and continuous; ∫₀^∞ e^{−u²}u^m du = Γ((m+1)/2)/2 | D1 | S |
| 1.2 | T-R2 | **Remark 2**: erfₙ is Lipschitz with constant cₙ, and erfₙ(x) ≤ cₙx | 1.1 | M |
| 1.3 | — | cₘ in the code's Γ form: 2e^{−m/2}(m/2)^{m/2}/Γ((m+1)/2) | 1.1, 1.2 | S |
| 1.4 | T-R4, T-R18 | **Remarks 4 and 18 at index 1**: erf₁(z) ≤ (2/√π)z | 1.2 | S |
| 1.5 | — | c₁ is optimal: for n ≥ 2, erf₁(z) ≤ cₙz fails for small z | 1.2 | S (optional; documents the §4 finding) |
| 1.6 | T-R5 | **Remark 5**: the envelope for dᵢ, with √((n+1−i)/2) | 1.2, ln-bounds | M |
| 1.7 | T-R11 (inequality) | **Remark 17**: √r − 1/√r ≤ aᵢ^{2l}/(√(1−aᵢ²)√(1−aᵢ₋₁²)) | elementary | S |

Milestone **M1**: all scalar constants and envelopes are checked in Lean.
This includes the corrected Corollary 1 constants, and it is independent of
everything later.

### Layer 2: linear algebra (no probability)

`BlockInverse.lean`, `RateMatrix.lean`, `VarianceAlgebra.lean`

| Order | ID | Result | Depends on | Size |
|---|---|---|---|---|
| 2.1 | T-R12 | **Remark 12**: block-inverse identities (Schur complement) | Mathlib `Matrix`, `PosDef` | M |
| 2.2 | T-SP | the **spectrum of A**: A ⪰ 0, eigenvalues in [0, 1), and I − A = P₁₁^{−1/2}Σ₁₁⁻¹P₁₁^{−1/2} | 2.1, F8 | M |
| 2.3 | T-R8 | **Remark 8**: the Σ-form and P-form rate matrices have the same eigenvalues (similarity) | 2.1 | S |
| 2.4 | T-C3 (algebra) | **Claim 3 as an identity**: if S_l satisfies Remark 13's recursion with S₀ = 0, then S_l = P₁₁^{−1/2}(Σ_{i<2l} Aⁱ)P₁₁^{−1/2} and Σ₁₁^{−1/2}S_lΣ₁₁^{−1/2} = I − A^{2l} | 2.1, 2.2 | M |
| 2.5 | T-R11 | **Remark 11**: the eigenvalues of (I − A^{2l})⁻¹ are 1/(1 − aᵢ^{2l}), so rᵢ⁽ˡ⁾ = (1 − aᵢ₋₁^{2l})/(1 − aᵢ^{2l}) | 2.2, 2.4 | S |
| 2.6 | T-C2 (algebra) | **Claim 2 as an identity**: ‖Tˡe‖²_{Σ₁₁⁻¹} ≤ (λ*)^{2l}‖e‖²_{Σ₁₁⁻¹} | 2.2, 2.3 | S |

Milestone **M2**: all the sampler's moment algebra is checked. What remains
for the sampler (Layer 4) is showing that the chain's mean and covariance
satisfy these recursions.

Claim 3 has its own proof by induction in Core 27. Here the induction is
separated from the probability: 2.4 proves it for any sequence satisfying
the recursion, and Layer 4 shows that the chain's covariance is such a
sequence.

### Layer 3: total variation between normal laws

`Remark3.lean`, `Lemma1.lean`, `Lemma2.lean`, `Theorem2.lean`, with the
general parts in `StatFoundations/Probability/` (originally `TV.lean`,
`Gaussian.lean`, `Chi.lean`, `Diagonal.lean`)

| Order | ID | Result | Depends on | Size |
|---|---|---|---|---|
| 3.1 | F1, F3 | TV is a metric with values in [0, 1]; invariant under measurable bijections | D2 | S–M |
| 3.2 | F2 | Scheffé's identity: assumed at first; a proof is a candidate | D2 | (M if proved) |
| 3.3 | F9 | properties of the 1-D normal CDF, from Mathlib's `gaussianReal` | DN | S |
| 3.4 | T-R3 | **Remark 3**: P(‖Σ^{−1/2}(x−μ)‖ ≤ α) = erfₙ(α/√2) | F5, F7, 1.1 | M |
| 3.5 | T-L1 | **Lemma 1** | F2, F5, F9, 3.4 | M |
| 3.6 | T-L2 | **Lemma 2** (the Aᵢ chain of Core 27's proof) | F1, F2, F3, F5, F8, 3.4 | L |
| 3.7 | T-T2 | **Theorem 2** | 3.1, 3.5, 3.6 | S |

Milestone **M3**: Lemma 1 and Theorem 2's mean part.
Milestone **M4**: Lemma 2 and Theorem 2. Lemma 2 is the single largest
proof.

### Layer 4: the two-block Gibbs sampler

`GibbsKernel.lean`, `Theorem3.lean`, `Corollary1.lean`

| Order | ID | Result | Depends on | Size |
|---|---|---|---|---|
| 4.1 | T-R14 | **Remark 14**: conditional means | F6, 2.1 | S |
| 4.2 | T-R7, T-R13 | **Remark 7** (the l-step kernel is normal) and **Remark 13** (the covariance recursion), proved together by induction on l | F6, D4–D6, 2.1 | L |
| 4.3 | T-C2/C4 | **Claims 2 and 4**: the mean recursion for the chain | 4.1, 4.2, 2.6 | M |
| 4.4 | T-C3 | **Claim 3** for the chain: 4.2 plus 2.4 | 4.2, 2.4 | S |
| 4.5 | T-T3 | **Theorem 3** | 3.7, 4.2, 4.3, 4.4, 2.5 | M |
| 4.6 | T-Cor1 | **Corollary 1**, as implemented: Theorem 3 plus 1.4, 1.6, 1.7; then `GeomErgodic` | 4.5, M1 | M |

Milestone **M5**: Theorem 3 and Corollary 1, the two results the package
evaluates.

### Dependency graph

```mermaid
graph TD
  D1[Def 1 erfN] --> R2[Remark 2]
  R2 --> R4[Remarks 4, 18 at index 1]
  R2 --> R5[Remark 5]
  R12[Remark 12] --> SP[Spectrum of A]
  R12 --> R8[Remark 8]
  SP --> C3a[Claim 3 algebra]
  SP --> R11[Remark 11]
  C3a --> R11
  SP --> C2a[Claim 2 algebra]
  R8 --> C2a
  D1 --> R3[Remark 3]
  F7[F7 chi-square] --> R3
  R3 --> L1[Lemma 1]
  R3 --> L2[Lemma 2]
  F2[F2 Scheffe] --> L1
  F2 --> L2
  L1 --> T2[Theorem 2]
  L2 --> T2
  F6[F6 Gaussian kernels] --> R7[Remarks 7, 13]
  R7 --> C3[Claim 3 chain]
  C3a --> C3
  R7 --> C2[Claims 2, 4 chain]
  C2a --> C2
  T2 --> T3[Theorem 3]
  C3 --> T3
  C2 --> T3
  R11 --> T3
  T3 --> Cor1[Corollary 1]
  R4 --> Cor1
  R5 --> Cor1
```

---

## 2b. Design: Lemma 2 in Lean (to agree before coding)

Core 27's proof (ASSUMPTIONS.md T-L2) applies Scheffé to full densities of
N(μ̃, Aᵢ⁻¹). Mathlib has no density for a general N(μ, Σ), so the plan uses
Lemma 1's tools, plus one new bridge for **diagonal** normals, which are
products of 1-D normals and so do have densities.

**Statement split.**

- `lemma2_diag`: for `k : Fin n → ℝ` monotone with `1 ≤ k₀`,
  TV(N(0, diag(1/k)), N(0, I)) ≤ Σᵢ dᵢ. This is where the content is.
- `lemma2`: the general statement, reduced to `lemma2_diag` by a W with
  W Σ₂ Wᵀ = I, W Σ₁ Wᵀ = diag(1/k) and V W = I (`tv_map_linear_eq`, then
  a translation to remove the common mean).
- `lemma2_eigen` (F8, later): such W, V exist, with k the eigenvalues of
  Σ₂^{1/2}Σ₁⁻¹Σ₂^{1/2} sorted ascending. Mathlib's spectral theorem gives
  the eigenbasis; sorting means reindexing `eigenvalues₀`, which Mathlib
  sorts in decreasing order. Until this is proved, `lemma2` takes W, V and
  k as hypotheses, as Lemma 1 does with W.

**Steps for `lemma2_diag`.**

| Step | Content | Tools | Size |
|---|---|---|---|
| 2.1 | **Diagonal normals are products:** N(0, diag v) = toLp # (Π_j N(0, v_j)) for v ≥ 0 (a zero variance gives a point mass, which Mathlib's `gaussianReal` already does) | characteristic functions, as in Mathlib's `map_pi_eq_stdGaussian` | M |
| 2.2 | **Telescoping:** TV(Aₙ, A₀) ≤ Σᵢ TV(Aᵢ, Aᵢ₋₁) | F1, induction | S |
| 2.3 | **Split off the common coordinates:** Aᵢ and Aᵢ₋₁ agree for j < i, so TV(Aᵢ, Aᵢ₋₁) = TV of the block j ≥ i, which is spherical: N(0, kᵢ⁻¹ I_m) against N(0, kᵢ₋₁⁻¹ I_m), m = n + 1 − i | 2.1, `MeasurableEquiv.piEquivPiSubtypeProd` with its measure-preserving lemma, F3, F4 | M |
| 2.4 | **Densities of the spherical block:** Π_j N(0, σ²) = (Π λ).withDensity(∏_j φ_σ(x_j)) | Not in Mathlib at our commit; proved in `Diagonal.lean` (`pi_withDensity_ofReal`) from `Measure.pi_eq`, `Measure.restrict_pi_pi` and Mathlib's Fubini for finite products (`integral_fintype_prod_eq_prod`) | M |
| 2.5 | **Scheffé on the block:** the set where one density exceeds the other is {Σ x_j² ≤ t} with Core 27's threshold t = m ln rᵢ /(kᵢ − kᵢ₋₁) | F2, then ∏ exp = exp Σ and monotonicity of exp | M |
| 2.6 | **The probabilities:** Π_j N(0, σ²){Σ x_j² ≤ t} = erf_m(√t/(σ√2)) | `map_pi_eq_stdGaussian`, scaling, F7 (`ChiNormLaw`), `chi_integral` | S–M |
| 2.7 | **Algebra:** the two erf terms equal Core 27's dᵢ, and dᵢ = 0 when rᵢ = 1 | `dTerm` in `Defs.lean`, log algebra | S |

**Files (as built, after the split).** 2.1, 2.3, 2.4 in
`StatFoundations/Probability/Gaussian/Diagonal.lean`; 2.2 in
`TotalVariation/Basic.lean`; 2.5–2.7 in `Gaussian/TVSpherical.lean`;
`lemma2_diag`, `lemma2`, `lemma2_eigen` and `lemma2_core` in
`Core27/Lemma2.lean`, with the simultaneous diagonalization in
`StatFoundations/LinearAlgebra/SimultaneousDiag.lean`. Theorem 2 in
`Core27/Theorem2.lean`. This section is otherwise kept as the design that
was agreed; step 2.5 ended up comparing product densities, not Core 27's
full density.

**Assumptions.** Only F7 stays cited (in 2.6, as `ChiNormLaw` for each
block dimension m). Everything else uses results already proved or in
Mathlib.

**Risks.** 2.4 (the product-density lemma) and 2.3 (the index bookkeeping
for "j ≥ i" on `Fin n`) are the parts most likely to grow. A fallback for
2.3, if the split is awkward, is Lemma 1's convolution route: write
N(0, Aᵢ⁻¹) as N(0, common part) ∗ N(0, block part). That gives the upper
bound directly, and an upper bound is all Lemma 2 needs.

## 3. Decisions made before Layer 3

Decided (`MATHLIB_INVENTORY.md` §3): N(μ, Σ) is Mathlib's `multivariateGaussian`; TV is real-valued, `tvDist / 2`; Lemma 2 is proved for the diagonal case and reduced to it. The original questions follow.

1. **How to represent N(μ, Σ).** One option is the image of the standard
   normal under x ↦ μ + Σ^{1/2}x. The other is a density with respect to
   Lebesgue measure on `EuclideanSpace ℝ (Fin n)`. The first makes F5
   (affine images) nearly definitional. The second makes Scheffé (F2) and
   the density comparisons in Lemmas 1 and 2 direct. Proving that the two
   agree is the main infrastructure cost. Check Mathlib's current Gaussian
   support first; this is part of the Stage 2 inventory.
2. **The type of TV.** Real-valued or `ENNReal`-valued. Real values keep the
   triangle inequality and the sums of Lemma 2 simple.
3. **How general Lemma 2 should be.** Prove it for the diagonal case
   N(μ̃, Λ⁻¹) versus N(μ̃, I), and reduce the general case by F3 and F8, as
   Core 27's proof does.

---

## 4. Suggested working sequence

1. Set up the toolchain: `lean-toolchain`, `lakefile.toml` and a pinned
   Mathlib. Add `^lean$` to `.Rbuildignore` and `.lake/` to `.gitignore`.
2. Layer 0 (D1, D2, D7) and **Layer 1 → M1**.
3. **Layer 2 → M2.**
4. The Stage 2 inventory of F2, F5, F6, F7 and F8 against Mathlib. Make the
   §3 decisions.
5. **Layer 3 → M3, M4.**
6. **Layer 4 → M5.**
7. `Core27.lean`: run `#print axioms` on Theorem 3 and Corollary 1, which
   should show only Lean's standard axioms. Check that the explicit
   arguments are exactly the F-assumptions listed in `ASSUMPTIONS.md` §5.

Steps 2 and 3 need no decision about measure theory, so they can start
straight away.

---

## 5. Other vignettes

Each vignette folder under `lean/` has its own `ASSUMPTIONS.md` and
`PLAN.md`. Core 28-S02's plan, `lean/Core28-S02/PLAN.md`, refers to this
file's milestones M1–M5 for what it imports.
