# Core 27: Lean build plan

This file says **in which order** the Core 27 results will be formalized
and **which Lean file** will hold each one. The statements, assumptions and
references are in `ASSUMPTIONS.md`; IDs such as T-L2 and F7 refer to that
document.

Status (31 Dec 2026): **M1 done; M2 nearly done.** Built against Mathlib `a202af4c` with no `sorry` (every result depends only on `propext`, `Classical.choice` and `Quot.sound`):

- Layer 1: Remarks 2, 4, 5, 17 and 18 (`ErfN.lean`, `Envelope.lean`).
- Layer 2: Remark 12 and the two forms of T (`BlockInverse.lean`); the spectrum of A in [0, 1) and Remark 8 (`RateMatrix.lean`); Claim 3 and Remark 11 (`VarianceAlgebra.lean`). These are stated for any whitening R of P₁₁ (Rᴴ P₁₁ R = I) instead of P₁₁^{-1/2}.

Still open in Layer 2: item 2.6 (Claim 2's contraction ‖Tˡe‖² ≤ (λ*)^{2l}‖e‖², which needs the spectral decomposition of A), and deriving P₁₁ − P₁₂P₂₂⁻¹P₂₁ ≻ 0 from P ≻ 0 (currently a hypothesis of the spectrum result). Layers 3–4 are planned.

---

## 1. Project layout

```
lean/                              Lake project (excluded from the R build: ^lean$ in .Rbuildignore)
  lean-toolchain                   pinned Lean version
  lakefile.toml                    one lean_lib per vignette folder; pinned Mathlib
  README.md                        index of the vignette folders
  Core27/
    ASSUMPTIONS.md                 statements, assumptions, references
    PLAN.md                        this file
    Defs.lean                      Definitions 1, 2, 4–7; the normal law; notation
    Assumptions.lean               F2, F5, F6, F7, F8 as named Props, with references
    ErfN.lean                      erfₙ basics; Remark 2; the Γ form of cₘ
    Envelope.lean                  Remark 5; Remark 17's inequality; Remarks 4 and 18 at index 1
    BlockInverse.lean              Remark 12; the Schur complement
    RateMatrix.lean                spectrum of A (T-SP); Remark 8
    VarianceAlgebra.lean           Claim 3 as a matrix identity; Remark 11
    TV.lean                        F1, F3 (proved); F2 (assumed until proved)
    Gaussian.lean                  F9 (proved); F5, F6 wrappers
    Chi.lean                       Remark 3 (from F7)
    Lemma1.lean                    Lemma 1
    Lemma2.lean                    Lemma 2
    Theorem2.lean                  Theorem 2
    GibbsKernel.lean               Remarks 13, 14 and 7; Claims 2 and 4
    Theorem3.lean                  Theorem 3
    Corollary1.lean                Corollary 1; geometric ergodicity (Definition 7)
    Core27.lean                    imports everything; #print axioms checks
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

`ErfN.lean`, `Envelope.lean`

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

`TV.lean`, `Gaussian.lean`, `Chi.lean`, `Lemma1.lean`, `Lemma2.lean`,
`Theorem2.lean`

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

## 3. Decisions to make before Layer 3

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
