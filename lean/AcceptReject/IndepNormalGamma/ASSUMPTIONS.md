# Core 05: formal verification (Lean)

## Targets, assumptions and scope

Status (1 Jan 2027): **complete.** Every target below is proved, with only
Lean's standard axioms, except G1′ (cited). Checked against
`vignettes/Core-05.Rmd` (the φ1d sampler for the independent normal–gamma
model). `INDEX.md` maps each numbered item to its Lean declarations. The
corrections of §3 have been made in the vignette itself.

### Scope: general properties, not the grid rule

Core 05 proves that drawing τ from its marginal by accept–reject and then
β from its conditional gives exact, independent draws, **for an envelope
built on any finite grid**, and it bounds the acceptance rate on any grid.
Those general results are the targets.

Out of scope, because they are implementation choices that affect only
efficiency (Core 05 says so itself, Section 3.7):

- how the grid is built: the Newton search for the mode, the step `h0`,
  the doubling once ℓ is `drop` below its maximum, the bisection of cells
  with Δⱼ > ε, the `top` and cell-limit rules;
- the tuning constants and everything in Core 09;
- numerical routines: `pgamma`/`qgamma`, the QR and eigendecompositions,
  floating point;
- the legacy envelope sampler over (β, τ).

In their place, one general result (N1 below) says what any refinement
rule achieves: as cells shrink and the tails are pushed out, the
guaranteed acceptance tends to 1.

Ground rules as for Core 27: Core 05's own results are proved, never
assumed; only clearly named standard results may be assumed, each as an
explicit hypothesis (never an `axiom`), and the aim is to prove those too.

### Structure of the argument

Section 3 of Core 05 depends on the data only through a few scalars: the
eigenvalues λⱼ ≥ 0, the whitened scores tⱼ, R₀ ≥ 0, a₀, b₀ > 0 and n_w.
So the Lean work splits cleanly:

- **Part I (Sections 3.1–3.6, 4):** V, S₊, D and ℓ defined from those
  scalars; the envelope on an arbitrary grid; validity and tightness. Pure
  real analysis, plus gamma integrals and accept–reject.
- **Part II (Section 2):** the link from the data and the priors to those
  scalars, and the composition sampler. Linear algebra and Gaussian
  integrals.

---

## 1. Target results

### Part I: the marginal of the precision

**Lemma 2 (properties of the components)**, for scalars as above:
(1) V is concave, −r/8 ≤ V″ ≤ 0, and V′ decreases from a₀ + n_w/2 to
a₀ + (n_w − r)/2; (2) the rate term; (3) S₊ ≥ 0 is increasing and concave
on [0, ∞) with S₊(0) = 0, S₊′ non-increasing, S₊(τ)/τ non-increasing, and
S₊ above every line through (τ_u, S₊(τ_u)) with slope at most S₊′(τ_v) on
[τ_u, τ_v]; (4) D is non-increasing and bounded.
- Uses: calculus (G4). See the corrections in §3.

**Assumption A.** a₀ + (n_w − r)/2 > 0. A hypothesis of the results that
need it, as in Core 05.

**The envelope on any grid (Section 3.3).** For anchors
ψ₁ < … < ψ_K (K ≥ 1): the tangents Tⱼ, the crossing points ψⱼ*, the
conflict bounds (slope sⱼ = S₊′(τⱼ₊₁) on cells, the chord slope s_L in the
left tail, the constant D(ψ_K) in the right tail), and the pieces
(αₖ, κₖ, ρₖ) of the table. Definitions, not results.

**Lemmas 4–6 (the three kinds of segment).** On each interior cell, the
left tail and the right tail: V ≤ the tangent(s), D ≤ the conflict bound,
and κ > 0, ρ > 0. Hence ℓ ≤ U on the segment, with the stated equalities.
- Uses: Lemma 2, Assumption A, b₀ > 0.

**Propositions 3–4 (decomposition and bounds).** On each piece,
ℓ − Uₖ = (V − T₍ₖ₎) + (D − Bₖ) ≤ 0. So ℓ ≤ U everywhere, for every grid.
- Uses: Lemmas 4–6.

**Lemma 3 (gamma pieces).** (1) e^{U(ψ)} dψ is a Gamma(κ, ρ) kernel on the
τ scale, truncated to [eᵃ, eᵇ]; (2) its mass is
e^α Γ(κ) ρ^{−κ} [G(eᵇ) − G(eᵃ)]. Item (3), the inversion draw, is a
numerical routine (out of scope).
- Uses: change of variables, the gamma integral (G3).

**Theorem 2 (exact sampling of the marginal).** Under Assumption A and
b₀ > 0, for the envelope on any finite grid (K ≥ 1), restricted to a
truncation window if one is used: Z_U < ∞; a candidate accepted with
probability exp(ℓ − U) has exactly the law ∝ e^ℓ; and the acceptance
probability is Z_ℓ/Z_U.
- Uses: Propositions 3–4, Lemma 3, accept–reject correctness (G1).
- The claim that accepted draws are **mutually independent** is about the
  stream of random numbers; it is cited (G1′), not formalized.

**Truncation (Section 4).** The same on any window [ψ_lo, ψ_hi]: every
inequality holds on the restricted support, and both tails become finite
segments.

**Lemma 7 (loss per cell).** On interior cell j, U − ℓ ≤ Δⱼ, with the
shape part (V′(u) − V′(v))(v − u)/4 and the conflict part
½[S₊(eᵛ) − S₊(eᵘ) − s(eᵛ − eᵘ)].
- Uses: Lemma 2; concave-above-chord and AM–GM.

**Corollary 1 (guaranteed acceptance).** On any grid,
Z_ℓ/Z_U ≥ Σⱼ e^{−Δⱼ} M̄ⱼ / Z_U. With Δⱼ ≤ ε on every cell and tails
carrying a fraction η of Z_U, this is at least (1 − η) e^{−ε}.
- Uses: Lemma 7, monotonicity of integrals.

### New: the acceptance tends to 1 under refinement

**N1. Second-order loss.** On a cell [u, v] with v ≤ ψ_max,
Δⱼ ≤ (r/32 + T₂ e^{2ψ_max}) (v − u)², with T₂ = Σ_{λⱼ>0} tⱼ²: the shape part
is at most (r/32)(v − u)² because V′ is Lipschitz with constant r/8
(|V″| ≤ r/8); the conflict part is at most T₂ (e^v − e^u)², because S₊′ is
Lipschitz on [0, ∞) with constant 2T₂. No lower end of the range is
needed. **Proved** (pointwise part, `Tightness.lean`). Hence, for grids with
mesh h on the range and tails carrying a fraction η of Z_U,

    π_acc ≥ (1 − η) · exp(−C h²) → 1   as h → 0 and η → 0.

This makes precise Core 05's statements that Δⱼ is "of second order in the
cell width" and that refinement terminates, without fixing any rule for
placing the anchors.

### Part II: the model

**Proposition 1 (conditional of β).** β | τ, y ~ N(m(τ), Q(τ)⁻¹), and the
joint posterior factorizes as stated (completing the square).

**Lemma 1 (closed forms).** (1) log|Q(τ)| = log|P₀| + Σⱼ log(1 + τλⱼ);
(2) the whitened coordinates are independent normals; (3)
S(τ) = R₀τ + S₊(τ); (4) the derivatives. Linear algebra, using the
simultaneous diagonalization of P₀ ≻ 0 and A = XᵀWX ⪰ 0.
- Uses: `StatFoundations.LinearAlgebra.SimultaneousDiag` (extended from
  two positive definite matrices to one positive definite and one
  positive semidefinite).

**Proposition 2 (marginal of τ).** p(τ | y) ∝
τ^{a₀+n_w/2−1} e^{−b₀τ} |Q(τ)|^{−1/2} e^{−S(τ)/2}.
- Uses: Proposition 1 and the Gaussian integral (G2).

**Theorem 1 (exactness of the two-step scheme).** If τ has the marginal
law of Proposition 2 and β | τ ~ N(m(τ), Q(τ)⁻¹), then (β, τ) has the
joint posterior law: joint = marginal ⊗ conditional kernel.
- Uses: Propositions 1–2, G2. Independence of successive pairs: as G1′.

---

## 2. Assumptions (standard results; all to be proved or taken from a library)

**G1. Accept–reject correctness.** If p ≤ c·q with p and q probability
densities, a candidate from q accepted with probability p/(c q) has law p,
and the acceptance probability is 1/c. Reference: von Neumann (1951);
Devroye (1986), §II.3. **Available:** Stat-Lean
`rejectionSampling_conditionalLaw`, `rejectionSampling_acceptProb`
(`ComputationalStatistics/MonteCarlo/RejectionSampling.lean`; two files to
patch to the module system).

**G1′. Independent rounds.** Successive accepted draws from independent
rounds are independent, and the number of rounds is geometric. Devroye
(1986), §II.3. Cited, not formalized (Stat-Lean leaves it out too).

**G2. The multivariate Gaussian integral.** ∫ exp(−½(β − m)ᵀQ(β − m)) dβ
= (2π)^{p/2} |Q|^{−1/2} for Q ≻ 0, i.e. N(m, Q⁻¹) has the usual density.
**Not needed as stated (round 7).** In the whitened coordinates of Lemma 1
the conditional law is a product of 1-D normals, so Theorem 1 uses only
Mathlib's 1-D normal density (`gaussianReal`, `gaussianPDFReal`) and
`StatFoundations.pi_gaussianReal_withDensity_of_ne`. The β-scale constant
`|det H|` cancels on normalization.

**G3. The gamma integral.** ∫₀^∞ τ^{κ−1} e^{−ρτ} dτ = Γ(κ) ρ^{−κ} for
κ, ρ > 0, and the change of variables τ = e^ψ. **Available:** Mathlib
(`Real.Gamma`, `gammaPDFReal`, change of variables for `exp`).

**G4. Calculus.** A function with nonpositive second derivative is
concave; a concave function lies below its tangents and above its chords.
**Available:** Mathlib (`ConcaveOn`, `concaveOn_of_deriv2_nonpos`).

---

## 3. Displays in Core 05 corrected (found while drafting; fixed in the vignette on 1 Jan 2027)

| Place | Problem | Fix |
|---|---|---|
| Lemma 2(1) | "V is increasing" holds only under Assumption A: V′ > a₀ + (n_w − r)/2, which can be ≤ 0 without it. | "V is concave …; under Assumption A it is also increasing." |
| Lemma 2(1) | V′(ψ) > a₀ + (n_w − r)/2 is false when r = 0 (then V′ ≡ a₀ + n_w/2). | ≥, or "strictly when r ≥ 1". Positivity under Assumption A is unaffected. |
| Lemma 2(3), (4) | S₊(τ) < ‖ẑ‖² and −½‖ẑ‖² < D are false when ẑ = 0 (all tⱼ = 0, prior mean at the least-squares fit): then S₊ ≡ 0. | Use ≤, or add "strictly unless ẑ = 0". |
| Proofs of Lemmas 4–6 | The proof items do not match the statement items: the statement has (1) shape, (2) conflict, (3) positivity; the proofs' (1) assembles the bound, (2) and (3) prove positivity, and the conflict bound is proved in the text before each lemma. | Renumber the proof items, or point to the text for item (2). |
| Lemma 4(1), Lemma 7 | ψⱼ* and the triangle height divide by V′(u) − V′(v), which is 0 when V is linear on the cell. | Say that the cell is then a single piece and the shape part of Δⱼ is 0. |

---

## 4. Dependencies

| Target | Uses |
|---|---|
| Lemma 2 | G4 |
| Lemmas 4–6, Propositions 3–4 | Lemma 2, Assumption A |
| Lemma 3 | G3 |
| Theorem 2, truncation | Propositions 3–4, Lemma 3, G1 |
| Lemma 7, Corollary 1 | Lemma 2, G4, Lemma 3 |
| N1 | Lemma 7, Corollary 1, Lemma 2 |
| Lemma 1 | linear algebra (`SimultaneousDiag`) |
| Propositions 1–2, Theorem 1 | Lemma 1, G2 |
