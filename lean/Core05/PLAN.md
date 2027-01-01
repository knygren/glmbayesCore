# Core 05: Lean build plan

Which Lean file holds each target of `ASSUMPTIONS.md`, and in which
order. Status (1 Jan 2027): rounds 1–6 built with only the standard axioms;
round 7 written.

## Files

```
lean/Core05/
  ASSUMPTIONS.md, PLAN.md
  Defs.lean            the scalars (λⱼ, tⱼ, R₀, a₀, b₀, n_w); V, S₊, D, ℓ; the grid and its pieces
  Components.lean      Lemma 2
  Segments.lean        Lemmas 4–6
  Envelope.lean        Propositions 3–4: ℓ ≤ U on any grid
  GammaPieces.lean     Lemma 3 (1)–(2); Z_U < ∞
  Exactness.lean       Theorem 2, with truncation (G1 from Stat-Lean)
  Tightness.lean       Lemma 7, Corollary 1, N1
  Model.lean           Proposition 1, Lemma 1, Proposition 2
  Composition.lean     Theorem 1 (G2)
lean/Core05.lean       root (not a module): imports, #print axioms
```

General lemmas (tangent/chord bounds for concave functions, truncated
gamma masses, simultaneous diagonalization with a PSD matrix) go to
`StatFoundations`.

## Order

| Round | Targets | Needs | Risk |
|---|---|---|---|
| 1 | Defs; Lemma 2 | Mathlib calculus | medium (derivatives of sums) |
| 2 | Lemmas 4–6; Propositions 3–4 | Lemma 2 | low: inequalities |
| 3 | Lemma 7; N1 (pointwise part) | Lemma 2 | low to medium |
| 4 | Lemma 3; Z_U < ∞; Corollary 1 | gamma integrals (Mathlib) | medium |
| 5 | Theorem 2, truncation | Stat-Lean rejection sampling (2 files to patch) | medium |
| 6 | Lemma 1, Propositions 1–2 | `SimultaneousDiag` extended to PSD | medium |
| 7 | Theorem 1 | 1-D normal densities in whitened coordinates (no Stat-Lean) | medium |

Rounds 1–3 are pure real analysis and carry the paper's new content:
the envelope is valid on every grid, and its loss is of second order.
