# Literature: cited results

Results from the literature that our proofs use but that are not (yet)
proved in Lean. Each is a named `Prop` in its source's numbering, with the
source's hypotheses, in one file per source. Results that use one take it
as an explicit hypothesis; nothing is an `axiom`. When a result is proved,
the proof goes to `StatFoundations` (or the library where it belongs), a
theorem proving the `Prop` is added next to its statement, and the status
below changes to *proved*.

`Literature` imports only Mathlib and `StatFoundations` (for shared
definitions). Result libraries import `Literature`, never the reverse.

| Lean name | Source | Used in | Checked against | Status |
|---|---|---|---|---|
| `Literature.SaumardWellner2014.Theorem38` | Saumard and Wellner (2014), Theorem 3.8 (marginals of strongly log-concave densities) | Core 29 (E1): Lemma A.1, hence Lemmas A.2(iii), A.4, A.6, A.7(2), A.8, Theorem 3.1 | arXiv:1404.5886 (Core 29-S01, Appendix D.1) | **proved** (`theorem38`, from Stat-Lean's Prékopa–Leindler; `StatFoundations/Analysis/SLCMarginal.lean`) |
| `Literature.BobkovLedoux2000.Proposition42` | Bobkov and Ledoux (2000), Proposition 4.2 (transportation inequality) | Core 29 (E2): Lemma A.4(ii), Theorem 3.1(1) for general `Aᵢ` | Core 29-S01, Appendix D | assumed |
| `Literature.Villani2009.Theorem41`, `Corollary522` | Villani (2009), Theorem 4.1 and Corollary 5.22 (optimal couplings; measurable selection) | Core 29 (E3, E4): Lemma A.4(iii), Theorem 3.1(1) | Core 29-S01, Appendix D | **proved**: Theorem 4.1 (`theorem41`; `StatFoundations/Probability/OptimalCoupling.lean`) and Corollary 5.22 (`corollary522`; `StatFoundations/Probability/OptimalCouplingSelection.lean`) |
| `Literature.Ollivier2009.Proposition29` | Ollivier (2009), Proposition 29 (spectral radius from coarse Ricci curvature), on `(ℝⁿ, ‖·‖_K)` and in operator-norm form for reversible walks | Core 29 (E5): Lemma A.10, Theorem 3.1(3) | arXiv:math/0701886v4 (Core 29-S01, Lemma A.10) | assumed |

Not needed: Rockafellar (1970), Corollary 25.5.1 (E6) and Nesterov (2004),
Theorem 2.1.5 (E7). Lemma 2.8 is proved without them
(`StatFoundations/Analysis/ConvexSmooth.lean`): the Lipschitz gradient comes
from the sandwich inequality at every point, which gives cocoercivity
directly.

Assumption TD (Core 29, Proposition F.3(b)) is a model assumption, not a cited
result, so it has no entry here. It is passed to `propositionF3b` and the
`CorollaryTD.lean` results as two explicit hypotheses on the Hessian `H` of
`ℓᵢ`: the third-derivative bound `|hᵀ(H(y+h) − H(y))v| ≤ Lᵢ‖h‖²‖v‖_A` and a
Lipschitz Hessian (constant `L_H`, which does not enter any bound). Both
follow from `ℓᵢ ∈ C³` with a bounded third derivative.
