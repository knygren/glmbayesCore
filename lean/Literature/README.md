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
| `Literature.SaumardWellner2014.Theorem38` | Saumard and Wellner (2014), Theorem 3.8 (marginals of strongly log-concave densities) | Core 29 (E1): Lemma A.1, hence Lemmas A.2(iii), A.4, A.6, A.7(2), A.8, Theorem 3.1 | arXiv:1404.5886 (Core 29-S01, Appendix D.1) | assumed; to prove from Stat-Lean's Prékopa–Leindler |

Planned (Core 29, later rounds): Bobkov and Ledoux (2000), Proposition 4.2
(E2); Villani (2009), Theorem 4.1 and Corollary 5.22 (E3, E4); Ollivier
(2009), Proposition 29 (E5); Rockafellar (1970), Corollary 25.5.1 (E6);
Nesterov (2004), Theorem 2.1.5 (E7).
