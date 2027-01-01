# Statlib: preliminary inventory

> **Note (31 Dec 2026).** Written before the library split. File names such as `Core27/TV.lean`, `Gaussian.lean`, `Lemma1.lean`, `Diagonal.lean`, `ErfN.lean` and `Chi.lean` are the old names; the general results are now in `StatFoundations/` (see `LIBRARY_SPLIT.md`).

Checked 31 Dec 2026 against `stat-lib/statlib` at commit `4a1ab5a`
(31 Dec 2026). Preliminary: built from module docstrings and theorem
signatures, not from compiling anything against our files.

## 1. What Statlib is

- A community library for mathematical statistics on top of Mathlib (Apache
  2.0), built with ICARM at CMU. It absorbed Degenne's `testing_lower_bounds`
  project. About 160 Lean files, ~34,000 lines.
- Toolchain `leanprover/lean4:v4.38.0-rc2`, the same as ours. Mathlib pin
  `3b556f8`, a little older than ours (`a202af4`); the module lists differ by
  about 57 entries. It has `multivariateGaussian`.
- Its stated workflow is design before code: open an issue, agree the design,
  then open a pull request.
- Areas: divergences (f-divergences, KL, Rényi, Hellinger, Jensen–Shannon,
  Chernoff, statistical information, mutual information, TV); hypothesis
  testing (binary, sequential, Wald, Fano, change of measure, sample
  complexity); e-values; contiguity; QMD; potential responses (causal); and
  a large `ForMathlib/` folder of general lemmas intended for Mathlib.

## 2. Against our TV results (`Core27/TV.lean`)

Statlib works with Mathlib's `tvDist` (values in [0, 2]) and obtains its
results by identifying TV as an f-divergence (`fDiv_tvDivFun`,
`f(x) = |1 − x|`) or as statistical information.

| Ours | Statlib | Notes |
|---|---|---|
| `tv_eq_half_tvDist` (Definition 2 = `tvDist / 2`) | `etvDist_eq_two_mul_iSup_sub` (`TotalVariation/Event.lean`): `etvDist μ ν = 2 · ⨆ E, (μ E − ν E)` for equal masses | Same fact in one-sided form; a short bridge to our `|·|` form |
| F1 (metric, values in [0, 1]) | Mathlib (`tvDist_triangle` etc.) | Already Mathlib for us too |
| G1 `tv_map_le` (data processing, maps) | `tvDist_map_le` | Direct replacement |
| G1 for **Markov kernels** (not written yet; Core 28-S02 needs it) | `tvDist_comp_le` (`κ ∘ₘ μ`) | Saves Core 28-S02 work |
| F3 `tv_map_equiv` (bijections) | Follows from `tvDist_map_le` twice; also `fDiv_comp_eq_of_comp_eq_id` (a kernel with a Markov left inverse) | Not stated for TV by name |
| F4 `tv_prod_right/left` (common factor) | `fDiv_prod_left`, `fDiv_prod_right`, and `fDiv_compProd_left` (`μ ⊗ₘ κ` vs `ν ⊗ₘ κ` for a **Markov kernel** κ), via `fDiv_tvDivFun` | The kernel form is Core 28-S02's G2 (common kernel) |
| F2 `scheffe` (set form, `{f > g}`) | Integral forms: `tvDist_eq_integral_abs_sub_rnDeriv` (`∫ |dμ/dζ − dν/dζ| dζ`), `tvDist_eq_add_sub_two_mul_integral_min`; variational form `tvDist_eq_iSup_integral_sub` | The ½∫|f − g| half of Core 27's F2, which we did not prove; the set form is not there |
| — | Bretagnolle–Huber (KL ≥ −log(1 − TV²)), Hellinger–TV bounds, Rényi-½ bounds | Not used by Core 27 |

Not found: Pinsker's inequality (Core 27 only cites it, Theorem 1, out of
scope), and KL between normals (Claim 1, also out of scope).

## 3. Against our other files

| Ours | Statlib | Notes |
|---|---|---|
| `pi_withDensity_ofReal` (`Diagonal.lean`, step 2.4) | `Measure.pi_withDensity` (`ForMathlib/.../RNDerivProd.lean`), ℝ≥0∞ densities, only a.e.-measurability needed | More general than ours; ours becomes a corollary |
| — | `lintegral_fintype_prod_eq_prod` (Tonelli for finite products) | The lemma I could not find in Mathlib |
| `Gaussian.lean`, `Lemma1.lean`, `Diagonal.lean` 2.1 (anything Gaussian) | **Nothing.** No Gaussian, normal, χ² or Φ files | Our Gaussian results would be new to Statlib |
| `ErfN.lean`, `Chi.lean` | Nothing | New |
| Layer 2 matrix algebra (Schur complement, rate matrix) | Nothing relevant | Mathlib's territory |
| Core 27 Layer 4 / Core 28-S02 (Markov chains, Gibbs kernels) | Kernels and compositions (`Kernel/Composition/*`), posterior kernels, but **no Markov chain convergence** | Our Gibbs-sampler results would be new |

## 4. What this means

1. **Depending on Statlib would save Core 28-S02 the most.** Data processing
   and common-kernel identities for Markov kernels (G1, G2) are there. For
   Core 27 it would replace data processing and F4 only.
2. **Our Gaussian and Gibbs-sampler work fills a gap Statlib doesn't
   cover:** affine images, whitening, convolutions, diagonal normals as
   products, TV between normals (Lemmas 1 and 2), the generalized error
   function, and geometric ergodicity of the two-block Gibbs sampler.
3. **Practical cost of depending on it:** one Mathlib for both. We would
   move our pin to Statlib's `3b556f8` (or wait until Statlib moves to ours
   or later). Our files would also switch from our `tv` to `tvDist / 2` in
   statements, or keep `tv` and use our bridge lemma.
4. **The library split you raised:** Statlib's organization is
   `Divergence/`, `Testing/`, … plus `ForMathlib/`. Our general results map
   naturally onto a `Distributions/Gaussian/` area there, or onto our own
   library structured the same way, so they can be offered to Statlib (and
   `ForMathlib/` pieces to Mathlib) later through their issue-first process.

## 5. Not yet checked

- Statlib's roadmap and to-do pages (the site was not reachable from here).
  Someone may already be planning Gaussian work.
- Whether Statlib's statements compile against our Mathlib pin, or how much
  breaks if we move to theirs.
- Their Zulip channel, for open design discussions on distributions.
