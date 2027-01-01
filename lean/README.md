# Lean proofs for glmbayesCore vignettes

Two kinds of library:

- **`StatFoundations/`**: general results in probability, statistics and
  linear algebra, independent of any paper, so that other work (ours or
  other people's) can use them.
- **One folder per vignette** (`Core27/`, later `Core28-S02/`): the
  vignette's numbered results, each folder with its own `ASSUMPTIONS.md`
  (statements, assumptions and references) and `PLAN.md` (build order and
  files). A vignette folder imports `StatFoundations`, never the reverse.

| Folder | Vignette | Status |
|---|---|---|
| `Core27/` | Core 27: TV bounds for Gaussian two-block Gibbs samplers (Nygren 2020) | All layers done (Remarks 2–5, 7, 8, 11–13, 17, 18; Lemmas 1, 2; Theorems 2, 3; Corollary 1), with no cited assumption (F7 proved from Stat-Lean's χ² law; F6's kernel part proved). geometric ergodicity (Definition 7) proved. Complete |
| `Core28-S02/` | Core 28-S02: the two-block route and `m_convergence` | planned |

## Building

Needs elan (https://github.com/leanprover/elan). From this folder:

    lake exe cache get     # downloads prebuilt Mathlib (a few minutes, once)
    lake build

All our files use the Lean module system (`module`, `public import`,
`@[expose] public section`), following Mathlib. The one exception is the root file `Core27.lean`,
which holds the `#print axioms` checks and stays a non-module so that they run
directly (see its header).

`#print axioms` checks are in `Core27.lean`; they should list only
`propext`, `Classical.choice` and `Quot.sound`.

This folder is excluded from the R package build (`^lean$` in
`.Rbuildignore`).

## Dependencies

- Mathlib, pinned in `lakefile.toml`.
- Stat-Lean (https://github.com/StatLean/Stat-Lean, pinned commit; its three χ² files are patched to the module system, see `patches/README.md`). Used by `StatFoundations/Probability/Gaussian/ChiLawProof.lean` for the χ² law (F7); part of the main build.
- Statlib (pinned commit, with a one-line local patch; see `patches/README.md`). Used only by `StatFoundations/Probability/TotalVariation/StatlibBridge.lean`, which the main build does not import. Build it with `lake build StatFoundations.Probability.TotalVariation.StatlibBridge`. See `STATLIB_INVENTORY.md` for what Statlib offers.

## Libraries

**`StatFoundations/`** (see `LIBRARY_SPLIT.md` for what belongs here; 16 files):

| File | Contents |
|---|---|
| `SpecialFunctions/ErfN.lean` | the generalized error function erfₙ, its Γ form, Lipschitz bounds |
| `LinearAlgebra/Schur.lean` | block inverses, Schur complements |
| `LinearAlgebra/Spectral.lean` | eigenvector and conjugation facts |
| `LinearAlgebra/SimultaneousDiag.lean` | spectral theorem; sorted eigenbasis; sorted simultaneous diagonalization of two PD matrices |
| `Probability/TotalVariation/Basic.lean` | TV distance, metric properties, data processing, Scheffé, telescoping |
| `Probability/TotalVariation/StatlibBridge.lean` | Statlib's TV results for our `tv` (built separately) |
| `Probability/Gaussian/Basic.lean` | affine images and whitening of normals; Φ |
| `Probability/Gaussian/Convolution.lean` | sums of independent normals; the rank-one normal |
| `Probability/Gaussian/LinearKernel.lean` | affine-Gaussian kernels x ↦ N(c + Ax, R), square and rectangular, and the law they give from a normal start |
| `Probability/Gaussian/Diagonal.lean` | diagonal normals as products, product densities |
| `Probability/Gaussian/ChiLaw.lean` | the χ law as a property, and ball probabilities from it |
| `Probability/Gaussian/ChiLawProof.lean` | the χ law proved (from Stat-Lean's χ² law); ball probabilities unconditionally |
| `Probability/Gaussian/OneDim.lean` | TV between 1-D normals; 2Φ(a) − 1 = erf₁(a/√2) |
| `Probability/Gaussian/TVSameCovariance.lean` | TV between normals with a common covariance, 2Φ(δ/2) − 1 |
| `Probability/Gaussian/TVSpherical.lean` | exact TV between centred spherical normals |
| `Misc.lean` | small combinatorial lemmas |

**`Core27/`**: Core 27's numbered results and objects, under Core 27's
names. `Core27/INDEX.md` maps each numbered item of Core 27 to its Lean
declaration; `Core27/PLAN.md` §1 lists the files. Core 27 itself links
back from its section "Formal verification".

## Working with Statlib and Stat-Lean

See `UPSTREAM.md`: small patches to either library are applied locally and
recorded as candidate issues; results neither library has are proved here
first and recorded as candidate contributions.
