# Lean proofs for glmbayesCore vignettes

The proofs are organized by kind of result, not by vignette number:

- **`StatFoundations/`**: general results in probability, statistics and
  linear algebra, independent of any sampler or paper, so that other work
  (ours or other people's) can use them.
- **`AcceptReject/`**: exact iid (accept–reject) samplers, one folder per
  model.
- **`TwoBlockGibbs/`**: convergence of two-block Gibbs samplers, one folder
  per target or model.
- **`Literature/`**: results from the literature that our proofs use but
  that are not yet proved in Lean, each a named `Prop` in its source's
  numbering, taken as an explicit hypothesis where used (never an `axiom`).
  See `Literature/README.md`.
- **`Checks/`**: the `#print axioms` checks, one file per result folder.

Each result folder has its own `ASSUMPTIONS.md` (statements, assumptions and
references), `PLAN.md` (build order and files) and, when complete,
`INDEX.md` (vignette item → Lean name). `INDEX.md` in this folder maps
vignettes to folders. Dependencies run one way:
`StatFoundations` ← `Literature` ← `AcceptReject` ← `TwoBlockGibbs` (a Gibbs result may
use an accept–reject result for an exact block draw; never the reverse).
Machinery shared by two folders of one family goes in that family's
`Core/` folder; once it no longer depends on the sampler, it moves to
`StatFoundations`.

| Folder | Vignette | Status |
|---|---|---|
| `AcceptReject/IndepNormalGamma/` | Core 05: accept–reject for Gaussian regression with independent normal–gamma priors | Complete: Lemmas 1–7, Propositions 1–4, Corollary 1, Theorems 1 (on the β scale) and 2; G1′ cited |
| `TwoBlockGibbs/GaussianTarget/` | Core 27: TV bounds for Gaussian two-block Gibbs samplers (Nygren 2020) | Complete: Remarks 2–5, 7, 8, 11–13, 17, 18; Lemmas 1, 2; Theorems 2, 3; Corollary 1; geometric ergodicity; no cited assumption |
| `AcceptReject/LogConcaveGLM/` | Core 03: likelihood-subgradient densities (Nygren and Nygren 2006) | planned |
| `AcceptReject/GammaDispersion/` | Core 04: accept–reject for the dispersion in Gamma regression | planned |
| `TwoBlockGibbs/LogConcaveGroups/` | Core 29: two-block Gibbs with log-concave group likelihoods (ridge model, run length, distance to the true posterior) | in progress (round 1a: definitions; E1 stated in `Literature/`) |
| `Core28S02/` | Core 28-S02: the two-block route and `m_convergence` | plan only, parked |

## Building

Needs elan (https://github.com/leanprover/elan). From this folder:

    lake exe cache get     # downloads prebuilt Mathlib (a few minutes, once)
    lake build

One result at a time: `lake build AcceptReject.IndepNormalGamma`,
`lake build TwoBlockGibbs.GaussianTarget`; with its checks:
`lake build Checks.IndepNormalGamma`, `lake build Checks.GaussianTarget`.

All our files use the Lean module system (`module`, `public import`,
`@[expose] public section`), following Mathlib. The exceptions are the files
in `Checks/`, which hold the `#print axioms` checks and stay non-modules so
that the checks run directly (see the header of `Checks/GaussianTarget.lean`).
Every check should list only `propext`, `Classical.choice` and `Quot.sound`.

This folder is excluded from the R package build (`^lean$` in
`.Rbuildignore`).

## Dependencies

- Mathlib, pinned in `lakefile.toml`.
- Stat-Lean (https://github.com/StatLean/Stat-Lean, pinned commit; its three χ² files are patched to the module system, see `patches/README.md`). Used by `StatFoundations/Probability/Gaussian/ChiLawProof.lean` for the χ² law (F7); part of the main build.
- Statlib (pinned commit, with a one-line local patch; see `patches/README.md`). Used only by `StatFoundations/Probability/TotalVariation/StatlibBridge.lean`, which the main build does not import. Build it with `lake build StatFoundations.Probability.TotalVariation.StatlibBridge`. See `STATLIB_INVENTORY.md` for what Statlib offers.

## Libraries

**`StatFoundations/`** (see `LIBRARY_SPLIT.md` for what belongs here):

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
| `Analysis/Concave.lean` | a concave function lies below its tangent lines |
| `MeasureTheory/Map.lean` | moving a density through a change of variables |
| `Misc.lean` | small combinatorial lemmas |

**`TwoBlockGibbs/GaussianTarget/`** (Core 27) and
**`AcceptReject/IndepNormalGamma/`** (Core 05): each vignette's numbered
results and objects, under the vignette's names. `TwoBlockGibbs/GaussianTarget/INDEX.md`
maps each numbered item of Core 27 to its Lean declaration; Core 27 links
back from its section "Formal verification".

**Folder names (1 Jan 2027).** Until 1 Jan 2027 the result folders were
named after their vignettes: `Core27/` is now `TwoBlockGibbs/GaussianTarget/`
and `Core05/` is now `AcceptReject/IndepNormalGamma/`, with namespaces
renamed to match. Older notes (`LIBRARY_SPLIT.md`, `STATLIB_INVENTORY.md`,
the "moved from" lines in `StatFoundations`) keep the old names.

## Working with Statlib and Stat-Lean

See `UPSTREAM.md`: small patches to either library are applied locally and
recorded as candidate issues; results neither library has are proved here
first and recorded as candidate contributions.
