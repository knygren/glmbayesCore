# Lean proofs for glmbayesCore vignettes

One folder per vignette, each with its own `ASSUMPTIONS.md` (statements,
assumptions and references) and `PLAN.md` (build order and files).

| Folder | Vignette | Status |
|---|---|---|
| `Core27/` | Core 27: TV bounds for Gaussian two-block Gibbs samplers (Nygren 2020) | M1–M2 done (Layers 1–2 proved); Layer 3 in progress |
| `Core28-S02/` | Core 28-S02: the two-block route and `m_convergence` | planned |

## Building

Needs elan (https://github.com/leanprover/elan). From this folder:

    lake exe cache get     # downloads prebuilt Mathlib (a few minutes, once)
    lake build

`#print axioms` checks are in `Core27.lean`; they should list only
`propext`, `Classical.choice` and `Quot.sound`.

This folder is excluded from the R package build (`^lean$` in
`.Rbuildignore`).

## Dependencies

- Mathlib, pinned in `lakefile.toml`.
- Statlib (pinned commit, with a one-line local patch; see `patches/README.md`). Used only by `Core27/StatlibBridge.lean`, which the main build does not import. Build it with `lake build Core27.StatlibBridge`. See `STATLIB_INVENTORY.md` for what Statlib offers.
