# Proposal: separating general results from Core 27

Assessment of `lean/Core27/` as of 31 Dec 2026 (16 files, about 2,600 lines).
**Status.** Phase 1 done (31 Dec 2026): the four files that were general in
their entirety moved whole:

| From | To |
|---|---|
| `Core27/TV.lean` (+ `tv` from `Defs.lean`) | `StatFoundations/Probability/TotalVariation/Basic.lean` |
| `Core27/StatlibBridge.lean` | `StatFoundations/Probability/TotalVariation/StatlibBridge.lean` |
| `Core27/Gaussian.lean` | `StatFoundations/Probability/Gaussian/Basic.lean` |
| `Core27/Diagonal.lean` | `StatFoundations/Probability/Gaussian/Diagonal.lean` |

Phase 2a (linear algebra) and 2b (special functions, χ law) done
31 Dec 2026; `Core27/ErfN.lean` and `Core27/Chi.lean` became the wrapper
files `Core27/Remark2.lean` and `Core27/Remark3.lean`. Phase 2c (Gaussian
TV) written 31 Dec 2026: new library files `Gaussian/OneDim.lean`,
`Convolution.lean`, `TVSameCovariance.lean`, `TVSpherical.lean` and
`Misc.lean`; `Core27/Lemma1.lean` and `Core27/Lemma2.lean` keep the erf
forms, the wrappers and the chain. Phase 2d written 31 Dec 2026: new
`LinearAlgebra/SimultaneousDiag.lean` (with the diagonal helpers and
`herm_diag`, kept there rather than in `Spectral.lean` because they use
`√`), `runMax` into `Misc.lean`; `Core27/Lemma2Eigen.lean` merged away
(`lemma2_eigen`, `lemma2_core` into `Lemma2.lean`; `theorem2_core` into
`Theorem2.lean`). Phase 2 splits the
mixed files. This file flags what is *not* specific to Core
27 and proposes where it would go.

**Test used.** A result is **Core 27** if its statement is one of Core 27's
numbered results (Remark, Claim, Lemma, Theorem, Corollary), uses Core 27's
own objects (the rate matrix `A`, the chain `Aᵢ`, `dTerm`, `covSeq`,
Definition 7), or exists only to assemble them. It is **general** if someone
working on an unrelated paper could use it as it stands.

## 1. File-by-file flags

Legend: **G** = general (move), **C** = Core 27 (stay), **G→C** = general
result with a Core 27 wrapper that stays.

| File | General (move) | Core 27 (stay) |
|---|---|---|
| `Defs.lean` | **G** `tv` (Definition 2 is the standard TV); **G** `erfIntegrand`, `erfDen`, `erfN` (Definition 1 is a generalized error function, the regularized incomplete gamma `P(n/2, x²)`); **G** `erfMax`, `erfConst` | **C** `dTerm`, `GeomErgodic` |
| `ErfN.lean` | **G** all of it except the Remark 2 names: `erfDen_eq`, `erfDen_pos`, `erfN_mono`, `erfIntegrand_le`, `erfConst_eq`, helpers `one_le_natCast`, `rpow_mul_exp_neg_le` | **G→C** `remark2`, `remark2_bound` (the Lipschitz bound is general; keep Core 27's names as wrappers) |
| `Envelope.lean` | **G** `frac_le_frac` (elementary) | **C** Remarks 4, 5, 17, 18 |
| `BlockInverse.lean` | **G** `remark12_schur`, `remark12_offdiag` are the block-inverse/Schur formulas | **G→C** Remark 12 names; **C** `T_two_forms` |
| `RateMatrix.lean` | **G** `schur_posDef` (Schur complement of a PD block matrix is PD), `inv_eq_of_whitening` | **C** `rate_posSemidef`, `one_sub_rate_posDef`, `rate_eigen_mem`, `rate_similar_T`, `rate_eigen_mem_of_posDef` |
| `VarianceAlgebra.lean` | **G** `pow_mulVec_eigen` | **C** `covSeq`, `covSeq_eq`, `claim3_ratio`, `remark11_eigen` |
| `Contraction.lean` | **G** `dot_mulVec_eigen`, `dot_eq_sum_eigen` (Parseval in an eigenbasis), `quad_conj`, `conj_pow` | **C** `claim2_contraction`, `claim2_mean` |
| `TV.lean` | **G** all of it (Definition 2 vs `tvDist`, F1–F4, data processing, Scheffé) | none |
| `Gaussian.lean` | **G** all of it (affine images, whitening, `Phi`, `Phi_neg`) | none |
| `Chi.lean` | **G** `chiDensity`, `ChiNormLaw` (the cited χ law, F7), `chi_const`, `chi_pointwise`, `chi_integral` | **G→C** `remark3` (general: ball probabilities of a normal; keep the Remark 3 name) |
| `Lemma1.lean` | **G** the 1-D normal facts (`Phi_zero`, `real_Iio_eq_Phi`, `gaussianPDF_lt_iff`, `gaussianPDFReal_neg`, `Phi_sub_Phi_neg`, `integral_gaussianPDFReal_symm`, `gaussianPDFReal_sqrt_two`, `two_Phi_sub_one`); `tv_gaussianReal_std`, `tv_gaussianReal_shift`; `multivariateGaussian_conv`; `tv_conv_left_le`; the rank-one normal and its helpers; `tv_map_linear_eq`; `whiten_norm_sq`; **`lemma1_std`, `lemma1_Phi`** (TV between normals with a common covariance, a classical result) | **G→C** `lemma1`, `lemma1_mahalanobis` (Core 27's erf₁ form) |
| `Diagonal.lean` | **G** all of it (diagonal normals as products, dropping common coordinates, `pi_withDensity_ofReal`) | none |
| `Lemma2.lean` | **G** `tv_telescope`, `prod_gaussianPDFReal`, `dens_le_iff`, `toEuclideanCLM_diagonal_const`, `pi_gaussian_ball`, `card_block`, **`tv_block`** (TV between `N(0, sI)` and `N(0, s'I)`, exact) | **C** `ChiNormLawAll` (wrapper), `chainVar`, `tv_chain_step`, `lemma2_diag`, `lemma2` |
| `Theorem2.lean` | none | **C** `theorem2` |
| `Lemma2Eigen.lean` | **G** diagonal helpers, `herm_diag`, `exists_whitening`, `exists_simultaneous_diag`, all `simul_*` lemmas, `submatrix_conj`, `submatrix_left_inv`, `runMax` and its lemmas | **C** `lemma2_eigen`, `lemma2_core`, `theorem2_core` |
| `StatlibBridge.lean` | **G** all of it (Statlib results transferred to `tv`) | none |

**Rough size.** About 1,500 of the 2,600 lines are general. Core 27 keeps
its numbered results, its own objects, and thin wrappers that restate
general results under Core 27's names.

**Two judgment calls.**

- `tv_block` is stated with `dTerm`, Core 27's name for the formula. In the
  library it would get its own name for the same erf expression, and
  Core 27 would show `dTerm` equals it.
- `lemma1_std` / `lemma1_Phi` *are* Lemma 1 in substance. I'd still move
  them (they're a textbook result); Core 27's `lemma1` stays as the
  erf-form wrapper.

## 2. Proposed folders

A second Lake library alongside `Core27`, with subfolders by subject (the
same subject-first layout Statlib and StatsMLlib use, so pieces could later
be offered to Statlib or Mathlib):

```
lean/
  StatFoundations/
    MeasureTheory/
      PiWithDensity.lean        -- pi_withDensity_ofReal
    Probability/
      TotalVariation/
        Basic.lean              -- tv, Definition 2 = tvDist/2, F1, Scheffé
        DataProcessing.lean     -- maps, bijections, products, convolution, telescoping
        StatlibBridge.lean      -- kernel results from Statlib
      Gaussian/
        Affine.lean             -- linear/affine images, whitening, Mahalanobis norm
        OneDim.lean             -- Φ, its symmetry, 1-D densities, 2Φ−1 = erf₁
        Convolution.lean        -- sums of normals, rank-one normals
        Diagonal.lean           -- diagonal normals as products, block TV
        TVSameCovariance.lean   -- lemma1_std / lemma1_Phi
        TVSpherical.lean        -- tv_block (spherical normals, exact)
        ChiLaw.lean             -- chiDensity, ChiNormLaw (cited), ball probabilities
    SpecialFunctions/
      ErfN.lean                 -- generalized error function, Remark 2's bound
    LinearAlgebra/
      Schur.lean                -- block inverse, Schur complement PD
      Spectral.lean             -- herm_diag, Parseval, eigen helpers
      SimultaneousDiag.lean     -- whitening, simultaneous diagonalization, simul_*
    Misc.lean                   -- one_le_natCast, frac_le_frac, runMax, card_block
  Core27/                       -- numbered results and wrappers only
  Core28S02/                    -- later; imports StatFoundations and Core27 as needed
```

**Name: `StatFoundations`** (chosen 31 Dec 2026; also the Lean namespace). Options that were considered:

1. **`Foundations`** (recommended). Neutral, says "not a paper",
   short. Namespace `Foundations.…` would be unusual in the wider Lean
   world, so a more specific name is better if you expect outside users.
2. **`GaussianTV`**. Describes the core contents (Gaussians and total
   variation), but the linear algebra and special functions don't fit the
   name.
3. **`StatFoundations`** (or `NygrenStat`). Specific enough to be
   unambiguous as a dependency for other people's projects; the first is
   neutral, the second ties it to you.

## 3. Rules for the split

- The library never imports `Core27`; `Core27` imports the library.
- Cited assumptions stay named hypotheses (`ChiNormLaw`, and later F6); the
  library may define them, but never as axioms.
- Core 27 keeps its theorem names, so `#print axioms` lines and the plan
  documents still line up; moved results are re-exported or wrapped.
- A good moment to adopt Lean's `module` system in the library files
  (faster rebuilds, explicit interfaces), since every file is being touched
  anyway.
- Do it in one round with one build, and check `#print axioms` for every
  Core 27 result afterwards.

## 4. Phase 2 plan: splitting the mixed files

Proposed 31 Dec 2026, after phase 1 built cleanly. Done in four sub-rounds,
one build each, in dependency order.

**Naming rule.** A lemma with a general name moves with its name. A lemma
with a paper name (`remark…`, `lemma…`) moves under a general name, and
Core 27 keeps the paper name as a one-line wrapper (`theorem remark2 … :=
StatFoundations.erfN_sub_le …`), so Core 27's statements, `#print axioms`
lines and plan documents stay as they are.

### 2a. Linear algebra (low risk; no Core 27 dependencies)

| From | Moves | New name | To | Stays in Core 27 |
|---|---|---|---|---|
| `BlockInverse.lean` | `remark12_schur`, `remark12_offdiag` | `blockInv_schur`, `blockInv_offdiag` | `LinearAlgebra/Schur.lean` | wrappers `remark12_schur`, `remark12_offdiag`; `T_two_forms` |
| `RateMatrix.lean` | `schur_posDef`, `inv_eq_of_whitening` | same | `LinearAlgebra/Schur.lean` | `rate_*` lemmas |
| `VarianceAlgebra.lean` | `pow_mulVec_eigen` | same | `LinearAlgebra/Spectral.lean` | `covSeq`, `covSeq_eq`, `claim3_ratio`, `remark11_eigen` |
| `Contraction.lean` | `dot_mulVec_eigen`, `dot_eq_sum_eigen`, `quad_conj`, `conj_pow` | same | `LinearAlgebra/Spectral.lean` | `claim2_contraction`, `claim2_mean` |

### 2b. Special functions and the χ law

| From | Moves | New name | To | Stays in Core 27 |
|---|---|---|---|---|
| `Defs.lean` | `erfIntegrand`, `erfDen`, `erfN`, `erfMax`, `erfConst` | same | `SpecialFunctions/ErfN.lean` | `dTerm`, `GeomErgodic` |
| `ErfN.lean` | everything | `remark2` → `erfN_sub_le`; `remark2_bound` → `erfN_le_mul` | `SpecialFunctions/ErfN.lean`; helpers `one_le_natCast`, `rpow_mul_exp_neg_le` with it | wrappers `remark2`, `remark2_bound` (file renamed `Core27/Remark2.lean`) |
| `Chi.lean` | `chiDensity`, `ChiNormLaw`, `chi_const`, `chi_pointwise`, `chi_integral`, `remark3` | `remark3` → `multivariateGaussian_ball` | `Probability/Gaussian/ChiLaw.lean` | wrapper `remark3` (file renamed `Core27/Remark3.lean`) |

`Envelope.lean` (Remarks 4, 5, 17, 18) stays whole; its helper
`frac_le_frac` is elementary and used only there.

### 2c. Gaussian total variation (Lemmas 1 and 2)

| From | Moves | New name | To |
|---|---|---|---|
| `Lemma1.lean` | `Phi_zero`, `real_Iio_eq_Phi`, `gaussianPDF_lt_iff`, `gaussianPDFReal_neg`, `Phi_sub_Phi_neg`, `integral_gaussianPDFReal_symm`, `gaussianPDFReal_sqrt_two`, `two_Phi_sub_one`, `tv_gaussianReal_std`, `tv_gaussianReal_shift` | same | `Probability/Gaussian/OneDim.lean` |
| `Lemma1.lean` | `multivariateGaussian_conv`, `toEuclideanCLM_vecMulVec_single`, `vecMulVec_single_mul`, `multivariateGaussian_rankOne` | same | `Probability/Gaussian/Convolution.lean` |
| `Lemma1.lean` | `tv_conv_left_le` | same | `Probability/TotalVariation/Basic.lean` |
| `Lemma1.lean` | `tv_map_linear_eq`, `whiten_norm_sq`, `lemma1_std`, `lemma1_Phi` | `lemma1_std` → `tv_gaussian_id_cov`; `lemma1_Phi` → `tv_gaussian_same_cov` | `Probability/Gaussian/TVSameCovariance.lean` |
| `Lemma2.lean` | `tv_telescope` | same | `Probability/TotalVariation/Basic.lean` |
| `Lemma2.lean` | `prod_gaussianPDFReal`, `dens_le_iff`, `toEuclideanCLM_diagonal_const`, `pi_gaussian_ball`, `tv_block` | `tv_block` → `tv_pi_gaussianReal`, stated with a library formula `sphericalTV m r` | `Probability/Gaussian/TVSpherical.lean` |
| `Lemma2.lean` | `ChiNormLawAll`, `card_block` | same | `ChiLaw.lean`; `Misc.lean` |

Stays in Core 27: `lemma1`, `lemma1_mahalanobis` (the erf₁ forms),
wrappers `lemma1_std`, `lemma1_Phi`, `tv_block` (with
`dTerm m r = sphericalTV m r`, by unfolding), and the chain:
`chainVar`, `chainVar_pos`, `tv_chain_step`, `lemma2_diag`, `lemma2`.

### 2d. Simultaneous diagonalization

| From | Moves | New name | To |
|---|---|---|---|
| `Lemma2Eigen.lean` | `diag_sqrt_mul_inv`, `diag_inv_sqrt_mul`, `diag_inv_mul`, `herm_diag` | same | `LinearAlgebra/Spectral.lean` |
| `Lemma2Eigen.lean` | `exists_whitening`, `exists_simultaneous_diag`, `simul_S2`, `simul_S1`, `simul_S2inv`, `simul_S1inv`, `simul_le_one`, `simul_charpoly`, `submatrix_conj`, `submatrix_left_inv`, `lemma2_eigen` | `lemma2_eigen` → `exists_sorted_simultaneous_diag` | `LinearAlgebra/SimultaneousDiag.lean` |
| `Lemma2Eigen.lean` | `runMax`, `runMax_mono`, `runMax_eq` | same | `Misc.lean` |

Stays in Core 27: wrapper `lemma2_eigen`, and `lemma2_core`,
`theorem2_core`. With the chain files, these could merge into a single
`Core27/Lemma2.lean` afterwards.

### After phase 2

Core 27 keeps: `Defs` (`dTerm`, `GeomErgodic`), `Remark2`, `Remark3`,
`Envelope`, `BlockInverse` (Remark 12 wrappers, `T_two_forms`),
`RateMatrix`, `VarianceAlgebra`, `Contraction`, `Lemma1` (erf forms),
`Lemma2` (chain), `Theorem2`, `Lemma2Eigen` (Core 27 statements). Roughly
900 lines, all numbered results or Core 27 objects.
