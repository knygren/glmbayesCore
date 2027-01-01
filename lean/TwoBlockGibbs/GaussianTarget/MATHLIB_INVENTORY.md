# Core 27: Mathlib inventory (Stage 2) and the Layer 3 representation

> **Note (31 Dec 2026).** Written before the library split. File names such as `TV.lean`, `Gaussian.lean` and `Chi.lean` are the old Core 27 names; their contents are now in `StatFoundations/` (see `../LIBRARY_SPLIT.md`).

Checked against Mathlib `a202af4c` (the pinned commit), 31 Dec 2026, by
reading the source files named below.

## 1. What Mathlib has

**Total variation** (`MeasureTheory/Measure/TotalVariation/{Defs,Basic}.lean`)

- `tvDist μ ν`: the total variation **of μ − ν**, with values in
  **[0, 2]** for probability measures. Core 27's Definition 2
  (sup over sets of |P(A) − Q(A)|) is **half** of this.
- `tvDist_comm`, `tvDist_triangle`, `tvDist_self` and `tvDist_eq_zero_iff`:
  it is a metric.
- `IsHahnDecomposition.tvDist_eq`: if s is a Hahn set for (μ, ν), then
  `tvDist μ ν = ν(s) − μ(s) + μ(sᶜ) − ν(sᶜ)`. Together with
  `exists_isHahnDecomposition` (`Decomposition/Hahn.lean`), this is Scheffé's
  identity in all but name.
- `tvDist_eq_integral_abs_rnDeriv_of_ac` and
  `tvDist_withDensity_self_eq_integral`: the density formula
  ∫ |1 − dμ/dν| dν.
- `tvDist_eq_iSup_finPartition_abs`: TV as a supremum over finite
  measurable partitions.
- **Not present:** data processing (TV under a map or kernel), or TV of
  products with a common factor.

**Normal laws** (`Probability/Distributions/Gaussian/{Real,Multivariate,Basic}.lean`)

- `gaussianReal μ v`: the 1-D normal, with density `gaussianPDF`, and maps
  by affine functions (`gaussianReal_map_add_const`,
  `gaussianReal_map_const_mul`, `gaussianReal_map_neg`, …).
- `stdGaussian E`: defined as the image of a product of 1-D standard normals
  in an orthonormal basis. Related results:
  - `map_pi_eq_stdGaussian`: product structure on `EuclideanSpace ℝ ι`;
  - `stdGaussian_map`: invariance under linear isometries (rotations).
- `multivariateGaussian μ S` on `EuclideanSpace ℝ ι`: **defined as the image
  of `stdGaussian` under x ↦ μ + √S·x** (√S by the continuous functional
  calculus), for S ⪰ 0; otherwise it is the point mass at μ. Related
  results:
  - mean, covariance, `charFun_multivariateGaussian`;
  - `measurePreserving_inner_multivariateGaussian`: the law of ⟨t, x⟩ is a
    1-D normal;
  - coordinate marginals.
- `IsGaussian` (Banach-space Gaussian measures), and characteristic-function
  uniqueness, `Measure.ext_of_charFun`.
- **Not present:**
  - a Lebesgue density for multivariate normals;
  - conditional distributions of a joint normal;
  - laws of linear-Gaussian kernel compositions.

**Other**

- `gammaMeasure` (`Probability/Distributions/Gamma.lean`). There is **no χ²**
  file, and no result that ‖Z‖² is χ².
- Radial functions (`Analysis/Normed/Group/RadialFunction.lean`) and polar
  coordinates in ℝ² only.
- The spectral theorem for Hermitian matrices, already used in Layer 2.

## 2. Status of each assumption (`ASSUMPTIONS.md` §3)

| | Assumption | Status |
|---|---|---|
| F1 | TV is a metric (triangle inequality) | **In Mathlib** (`tvDist_triangle`), up to the factor ½ |
| F2 | Scheffé | **Bridge, short**: show {f > g} is a Hahn set for f·λ and g·λ, then use `IsHahnDecomposition.tvDist_eq` |
| F3 | TV invariant under measurable bijections | **Missing, provable**, from the partition formula; medium |
| F4 | TV of products with a common factor (needed again, see §3) | **Missing, provable**, from the Hahn formula with s ×ˢ univ; medium |
| F5 | Affine images, rotations, products, marginals of normals | **Mostly in Mathlib.** Affine images of `multivariateGaussian` follow from `charFun_multivariateGaussian` and `Measure.ext_of_charFun`; short to medium |
| F6 | Gaussian conditionals; linear-Gaussian kernels | **Missing.** Stays a cited assumption for Layer 4 for now |
| F7 | ‖Z‖² ~ χ²ₘ | **Missing.** Stays a cited assumption (Gamma exists, χ² does not) |
| F8 | Spectral theorem | **In Mathlib** (used) |
| F9 | 1-D normal CDF facts | **In Mathlib, essentially** (`gaussianReal`, `gaussianPDF`, `gaussianReal_map_neg`); short bridge |

## 3. Proposed representation for Layer 3

1. **N(μ, Σ) is Mathlib's `multivariateGaussian μ Σ`** on
   `EuclideanSpace ℝ ι`, which is the "image of the standard normal"
   option.
   - Since that is Mathlib's own definition, most of F5 comes free, and our
     statements use Mathlib's vocabulary. Anything Mathlib adds later (a
     density, or conditioning) then applies directly.
   - The lemmas assume Σ ≻ 0. Mathlib accepts Σ ⪰ 0, and gives a point mass
     otherwise.
2. **TV is Mathlib's `tvDist`, halved.**
   - Core 27's distance is `tvDist μ ν / 2`. `Defs.lean` keeps
     Definition 2 (sup over sets) and gains a proved lemma that it equals
     `tvDist / 2` for probability measures, via the Hahn set.
   - All of Layer 3 is then stated in Core 27's [0, 1] convention.
3. **Densities appear only after reduction to products of 1-D normals.**
   - **Lemma 1:** whiten and rotate the multivariate problem (F3, F5) so the
     mean difference lies along e₁. Then drop the common factor (F4), and
     use Scheffé (F2) on `gaussianReal` with `gaussianPDF`.
   - **Lemma 2:** reduce the same way to product measures. Mᵢ₋₁ and Mᵢ
     differ only in the last m coordinates, so Scheffé applies to the
     spherical m-dimensional block, and F7 gives the χ² probabilities.
   - No Lebesgue density for a general Σ is ever needed.
4. **Assumptions that stay cited for now:**
   - F7 (χ²), in Lemma 2 and Remark 3;
   - F6 (Gaussian kernels), in Layer 4.

   Everything else gets proved: F2–F5 and F9 as short-to-medium bridge
   lemmas.

## 4. Order for Layer 3 under this proposal

1. `TV.lean`:
   - the lemma that Definition 2 equals `tvDist / 2`;
   - F2 (Scheffé via the Hahn set);
   - F3 (bijections);
   - F4 (common factor).
2. `Gaussian.lean`:
   - affine images of `multivariateGaussian` (from characteristic
     functions);
   - whitening to `stdGaussian`;
   - the F9 bridge.
3. `Lemma1.lean`. This is milestone M3.
4. `Chi.lean`: Remark 3 from F7.
5. `Lemma2.lean`, then `Theorem2.lean`. This is milestone M4.
