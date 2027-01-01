module

public import StatFoundations.Probability.TotalVariation.Basic
public import StatFoundations.Probability.Gaussian.Basic

/-!
# Diagonal normals: products, common coordinates, product densities

Moved from `Core27/Diagonal.lean` (31 Dec 2026); steps 2.1, 2.3 and 2.4
of Core 27's Lemma 2 plan (`TwoBlockGibbs/GaussianTarget/PLAN.md` §2b).

Tools for Lemma 2, which after whitening compares normals with **diagonal**
covariance. Diagonal normals are products of 1-D normals, so they have
densities even though Mathlib gives none for a general `N(μ, Σ)`.

* **2.1** `multivariateGaussian_diagonal`:
  `N(0, diag v) = toLp # (Π_j N(0, v_j))` for `v ≥ 0`, by characteristic
  functions. A zero variance gives a point mass, as Mathlib's `gaussianReal`
  already does. `multivariateGaussian_diagonal_mean`: the same with a mean.
* **2.3** `tv_pi_eq_subtype`: if two product laws agree on the coordinates
  outside `p`, their TV is the TV of the coordinates in `p` (F3 and F4).
  `tv_diagonal_block` combines this with 2.1.
* **2.4** `pi_withDensity_ofReal`: a product of laws with densities has the
  product density. `pi_gaussianReal_withDensity` specializes it to 1-D
  normals, and `pi_gaussianReal_withDensity_of_ne` to independent 1-D
  normals with their own means and variances.

Every result is proved; nothing is assumed.
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Set Matrix WithLp
open scoped RealInnerProductSpace ENNReal

namespace StatFoundations

/-! ### 2.1: diagonal normals are products -/

/-- **Diagonal normals are products.** For `v ≥ 0`,
`N(0, diag v) = toLp # (Π_j N(0, v_j))`. -/
theorem multivariateGaussian_diagonal {ι : Type*} [Fintype ι] [DecidableEq ι] {v : ι → ℝ}
    (hv : 0 ≤ v) :
    multivariateGaussian 0 (diagonal v)
      = (Measure.pi fun j => gaussianReal 0 (v j).toNNReal).map (toLp 2) := by
  have hcoe : ∀ j, ((v j).toNNReal : ℝ) = v j := fun j => Real.coe_toNNReal _ (hv j)
  have hq : ∀ t : EuclideanSpace ℝ ι, t ⬝ᵥ diagonal v *ᵥ t = ∑ j, v j * t j ^ 2 := by
    intro t
    simp only [mulVec_diagonal, dotProduct]
    exact Finset.sum_congr rfl fun j _ => by ring
  apply Measure.ext_of_charFun
  funext t
  rw [charFun_multivariateGaussian (PosSemidef.diagonal hv), charFun_pi, hq]
  simp_rw [charFun_gaussianReal, ← Complex.exp_sum]
  congr 1
  simp [hcoe, Finset.sum_div]

/-- **Diagonal normals with a mean are products.** For `v ≥ 0`,
`N(m, diag v) = toLp # (Π_j N(m_j, v_j))`. -/
theorem multivariateGaussian_diagonal_mean {ι : Type*} [Fintype ι] [DecidableEq ι] (m : ι → ℝ)
    {v : ι → ℝ} (hv : 0 ≤ v) :
    multivariateGaussian (toLp 2 m) (diagonal v)
      = (Measure.pi fun j => gaussianReal (m j) (v j).toNNReal).map (toLp 2) := by
  have hcoe : ∀ j, ((v j).toNNReal : ℝ) = v j := fun j => Real.coe_toNNReal _ (hv j)
  have hq : ∀ t : EuclideanSpace ℝ ι, t ⬝ᵥ diagonal v *ᵥ t = ∑ j, v j * t j ^ 2 := by
    intro t
    simp only [mulVec_diagonal, dotProduct]
    exact Finset.sum_congr rfl fun j _ => by ring
  have hi : ∀ t : EuclideanSpace ℝ ι, ⟪t, toLp 2 m⟫ = ∑ j, t j * m j := by
    intro t
    simp [PiLp.inner_apply, mul_comm]
  apply Measure.ext_of_charFun
  funext t
  rw [charFun_multivariateGaussian (PosSemidef.diagonal hv), charFun_pi, hq, hi]
  simp_rw [charFun_gaussianReal, ← Complex.exp_sum]
  congr 1
  push_cast [hcoe]
  rw [Finset.sum_mul, Finset.sum_div, ← Finset.sum_sub_distrib]

/-! ### 2.3: dropping the coordinates where two products agree -/

/-- **Common coordinates drop out.** If `μ i = ν i` for every `i` outside
`p`, then `TV(Π μ, Π ν) = TV(Π_{p} μ, Π_{p} ν)`. -/
theorem tv_pi_eq_subtype {ι : Type*} [Fintype ι] (μ ν : ι → Measure ℝ)
    [∀ i, IsProbabilityMeasure (μ i)] [∀ i, IsProbabilityMeasure (ν i)] (p : ι → Prop)
    [DecidablePred p] (h : ∀ i, ¬ p i → μ i = ν i) :
    tv (Measure.pi μ) (Measure.pi ν)
      = tv (Measure.pi fun i : Subtype p => μ i) (Measure.pi fun i : Subtype p => ν i) := by
  have hμ := (measurePreserving_piEquivPiSubtypeProd μ p).map_eq
  have hν := (measurePreserving_piEquivPiSubtypeProd ν p).map_eq
  have hc : (Measure.pi fun i : {i // ¬ p i} => μ i) = Measure.pi fun i : {i // ¬ p i} => ν i := by
    congr 1
    funext i
    exact h i i.2
  rw [← tv_map_equiv (Measure.pi μ) (Measure.pi ν)
      (MeasurableEquiv.piEquivPiSubtypeProd (fun _ => ℝ) p), hμ, hν, hc, tv_prod_right]

/-- `toLp` is a measurable bijection, so it leaves TV unchanged (F3). -/
lemma tv_map_toLp {ι : Type*} [Fintype ι] (P Q : Measure (ι → ℝ)) [IsProbabilityMeasure P]
    [IsProbabilityMeasure Q] :
    tv (P.map (toLp 2)) (Q.map (toLp 2)) = tv P Q := by
  have h := tv_map_equiv P Q (MeasurableEquiv.toLp 2 (ι → ℝ))
  rwa [MeasurableEquiv.coe_toLp] at h

/-- **2.1 + 2.3.** Two diagonal normals whose variances agree outside `p`
are as far apart as their `p`-blocks. -/
theorem tv_diagonal_block {ι : Type*} [Fintype ι] [DecidableEq ι] {v v' : ι → ℝ}
    (hv : 0 ≤ v) (hv' : 0 ≤ v') (p : ι → Prop) [DecidablePred p]
    (h : ∀ i, ¬ p i → v i = v' i) :
    tv (multivariateGaussian 0 (diagonal v)) (multivariateGaussian 0 (diagonal v'))
      = tv (Measure.pi fun i : Subtype p => gaussianReal 0 (v i).toNNReal)
          (Measure.pi fun i : Subtype p => gaussianReal 0 (v' i).toNNReal) := by
  rw [multivariateGaussian_diagonal hv, multivariateGaussian_diagonal hv', tv_map_toLp,
    tv_pi_eq_subtype _ _ p fun i hi => by rw [h i hi]]

/-! ### 2.4: densities of products -/

/-- **Products of laws with densities.** If each `f i ≥ 0` is integrable,
then `Π_i (f i · μ i) = (∏_i f i (x i)) · Π_i μ i`. -/
theorem pi_withDensity_ofReal {ι : Type*} [Fintype ι] (μ : ι → Measure ℝ)
    [∀ i, SigmaFinite (μ i)] (f : ι → ℝ → ℝ) (hf : ∀ i, Integrable (f i) (μ i))
    (hf0 : ∀ i x, 0 ≤ f i x)
    [∀ i, SigmaFinite ((μ i).withDensity fun x => ENNReal.ofReal (f i x))] :
    Measure.pi (fun i => (μ i).withDensity fun x => ENNReal.ofReal (f i x))
      = (Measure.pi μ).withDensity fun x => ENNReal.ofReal (∏ i, f i (x i)) := by
  refine Measure.pi_eq fun s hs => ?_
  have hint : Integrable (fun x : ι → ℝ => ∏ i, f i (x i)) (Measure.pi μ) :=
    Integrable.fintype_prod hf
  rw [withDensity_apply _ (MeasurableSet.univ_pi hs),
    ← ofReal_integral_eq_lintegral_ofReal hint.integrableOn
      (ae_of_all _ fun x => Finset.prod_nonneg fun i _ => hf0 i (x i)),
    Measure.restrict_pi_pi, integral_fintype_prod_eq_prod,
    ENNReal.ofReal_prod_of_nonneg fun i _ => integral_nonneg fun x => hf0 i x]
  refine Finset.prod_congr rfl fun i _ => ?_
  rw [withDensity_apply _ (hs i),
    ofReal_integral_eq_lintegral_ofReal (hf i).integrableOn (ae_of_all _ (hf0 i))]

/-- **Products of 1-D normals have the product density.** For `v ≠ 0`,
`Π_J N(0, v) = (∏_j φ_v(x_j)) · Lebesgue`. -/
theorem pi_gaussianReal_withDensity {J : Type*} [Fintype J] {v : NNReal} (hv : v ≠ 0) :
    Measure.pi (fun _ : J => gaussianReal 0 v)
      = (Measure.pi fun _ : J => (volume : Measure ℝ)).withDensity
          fun x => ENNReal.ofReal (∏ j, gaussianPDFReal 0 v (x j)) := by
  have he : gaussianReal 0 v = volume.withDensity fun x => ENNReal.ofReal (gaussianPDFReal 0 v x) :=
    gaussianReal_of_var_ne_zero 0 hv
  have : ∀ _ : J, SigmaFinite
      ((volume : Measure ℝ).withDensity fun x => ENNReal.ofReal (gaussianPDFReal 0 v x)) :=
    fun _ => by rw [← he]; infer_instance
  rw [show (fun _ : J => gaussianReal 0 v)
      = fun _ : J => (volume : Measure ℝ).withDensity
          fun x => ENNReal.ofReal (gaussianPDFReal 0 v x) from funext fun _ => he]
  exact pi_withDensity_ofReal _ _ (fun _ => integrable_gaussianPDFReal 0 v)
    (fun _ x => gaussianPDFReal_nonneg 0 v x)

/-- **Independent 1-D normals have the product density.** For variances
`v j ≠ 0`, `Π_j N(m j, v j) = (∏_j φ(x_j; m j, v j)) · Lebesgue`. -/
theorem pi_gaussianReal_withDensity_of_ne {J : Type*} [Fintype J] (m : J → ℝ) (v : J → NNReal)
    (hv : ∀ j, v j ≠ 0) :
    Measure.pi (fun j => gaussianReal (m j) (v j))
      = (Measure.pi fun _ : J => (volume : Measure ℝ)).withDensity
          fun x => ENNReal.ofReal (∏ j, gaussianPDFReal (m j) (v j) (x j)) := by
  have he : ∀ j, gaussianReal (m j) (v j)
      = volume.withDensity fun x => ENNReal.ofReal (gaussianPDFReal (m j) (v j) x) :=
    fun j => gaussianReal_of_var_ne_zero (m j) (hv j)
  have : ∀ j, SigmaFinite
      ((volume : Measure ℝ).withDensity fun x => ENNReal.ofReal (gaussianPDFReal (m j) (v j) x)) :=
    fun j => by rw [← he j]; infer_instance
  rw [show (fun j => gaussianReal (m j) (v j))
      = fun j => (volume : Measure ℝ).withDensity
          fun x => ENNReal.ofReal (gaussianPDFReal (m j) (v j) x) from funext he]
  exact pi_withDensity_ofReal _ _ (fun j => integrable_gaussianPDFReal (m j) (v j))
    (fun j x => gaussianPDFReal_nonneg (m j) (v j) x)

end StatFoundations
