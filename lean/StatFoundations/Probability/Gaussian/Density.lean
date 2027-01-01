module

public import StatFoundations.Probability.Gaussian.Diagonal
public import StatFoundations.LinearAlgebra.SimultaneousDiag
public import StatFoundations.LinearAlgebra.Loewner
public import StatFoundations.MeasureTheory.Marginal

/-!
# The density of a nondegenerate normal

**`withDensity_gaussQuad`.** For `P ≻ 0` there is `c ∈ (0, ∞)` with
`e^{-½(y-m)ᵀP(y-m)} dy = c · (m + N(0, P⁻¹))` on `ℝ^ι`, for every `m`.
Mathlib defines `multivariateGaussian` without a density. Stat-Lean has the
same fact on `EuclideanSpace` (`multivariateGaussian_eq_smul_withDensity`), but
its import chain (`ForMathlib/Contiguity.lean`) does not build against the
current Mathlib, so it is proved here: whiten (`N(0, P⁻¹) = V # N(0, I)`,
`V Vᵀ = P⁻¹`), the product density of `N(0, I)`, the linear change of
variables, and `(Wy)ᵀ(Wy) = yᵀPy` with `W = V⁻¹`.

Nothing is assumed.
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Set Matrix WithLp
open scoped ENNReal

namespace StatFoundations

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- `e^{-½ yᵀPy}` dy is a positive finite multiple of `N(0, P⁻¹)`. -/
theorem withDensity_gaussQuad_zero {P : Matrix ι ι ℝ} (hP : P.PosDef) :
    ∃ c : ℝ≥0∞, c ≠ 0 ∧ c ≠ ⊤ ∧
      volume.withDensity (fun y : ι → ℝ => ENNReal.ofReal (Real.exp (-(1 / 2) * (y ⬝ᵥ (P *ᵥ y)))))
        = c • (multivariateGaussian 0 P⁻¹).map ofLp := by
  set S := P⁻¹ with hSdef
  have hS : S.PosDef := hP.inv
  obtain ⟨W, V, hVW, hW⟩ := exists_whitening hS
  have hWV : W * V = 1 := mul_eq_one_comm.1 hVW
  have hVdet : IsUnit V.det := isUnit_det_of_right_inverse hVW
  have hVinv : V⁻¹ = W := Matrix.inv_eq_left_inv hWV
  -- `S = V Vᵀ` and `P = WᵀW`
  have hSV : S = V * Vᴴ := by
    calc S = (V * W) * S * (V * W)ᴴ := by
          rw [hVW, conjTranspose_one, Matrix.one_mul, Matrix.mul_one]
      _ = V * (W * S * Wᴴ) * Vᴴ := by
          rw [conjTranspose_mul]
          simp only [Matrix.mul_assoc]
      _ = V * Vᴴ := by rw [hW, Matrix.mul_one]
  have hPW : P = Wᵀ * W := by
    have hPdet : IsUnit P.det := (Matrix.isUnit_iff_isUnit_det _).1 hP.isUnit
    have h1 : (Wᵀ * W) * S = 1 := by
      rw [hSV, conjTranspose_eq_transpose_of_trivial]
      calc Wᵀ * W * (V * Vᵀ) = Wᵀ * (W * V) * Vᵀ := by simp only [Matrix.mul_assoc]
        _ = 1 := by rw [hWV, Matrix.mul_one, ← transpose_mul, hVW, transpose_one]
    have h2 := Matrix.inv_eq_left_inv h1
    rw [hSdef, Matrix.nonsing_inv_nonsing_inv _ hPdet] at h2
    exact h2
  -- `N(0, S) = V # N(0, I)`, on `ℝ^ι`
  have hN : (multivariateGaussian 0 S).map ofLp
      = (Measure.pi fun _ : ι => gaussianReal 0 1).map fun x => V *ᵥ x := by
    have h1 := multivariateGaussian_map_linear (0 : EuclideanSpace ℝ ι) PosSemidef.one V
    rw [map_zero, Matrix.mul_one, ← hSV] at h1
    have h0 : multivariateGaussian (0 : EuclideanSpace ℝ ι) 1
        = (Measure.pi fun _ : ι => gaussianReal 0 1).map (toLp 2) := by
      have h := multivariateGaussian_diagonal (ι := ι) (v := fun _ => (1 : ℝ))
        (fun _ => zero_le_one)
      simpa using h
    rw [← h1, h0, Measure.map_map (toEuclideanCLM (𝕜 := ℝ) V).measurable
      (WithLp.measurable_toLp 2 _), Measure.map_map (WithLp.measurable_ofLp 2 _)
      ((toEuclideanCLM (𝕜 := ℝ) V).measurable.comp (WithLp.measurable_toLp 2 _))]
    congr 1
  -- the product density, moved by `V`
  have hpdf : Measure.pi (fun _ : ι => gaussianReal 0 1)
      = volume.withDensity fun x : ι → ℝ => ENNReal.ofReal (∏ j, gaussianPDFReal 0 1 (x j)) :=
    pi_gaussianReal_withDensity one_ne_zero
  have hm : Measurable fun x : ι → ℝ => ENNReal.ofReal (∏ j, gaussianPDFReal 0 1 (x j)) := by
    fun_prop
  have hprod : ∀ z : ι → ℝ, ∏ j, gaussianPDFReal 0 1 (z j)
      = ((√(2 * π))⁻¹) ^ Fintype.card ι * Real.exp (-(1 / 2) * (z ⬝ᵥ z)) := by
    intro z
    simp only [gaussianPDFReal, NNReal.coe_one, mul_one, sub_zero]
    rw [Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, ← Real.exp_sum]
    congr 2
    simp only [dotProduct, Finset.mul_sum]
    exact Finset.sum_congr rfl fun j _ => by ring
  have hquad : ∀ y : ι → ℝ, (W *ᵥ y) ⬝ᵥ (W *ᵥ y) = y ⬝ᵥ (P *ᵥ y) := by
    intro y
    have h := StatFoundations.quad_rect W 1 y
    rw [one_mulVec, Matrix.mul_one, ← hPW] at h
    exact h
  set k : ℝ≥0∞ := ENNReal.ofReal |V.det⁻¹| * ENNReal.ofReal (((√(2 * π))⁻¹) ^ Fintype.card ι)
    with hk
  have hk0 : k ≠ 0 := by
    have h1 : V.det⁻¹ ≠ 0 := inv_ne_zero hVdet.ne_zero
    refine mul_ne_zero (ENNReal.ofReal_pos.2 (abs_pos.2 h1)).ne'
      (ENNReal.ofReal_pos.2 (by positivity)).ne'
  have hkt : k ≠ ⊤ := ENNReal.mul_ne_top ENNReal.ofReal_ne_top ENNReal.ofReal_ne_top
  have hg0 : Measurable fun y : ι → ℝ =>
      ENNReal.ofReal (Real.exp (-(1 / 2) * (y ⬝ᵥ (P *ᵥ y)))) := by
    have hc : Continuous fun y : ι → ℝ => y ⬝ᵥ (P *ᵥ y) :=
      continuous_id.dotProduct (continuous_const.matrix_mulVec continuous_id)
    exact ENNReal.measurable_ofReal.comp (Real.continuous_exp.comp
      (continuous_const.mul hc)).measurable
  have hmain : (multivariateGaussian 0 S).map ofLp
      = k • volume.withDensity fun y : ι → ℝ =>
          ENNReal.ofReal (Real.exp (-(1 / 2) * (y ⬝ᵥ (P *ᵥ y)))) := by
    rw [hN, hpdf, map_mulVec_withDensity hVdet hm, hVinv, ← withDensity_smul k hg0]
    congr 1
    funext y
    rw [hprod, hquad, Pi.smul_apply, smul_eq_mul, hk,
      ENNReal.ofReal_mul (by positivity), mul_assoc]
  refine ⟨k⁻¹, ENNReal.inv_ne_zero.2 hkt, ENNReal.inv_ne_top.2 hk0, ?_⟩
  rw [hmain, smul_smul, ENNReal.inv_mul_cancel hk0 hkt, one_smul]

/-- **The density of `m + N(0, P⁻¹)`**: `e^{-½(y-m)ᵀP(y-m)} dy = c · (m + N(0, P⁻¹))`. -/
theorem withDensity_gaussQuad {P : Matrix ι ι ℝ} (hP : P.PosDef) :
    ∃ c : ℝ≥0∞, c ≠ 0 ∧ c ≠ ⊤ ∧ ∀ m : ι → ℝ,
      volume.withDensity (fun y : ι → ℝ =>
          ENNReal.ofReal (Real.exp (-(1 / 2) * ((y - m) ⬝ᵥ (P *ᵥ (y - m))))))
        = c • ((multivariateGaussian 0 P⁻¹).map ofLp).map (fun z => m + z) := by
  obtain ⟨c, hc0, hct, h⟩ := withDensity_gaussQuad_zero hP
  refine ⟨c, hc0, hct, fun m => ?_⟩
  set g0 : (ι → ℝ) → ℝ≥0∞ := fun y => ENNReal.ofReal (Real.exp (-(1 / 2) * (y ⬝ᵥ (P *ᵥ y))))
    with hg0def
  have hc : Continuous fun y : ι → ℝ => y ⬝ᵥ (P *ᵥ y) :=
    continuous_id.dotProduct (continuous_const.matrix_mulVec continuous_id)
  have hg0 : Measurable g0 := ENNReal.measurable_ofReal.comp (Real.continuous_exp.comp
    (continuous_const.mul hc)).measurable
  have hgm : Measurable fun y : ι → ℝ => g0 (y - m) := hg0.comp (measurable_sub_const m)
  have hΦ : Measurable fun x : ι → ℝ => m + x := measurable_const_add m
  have e : g0 = (fun y => g0 (y - m)) ∘ fun x => m + x := by
    funext x
    simp
  have hvol : volume.map (fun x : ι → ℝ => m + x) = volume :=
    (measurePreserving_add_left volume m).map_eq
  have h2 : (volume.withDensity g0).map (fun x => m + x)
      = volume.withDensity fun y => g0 (y - m) := by
    conv_lhs => rw [e]
    rw [map_withDensity_comp hΦ hgm, hvol]
  show volume.withDensity (fun y => g0 (y - m)) = _
  rw [← h2, h, Measure.map_smul]
  exact hΦ.aemeasurable

end StatFoundations
