module

public import StatFoundations.Analysis.LogConcave
public import StatLean.AsymptoticStatistics.ForMathlib.PrekopaLeindler
public import Mathlib.MeasureTheory.Constructions.Pi
public import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar
public import Mathlib.MeasureTheory.Measure.Prod
public import Mathlib.Data.Matrix.Block
public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
public import Mathlib.LinearAlgebra.Matrix.PosDef

/-!
# Marginals of strongly log-concave densities

This file proves Saumard and Wellner (2014), Theorem 3.8 (Core 29's E1):

**`slc_marginal`.** If `p ∈ SLC P` is a probability density on
`ℝ^{ι ⊕ κ}`, `P ≻ 0`, the marginal `q(x) = ∫ p(x, y) dy` is in
`SLC (((P⁻¹)₁₁)⁻¹)`: strongly log-concave with the marginal covariance
`(P⁻¹)₁₁`.

**Proof.** Write `p = g · e^{-½zᵀPz}` with `g` log-concave and finite, and
`S = ((P⁻¹)₁₁)⁻¹`.

1. *The quadratic gap is convex.* `xᵀSx ≤ zᵀPz` for `z = (x, y)`
   (`quad_toBlocks_inv_le`, by Cauchy–Schwarz in the `P`-inner product with
   the vector `P⁻¹(Sx, 0)`). So `D(z) = zᵀPz - xᵀSx` is a nonnegative
   quadratic form, hence convex.
2. *A log-concave integrand.* `F(z) = p(z)e^{½xᵀSx} = g(z)e^{-½D(z)}` is a
   product of log-concave functions, so it is log-concave
   (`logConcaveFun_mul`).
3. *Marginals of log-concave functions are log-concave*
   (`logConcaveFun_marginal`): the Prékopa–Leindler inequality (Stat-Lean,
   `AsymptoticStatistics.prekopaLeindler`) applied to the slices of `F` at
   `x₀`, `x₁` and `tx₀ + (1 - t)x₁`.
4. *Finiteness.* `G(x) = ∫ F(x, y) dy` is finite everywhere: if `G(x₀) = ∞`,
   log-concavity makes `G = ∞` at the midpoint of `x₀` and every point where
   `G > 0`. That set of midpoints has positive measure (an affine image of
   `{q > 0}`, which has positive measure since `∫ q = 1`), while `q < ∞`
   almost everywhere.

Then `q = G · e^{-½xᵀSx}` with `G` log-concave and finite. Nothing is
assumed.
-/

@[expose] public section

open MeasureTheory Matrix Set
open scoped ENNReal

namespace StatFoundations

section Products

variable {E : Type*} [AddCommGroup E] [Module ℝ E]

/-- **Products of log-concave functions are log-concave.** -/
theorem logConcaveFun_mul {f g : E → ℝ≥0∞} (hf : LogConcaveFun f) (hg : LogConcaveFun g) :
    LogConcaveFun fun x => f x * g x := by
  intro x y t ht0 ht1
  have h1t : (0 : ℝ) ≤ 1 - t := by linarith
  calc (f x * g x) ^ t * (f y * g y) ^ (1 - t)
      = (f x ^ t * f y ^ (1 - t)) * (g x ^ t * g y ^ (1 - t)) := by
        rw [ENNReal.mul_rpow_of_nonneg _ _ ht0.le, ENNReal.mul_rpow_of_nonneg _ _ h1t]
        ring
    _ ≤ f (t • x + (1 - t) • y) * g (t • x + (1 - t) • y) :=
        mul_le_mul' (hf x y t ht0 ht1) (hg x y t ht0 ht1)

end Products

section Marginal

variable {ι κ : Type*} [Fintype ι] [Fintype κ]

omit [Fintype ι] [Fintype κ] in
theorem sumElim_smul_add_smul (t s : ℝ) (a c : ι → ℝ) (b d : κ → ℝ) :
    t • (Sum.elim a b : ι ⊕ κ → ℝ) + s • Sum.elim c d = Sum.elim (t • a + s • c) (t • b + s • d) := by
  funext i
  cases i <;> simp

omit [Fintype ι] [Fintype κ] in
theorem measurable_sumElim_right (x : ι → ℝ) :
    Measurable fun y : κ → ℝ => (Sum.elim x y : ι ⊕ κ → ℝ) := by
  refine measurable_pi_iff.2 fun i => ?_
  cases i with
  | inl i => exact measurable_const
  | inr j => exact measurable_pi_apply j

omit [Fintype ι] [Fintype κ] in
theorem measurable_sumElim_prod :
    Measurable fun w : (ι → ℝ) × (κ → ℝ) => (Sum.elim w.1 w.2 : ι ⊕ κ → ℝ) := by
  refine measurable_pi_iff.2 fun i => ?_
  cases i with
  | inl i => exact (measurable_pi_apply i).comp measurable_fst
  | inr j => exact (measurable_pi_apply j).comp measurable_snd

omit [Fintype ι] in
/-- **Marginals of log-concave functions are log-concave** (from the
Prékopa–Leindler inequality). -/
theorem logConcaveFun_marginal {F : (ι ⊕ κ → ℝ) → ℝ≥0∞} (hF : Measurable F)
    (hlc : LogConcaveFun F) :
    LogConcaveFun fun x : ι → ℝ => ∫⁻ y : κ → ℝ, F (Sum.elim x y) := by
  intro x0 x1 t ht0 ht1
  have hpt : ∀ y0 y1 : κ → ℝ, F (Sum.elim x0 y0) ^ t * F (Sum.elim x1 y1) ^ (1 - t)
      ≤ F (Sum.elim (t • x0 + (1 - t) • x1) (t • y0 + (1 - t) • y1)) := fun y0 y1 => by
    have h := hlc (Sum.elim x0 y0) (Sum.elim x1 y1) t ht0 ht1
    rwa [sumElim_smul_add_smul] at h
  exact AsymptoticStatistics.prekopaLeindler (f := fun y => F (Sum.elim x0 y))
    (g := fun y => F (Sum.elim x1 y)) (h := fun y => F (Sum.elim (t • x0 + (1 - t) • x1) y))
    (hF.comp (measurable_sumElim_right x0)) (hF.comp (measurable_sumElim_right x1))
    (hF.comp (measurable_sumElim_right _)) ht0 ht1 hpt

/-- `∫ F(z) dz = ∫∫ F(x, y) dy dx` on `ℝ^{ι ⊕ κ}`. -/
theorem lintegral_sumElim {F : (ι ⊕ κ → ℝ) → ℝ≥0∞} (hF : Measurable F) :
    ∫⁻ z, F z = ∫⁻ x : ι → ℝ, ∫⁻ y : κ → ℝ, F (Sum.elim x y) := by
  have hmp := volume_measurePreserving_sumPiEquivProdPi_symm (fun _ : ι ⊕ κ => ℝ)
  have he : ∀ w : (ι → ℝ) × (κ → ℝ),
      (MeasurableEquiv.sumPiEquivProdPi fun _ : ι ⊕ κ => ℝ).symm w = Sum.elim w.1 w.2 := by
    intro w
    funext k
    cases k <;> rfl
  have hFe : Measurable fun w : (ι → ℝ) × (κ → ℝ) => F (Sum.elim w.1 w.2) :=
    hF.comp measurable_sumElim_prod
  rw [← hmp.lintegral_comp hF]
  simp only [he]
  rw [Measure.volume_eq_prod, lintegral_prod _ hFe.aemeasurable]

variable [DecidableEq ι] [DecidableEq κ]

/-- **Cauchy–Schwarz in the `P`-norm**: `(gᵀz)² ≤ (gᵀP⁻¹g)(zᵀPz)`. -/
theorem sq_dot_le_inv_mul {n : Type*} [Fintype n] [DecidableEq n] {P : Matrix n n ℝ}
    (hP : P.PosDef) (g z : n → ℝ) :
    (g ⬝ᵥ z) ^ 2 ≤ (g ⬝ᵥ (P⁻¹ *ᵥ g)) * (z ⬝ᵥ (P *ᵥ z)) := by
  have hsym : Pᵀ = P := by
    simpa [conjTranspose_eq_transpose_of_trivial] using hP.isHermitian.eq
  have hdet : IsUnit P.det := (Matrix.isUnit_iff_isUnit_det _).1 hP.isUnit
  have hQ : 0 ≤ z ⬝ᵥ (P *ᵥ z) := by simpa using hP.posSemidef.dotProduct_mulVec_nonneg z
  have hA : 0 ≤ g ⬝ᵥ (P⁻¹ *ᵥ g) := by simpa using hP.inv.posSemidef.dotProduct_mulVec_nonneg g
  -- `0 ≤ ‖a P⁻¹g - b z‖²_P` with `a = zᵀPz`, `b = gᵀz`
  have h0 : ∀ a b : ℝ, 0 ≤ (a • (P⁻¹ *ᵥ g) - b • z) ⬝ᵥ (P *ᵥ (a • (P⁻¹ *ᵥ g) - b • z)) :=
    fun a b => by simpa using hP.posSemidef.dotProduct_mulVec_nonneg (a • (P⁻¹ *ᵥ g) - b • z)
  have hPg : P *ᵥ (P⁻¹ *ᵥ g) = g := by rw [mulVec_mulVec, mul_nonsing_inv _ hdet, one_mulVec]
  have hsd : (P⁻¹ *ᵥ g) ⬝ᵥ (P *ᵥ z) = g ⬝ᵥ z := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hsym, hPg]
  have hgg : (P⁻¹ *ᵥ g) ⬝ᵥ g = g ⬝ᵥ (P⁻¹ *ᵥ g) := dotProduct_comm _ _
  have h := h0 (z ⬝ᵥ (P *ᵥ z)) (g ⬝ᵥ z)
  simp only [mulVec_sub, mulVec_smul, hPg, sub_dotProduct, dotProduct_sub, smul_dotProduct,
    dotProduct_smul, smul_eq_mul, hsd, hgg] at h
  have ezg : z ⬝ᵥ g = g ⬝ᵥ z := dotProduct_comm _ _
  simp only [ezg] at h
  rcases hQ.eq_or_lt with hz | hz
  · -- `zᵀPz = 0` forces `z = 0`
    have hz0 : z = 0 := by
      by_contra hne
      have h' := hP.dotProduct_mulVec_pos hne
      simp only [star_trivial] at h'
      linarith
    subst hz0
    simp
  · have h2 : (z ⬝ᵥ (P *ᵥ z)) * ((g ⬝ᵥ z) ^ 2)
        ≤ (z ⬝ᵥ (P *ᵥ z)) * ((g ⬝ᵥ (P⁻¹ *ᵥ g)) * (z ⬝ᵥ (P *ᵥ z))) := by nlinarith
    exact le_of_mul_le_mul_left h2 hz

/-- **The marginal quadratic form is below the joint one**:
`xᵀ((P⁻¹)₁₁)⁻¹x ≤ zᵀPz` for `z = (x, y)`. -/
theorem quad_toBlocks_inv_le {P : Matrix (ι ⊕ κ) (ι ⊕ κ) ℝ} (hP : P.PosDef) (z : ι ⊕ κ → ℝ) :
    (z ∘ Sum.inl) ⬝ᵥ (((P⁻¹).toBlocks₁₁)⁻¹ *ᵥ (z ∘ Sum.inl)) ≤ z ⬝ᵥ (P *ᵥ z) := by
  have hA : ((P⁻¹).toBlocks₁₁).PosDef := hP.inv.submatrix Sum.inl_injective
  have hdetA : IsUnit ((P⁻¹).toBlocks₁₁).det := (Matrix.isUnit_iff_isUnit_det _).1 hA.isUnit
  obtain ⟨x, hx⟩ : ∃ x, x = z ∘ Sum.inl := ⟨_, rfl⟩
  obtain ⟨w, hw⟩ : ∃ w, w = ((P⁻¹).toBlocks₁₁)⁻¹ *ᵥ x := ⟨_, rfl⟩
  rw [← hx, ← hw]
  have hAw : (P⁻¹).toBlocks₁₁ *ᵥ w = x := by
    rw [hw, mulVec_mulVec, mul_nonsing_inv _ hdetA, one_mulVec]
  have hgz : (Sum.elim w 0 : ι ⊕ κ → ℝ) ⬝ᵥ z = w ⬝ᵥ x := by
    simp only [dotProduct, Fintype.sum_sum_type, Sum.elim_inl, Sum.elim_inr, Pi.zero_apply,
      zero_mul, Finset.sum_const_zero, add_zero, hx, Function.comp]
  have hgg : (Sum.elim w 0 : ι ⊕ κ → ℝ) ⬝ᵥ (P⁻¹ *ᵥ Sum.elim w 0) = w ⬝ᵥ x := by
    rw [← hAw]
    simp only [dotProduct, mulVec, Fintype.sum_sum_type, Sum.elim_inl, Sum.elim_inr,
      Pi.zero_apply, zero_mul, mul_zero, Finset.sum_const_zero, add_zero, toBlocks₁₁, of_apply]
  have h := sq_dot_le_inv_mul hP (Sum.elim w 0) z
  rw [hgz, hgg] at h
  have hwx : w ⬝ᵥ x = x ⬝ᵥ (((P⁻¹).toBlocks₁₁)⁻¹ *ᵥ x) := by rw [hw, dotProduct_comm]
  have ha0 : 0 ≤ w ⬝ᵥ x := by
    rw [hwx]; simpa using hA.inv.posSemidef.dotProduct_mulVec_nonneg x
  rw [show x ⬝ᵥ w = w ⬝ᵥ x from dotProduct_comm _ _]
  rcases ha0.eq_or_lt with h0 | hpos
  · rw [← h0]; simpa using hP.posSemidef.dotProduct_mulVec_nonneg z
  · have h2 : (w ⬝ᵥ x) * (w ⬝ᵥ x) ≤ (w ⬝ᵥ x) * (z ⬝ᵥ (P *ᵥ z)) := by nlinarith
    exact le_of_mul_le_mul_left h2 hpos

omit [DecidableEq ι] [DecidableEq κ] in
/-- `zᵀ diag(S, 0) z = xᵀSx`. -/
theorem quad_fromBlocks_zero (S : Matrix ι ι ℝ) (z : ι ⊕ κ → ℝ) :
    z ⬝ᵥ (fromBlocks S (0 : Matrix ι κ ℝ) 0 (0 : Matrix κ κ ℝ) *ᵥ z)
      = (z ∘ Sum.inl) ⬝ᵥ (S *ᵥ (z ∘ Sum.inl)) := by
  rw [fromBlocks_mulVec]
  simp only [dotProduct, Fintype.sum_sum_type, Sum.elim_inl, Sum.elim_inr, zero_mulVec,
    add_zero, Pi.zero_apply, mul_zero, Finset.sum_const_zero, Function.comp]

/-- Convexity of a nonnegative quadratic form. -/
theorem convexOn_quad_of_nonneg' {n : Type*} [Fintype n] {B : Matrix n n ℝ}
    (h : ∀ x, 0 ≤ x ⬝ᵥ (B *ᵥ x)) :
    ConvexOn ℝ univ fun x : n → ℝ => x ⬝ᵥ (B *ᵥ x) := by
  refine ⟨convex_univ, fun x _ y _ a b ha hb hab => ?_⟩
  have hxy := h (x - y)
  simp only [smul_eq_mul, mulVec_add, mulVec_smul, dotProduct_add, add_dotProduct,
    dotProduct_smul, smul_dotProduct, mulVec_sub, dotProduct_sub, sub_dotProduct] at hxy ⊢
  have hb' : b = 1 - a := by linarith
  subst hb'
  nlinarith [mul_nonneg (mul_nonneg ha hb) hxy]

theorem continuous_gaussKer_arg {n : Type*} [Fintype n] (S : Matrix n n ℝ) :
    Continuous fun x : n → ℝ => Real.exp (-(1 / 2) * (x ⬝ᵥ (S *ᵥ x))) :=
  Real.continuous_exp.comp (continuous_const.mul
    (continuous_id.dotProduct (continuous_const.matrix_mulVec continuous_id)))

theorem measurable_gaussKer {n : Type*} [Fintype n] (S : Matrix n n ℝ) :
    Measurable (gaussKer S) :=
  ENNReal.measurable_ofReal.comp (continuous_gaussKer_arg S).measurable

theorem gaussKer_ne_zero {n : Type*} [Fintype n] (S : Matrix n n ℝ) (x : n → ℝ) :
    gaussKer S x ≠ 0 := by
  rw [gaussKer]
  exact (ENNReal.ofReal_pos.2 (Real.exp_pos _)).ne'

theorem gaussKer_ne_top {n : Type*} [Fintype n] (S : Matrix n n ℝ) (x : n → ℝ) :
    gaussKer S x ≠ ⊤ := ENNReal.ofReal_ne_top

/-- **Saumard and Wellner (2014), Theorem 3.8** (Core 29's E1): the marginal
of a strongly log-concave probability density is strongly log-concave, with
the marginal covariance. -/
theorem slc_marginal {P : Matrix (ι ⊕ κ) (ι ⊕ κ) ℝ} {p : (ι ⊕ κ → ℝ) → ℝ≥0∞}
    (hP : P.PosDef) (hp : Measurable p) (h1 : ∫⁻ z, p z = 1) (hslc : SLC P p) :
    SLC ((P⁻¹).toBlocks₁₁)⁻¹ fun x : ι → ℝ => ∫⁻ y : κ → ℝ, p (Sum.elim x y) := by
  obtain ⟨S, hS⟩ : ∃ S, S = ((P⁻¹).toBlocks₁₁)⁻¹ := ⟨_, rfl⟩
  rw [← hS]
  obtain ⟨g, hg, -, hpg⟩ := hslc
  have hinl : Measurable fun z : ι ⊕ κ → ℝ => z ∘ Sum.inl :=
    measurable_pi_iff.2 fun i => measurable_pi_apply (Sum.inl i)
  -- the integrand `F = p · e^{½xᵀSx}`
  obtain ⟨F, hF⟩ : ∃ F : (ι ⊕ κ → ℝ) → ℝ≥0∞,
      F = fun z => p z * (gaussKer S (z ∘ Sum.inl))⁻¹ := ⟨_, rfl⟩
  have hFm : Measurable F := by
    rw [hF]; exact hp.mul ((measurable_gaussKer S).comp hinl).inv
  -- the quadratic gap `B = ½(P - diag(S, 0))`
  obtain ⟨B, hB⟩ : ∃ B : Matrix (ι ⊕ κ) (ι ⊕ κ) ℝ,
      B = (1 / 2 : ℝ) • (P - fromBlocks S 0 0 0) := ⟨_, rfl⟩
  have hBq : ∀ z, z ⬝ᵥ (B *ᵥ z)
      = 1 / 2 * (z ⬝ᵥ (P *ᵥ z)) - 1 / 2 * ((z ∘ Sum.inl) ⬝ᵥ (S *ᵥ (z ∘ Sum.inl))) := by
    intro z
    rw [hB, smul_mulVec, dotProduct_smul, sub_mulVec, dotProduct_sub, quad_fromBlocks_zero,
      smul_eq_mul]
    ring
  have hBn : ∀ z, 0 ≤ z ⬝ᵥ (B *ᵥ z) := fun z => by
    rw [hBq]
    have := quad_toBlocks_inv_le hP z
    rw [← hS] at this
    linarith
  have hFe : ∀ z, F z = g z * ENNReal.ofReal (Real.exp (-(z ⬝ᵥ (B *ᵥ z)))) := by
    intro z
    rw [hF]
    dsimp only
    rw [hpg, gaussKer, gaussKer, ← ENNReal.ofReal_inv_of_pos (Real.exp_pos _), mul_assoc,
      ← ENNReal.ofReal_mul (Real.exp_pos _).le, ← Real.exp_neg, ← Real.exp_add, hBq]
    congr 3
    ring
  have hFlc : LogConcaveFun F := by
    have e : F = fun z => g z * ENNReal.ofReal (Real.exp (-(z ⬝ᵥ (B *ᵥ z)))) := funext hFe
    rw [e]
    exact logConcaveFun_mul hg (logConcaveFun_exp_neg (convexOn_quad_of_nonneg' hBn))
  -- the marginal `q` and `G = ∫ F(x, ·)`
  obtain ⟨q, hq⟩ : ∃ q : (ι → ℝ) → ℝ≥0∞, q = fun x => ∫⁻ y : κ → ℝ, p (Sum.elim x y) :=
    ⟨_, rfl⟩
  rw [← hq]
  have hqm : Measurable q := by
    rw [hq]
    exact (hp.comp measurable_sumElim_prod).lintegral_prod_right'
  have hq1 : ∫⁻ x, q x = 1 := by rw [hq, ← lintegral_sumElim hp, h1]
  have hGq : ∀ x, ∫⁻ y : κ → ℝ, F (Sum.elim x y) = q x * (gaussKer S x)⁻¹ := by
    intro x
    rw [hq, hF]
    simp only [Sum.elim_comp_inl]
    exact lintegral_mul_const' _ _ (ENNReal.inv_ne_top.2 (gaussKer_ne_zero S x))
  have hqG : ∀ x, q x = (∫⁻ y : κ → ℝ, F (Sum.elim x y)) * gaussKer S x := by
    intro x
    rw [hGq, mul_assoc, ENNReal.inv_mul_cancel (gaussKer_ne_zero S x) (gaussKer_ne_top S x),
      mul_one]
  have hGlc := logConcaveFun_marginal hFm hFlc
  refine ⟨fun x => ∫⁻ y : κ → ℝ, F (Sum.elim x y), hGlc, ?_, hqG⟩
  -- finiteness
  intro x0 hx0
  simp only at hx0
  have hT : volume {x | ¬ q x < ⊤} = 0 :=
    ae_iff.1 (ae_lt_top hqm (by rw [hq1]; exact ENNReal.one_ne_top))
  have hA : volume {x | ¬ q x = 0} ≠ 0 := by
    intro h0
    have h := (lintegral_eq_zero_iff hqm).2 (ae_iff.2 h0)
    rw [hq1] at h
    exact one_ne_zero h
  have hsub : {x | ¬ q x = 0}
      ⊆ (fun x : ι → ℝ => (1 - 1 / 2 : ℝ) • x) ⁻¹'
        ((fun y => (1 / 2 : ℝ) • x0 + y) ⁻¹' {x | ¬ q x < ⊤}) := by
    intro x hx
    simp only [Set.mem_ofPred_eq, mem_preimage] at hx ⊢
    have hGx : (∫⁻ y : κ → ℝ, F (Sum.elim x y)) ≠ 0 := by
      intro h0
      exact hx (by rw [hqG, h0, zero_mul])
    have hr : (∫⁻ y : κ → ℝ, F (Sum.elim x y)) ^ (1 - 1 / 2 : ℝ) ≠ 0 := by
      intro h0
      rcases ENNReal.rpow_eq_zero_iff.1 h0 with ⟨h1, _⟩ | ⟨_, h2⟩
      · exact hGx h1
      · norm_num at h2
    have h := hGlc x0 x (1 / 2) (by norm_num) (by norm_num)
    simp only at h
    rw [hx0, ENNReal.top_rpow_of_pos (by norm_num), ENNReal.top_mul hr, top_le_iff] at h
    rw [hqG, h, ENNReal.top_mul (gaussKer_ne_zero S _)]
    exact lt_irrefl _
  have hnull : volume ((fun x : ι → ℝ => (1 - 1 / 2 : ℝ) • x) ⁻¹'
      ((fun y => (1 / 2 : ℝ) • x0 + y) ⁻¹' {x | ¬ q x < ⊤})) = 0 := by
    rw [Measure.addHaar_preimage_smul volume (by norm_num), measure_preimage_add volume, hT, mul_zero]
  exact hA (measure_mono_null hsub hnull)

end Marginal

end StatFoundations
