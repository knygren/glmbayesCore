module

public import Literature.SaumardWellner2014
public import StatFoundations.Analysis.SLCTransform
public import StatFoundations.MeasureTheory.Marginal
public import StatFoundations.Analysis.ConvexGrowth

/-!
# Core 29, Lemma A.1: one-dimensional projections

Round 3b. **Lemma A.1.** Let `X` have a `K`-strongly log-concave density on
`ℝ^d` and `a ≠ 0`. Then `W = aᵀX` has a `κ_a`-strongly log-concave density
on `ℝ`, with `κ_a = (aᵀK⁻¹a)⁻¹` (`lemma_A1`). If the density of `X` is
`∝ e^{s aᵀx} p₀(x)`, the law of `W` is the tilt `e^{sw}` of the law of `W`
under `p₀` (`lemma_A1_tilt`).

**Source.** The first part uses Saumard and Wellner (2014), Theorem 3.8
(`Literature.SaumardWellner2014.Theorem38`, Core 29's E1), proved in
`StatFoundations/Analysis/SLCMarginal.lean` from the Prékopa–Leindler inequality.

**Proof, as in Core 29-S01.** Pick `j` with `a_j ≠ 0` and let `L` be the
identity with row `j` replaced by `aᵀ` (`projMat`), so `(LX)_j = aᵀX` and
`det L = a_j`. Then `Y = LX` has density `|det L|⁻¹ p(L⁻¹y)`
(`StatFoundations.map_mulVec_withDensity`), in `SLC(L⁻ᵀKL⁻¹)`
(`SLC.comp_mulVec`, `SLC.const_mul`). Split the coordinates as
`Unit ⊕ {k // k ≠ j} ≃ ι` (`splitEquiv`), reindex (`SLC.comp_equiv`) and
apply Theorem 3.8: the law of `Y_j` (`StatFoundations.map_eval_withDensity`)
is in `SLC` with precision `((L K⁻¹ Lᵀ)_{jj})⁻¹ = (aᵀK⁻¹a)⁻¹`.

Core 29 writes `W = aᵀX` for the random variable; here the statement is
about the law: the image of `p · Lebesgue` under `x ↦ aᵀx` has the density
`f` (`SLC1`: `f = g · e^{-κw²/2}`, `g` log-concave and finite).
-/

@[expose] public section

open MeasureTheory Matrix StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

variable {ι : Type} [Fintype ι] [DecidableEq ι]

/-- The identity with row `j` replaced by `a`. -/
noncomputable def projMat (j : ι) (a : ι → ℝ) : Matrix ι ι ℝ :=
  (1 : Matrix ι ι ℝ).updateRow j a

omit [Fintype ι] in
lemma projMat_row (j : ι) (a : ι → ℝ) : projMat j a j = a := updateRow_self

lemma projMat_mulVec (j : ι) (a x : ι → ℝ) : (projMat j a *ᵥ x) j = a ⬝ᵥ x := by
  show projMat j a j ⬝ᵥ x = a ⬝ᵥ x
  rw [projMat_row]

lemma projMat_det (j : ι) (a : ι → ℝ) : (projMat j a).det = a j := by
  have h := det_updateRow_sum (1 : Matrix ι ι ℝ) j a
  have ha' : ∑ k, a k • (1 : Matrix ι ι ℝ) k = a := by
    ext i
    simp [Finset.sum_apply, Matrix.one_apply]
  rw [ha', det_one, smul_eq_mul, mul_one] at h
  exact h

lemma projMat_conj_apply (j : ι) (a : ι → ℝ) (G : Matrix ι ι ℝ) :
    (projMat j a * G * (projMat j a)ᵀ) j j = a ⬝ᵥ (G *ᵥ a) := by
  rw [Matrix.dotProduct_mulVec]
  simp only [Matrix.mul_apply, transpose_apply, dotProduct, vecMul, projMat_row]

/-- `Unit ⊕ {k // k ≠ j} ≃ ι`, sending `inl ()` to `j`. -/
def splitEquiv (j : ι) : Unit ⊕ {k // k ≠ j} ≃ ι :=
  (Equiv.sumComm Unit {k // k ≠ j}).trans (Equiv.subtypeNeSumPUnit j)

omit [Fintype ι] in
lemma splitEquiv_inl (j : ι) : splitEquiv j (Sum.inl ()) = j := rfl

/-- The inverse of a `1 × 1` matrix. -/
lemma inv_unit_apply (T : Matrix Unit Unit ℝ) (h : T () () ≠ 0) : T⁻¹ () () = (T () ())⁻¹ := by
  have hT : T⁻¹ = (T () ())⁻¹ • (1 : Matrix Unit Unit ℝ) := by
    apply Matrix.inv_eq_left_inv
    ext ⟨⟩ ⟨⟩
    simp [Matrix.mul_apply, h]
  rw [hT]
  simp

/-- **Lemma A.1 (one-dimensional projections).** If `X` has a probability
density `p ∈ SLC K`, `K ≻ 0`, and `a ≠ 0`, then `W = aᵀX` has a density `f`
that is `(aᵀK⁻¹a)⁻¹`-strongly log-concave, and vanishes nowhere if `p` does.
Uses Saumard and Wellner (2014),
Theorem 3.8. -/
theorem lemma_A1 {K : Matrix ι ι ℝ}
    (hK : K.PosDef) {p : (ι → ℝ) → ℝ≥0∞} (hp : Measurable p) (h1 : ∫⁻ x, p x = 1)
    (hslc : SLC K p) {a : ι → ℝ} (ha : a ≠ 0) :
    ∃ f : ℝ → ℝ≥0∞, Measurable f ∧
      (volume.withDensity p).map (fun x => a ⬝ᵥ x) = volume.withDensity f ∧
      SLC1 (a ⬝ᵥ (K⁻¹ *ᵥ a))⁻¹ f ∧ ((∀ x, p x ≠ 0) → ∀ w, f w ≠ 0) := by
  obtain ⟨j, hj⟩ := Function.ne_iff.1 ha
  have hj : a j ≠ 0 := hj
  -- the change of variables `Y = LX`
  obtain ⟨L, hL⟩ : ∃ L : Matrix ι ι ℝ, L = projMat j a := ⟨_, rfl⟩
  have hLdet : IsUnit L.det := by
    rw [hL, projMat_det]
    exact isUnit_iff_ne_zero.2 hj
  have hLm : Measurable fun x : ι → ℝ => L *ᵥ x := by fun_prop
  obtain ⟨q, hq⟩ : ∃ q : (ι → ℝ) → ℝ≥0∞,
      q = fun y => ENNReal.ofReal |L.det⁻¹| * p (L⁻¹ *ᵥ y) := ⟨_, rfl⟩
  have hqm : Measurable q := by
    rw [hq]
    exact measurable_const.mul (hp.comp (by fun_prop))
  have hY : (volume.withDensity p).map (fun x => L *ᵥ x) = volume.withDensity q := by
    rw [map_mulVec_withDensity hLdet hp, hq]
  have hq1 : ∫⁻ y, q y = 1 := by
    have h := congrArg (fun μ : Measure (ι → ℝ) => μ Set.univ) hY
    rw [Measure.map_apply hLm MeasurableSet.univ, Set.preimage_univ,
      withDensity_apply _ MeasurableSet.univ, withDensity_apply _ MeasurableSet.univ,
      Measure.restrict_univ] at h
    rw [← h, h1]
  have hqslc : SLC ((L⁻¹)ᵀ * K * L⁻¹) q := by
    rw [hq]
    exact (hslc.comp_mulVec L⁻¹).const_mul ENNReal.ofReal_ne_top
  -- the law of `W = aᵀX` is the law of `Y_j`
  have hW : (volume.withDensity p).map (fun x => a ⬝ᵥ x)
      = (volume.withDensity q).map (fun y => y (splitEquiv j (Sum.inl ()))) := by
    rw [← hY, Measure.map_map (measurable_pi_apply _) hLm]
    congr 1
    funext x
    show a ⬝ᵥ x = (L *ᵥ x) (splitEquiv j (Sum.inl ()))
    rw [splitEquiv_inl, hL, projMat_mulVec]
  have hmarg := map_eval_withDensity (splitEquiv j) hqm
  have hEm : Measurable fun x : ℝ × ({k // k ≠ j} → ℝ) =>
      Sum.elim (fun _ : Unit => x.1) x.2 ∘ (splitEquiv j).symm := by
    refine measurable_pi_iff.2 fun i => ?_
    show Measurable fun x : ℝ × ({k // k ≠ j} → ℝ) =>
      Sum.elim (fun _ : Unit => x.1) x.2 ((splitEquiv j).symm i)
    cases (splitEquiv j).symm i with
    | inl u => exact measurable_fst
    | inr k => exact (measurable_pi_apply k).comp measurable_snd
  have hq0 : (∀ x, p x ≠ 0) → ∀ z, q z ≠ 0 := by
    intro hpos z
    rw [hq]
    exact mul_ne_zero (ENNReal.ofReal_pos.2 (abs_pos.2 (inv_ne_zero hLdet.ne_zero))).ne' (hpos _)
  have hfpos : (∀ x, p x ≠ 0) → ∀ w : ℝ, ∫⁻ y : {k // k ≠ j} → ℝ,
      q (Sum.elim (fun _ : Unit => w) y ∘ (splitEquiv j).symm) ≠ 0 := by
    intro hpos w
    exact (lintegral_pos_of_ne_zero (hqm.comp (hEm.comp (measurable_const.prodMk measurable_id)))
      fun y => hq0 hpos _).ne'
  refine ⟨fun w => ∫⁻ y : {k // k ≠ j} → ℝ,
      q (Sum.elim (fun _ : Unit => w) y ∘ (splitEquiv j).symm),
    (hqm.comp hEm).lintegral_prod_right', by rw [hW, hmarg], ?_, hfpos⟩
  -- the hypotheses of Theorem 3.8 for the reindexed density of `Y`
  have hinj : Function.Injective (L⁻¹).mulVec :=
    mulVec_injective_iff_isUnit.2 (isUnit_nonsing_inv_iff.2 ((isUnit_iff_isUnit_det L).2 hLdet))
  have hPD : (((L⁻¹)ᵀ * K * L⁻¹).submatrix (splitEquiv j) (splitEquiv j)).PosDef := by
    have h := hK.conjTranspose_mul_mul_same hinj
    rw [conjTranspose_eq_transpose_of_trivial] at h
    exact h.submatrix (splitEquiv j).injective
  have hrm : Measurable fun z : Unit ⊕ {k // k ≠ j} → ℝ => q (z ∘ (splitEquiv j).symm) :=
    hqm.comp (by fun_prop)
  have hr1 : ∫⁻ z : Unit ⊕ {k // k ≠ j} → ℝ, q (z ∘ (splitEquiv j).symm) = 1 := by
    have h := (volume_measurePreserving_piCongrLeft (fun _ : ι => ℝ) (splitEquiv j)).lintegral_comp
      hqm
    simp only [piCongrLeft_const_apply] at h
    rw [h, hq1]
  have hrslc := hqslc.comp_equiv (splitEquiv j)
  have h38 := (Literature.SaumardWellner2014.theorem38 Unit {k // k ≠ j} _ _ hPD hrm hr1 hrslc).toSLC1
  -- the precision of the marginal
  have hP'inv : ((L⁻¹)ᵀ * K * L⁻¹)⁻¹ = L * K⁻¹ * Lᵀ := by
    apply Matrix.inv_eq_left_inv
    have hT : Lᵀ * (L⁻¹)ᵀ = 1 := by
      rw [← transpose_mul, Matrix.nonsing_inv_mul _ hLdet, transpose_one]
    have hKd : IsUnit K.det := isUnit_iff_ne_zero.2 hK.det_pos.ne'
    calc L * K⁻¹ * Lᵀ * ((L⁻¹)ᵀ * K * L⁻¹)
        = L * K⁻¹ * (Lᵀ * (L⁻¹)ᵀ) * K * L⁻¹ := by simp only [Matrix.mul_assoc]
      _ = 1 := by
        rw [hT, Matrix.mul_one, Matrix.mul_assoc L, Matrix.nonsing_inv_mul _ hKd, Matrix.mul_one,
          Matrix.mul_nonsing_inv _ hLdet]
  have hblock : ((((L⁻¹)ᵀ * K * L⁻¹).submatrix (splitEquiv j) (splitEquiv j))⁻¹).toBlocks₁₁ () ()
      = a ⬝ᵥ (K⁻¹ *ᵥ a) := by
    rw [inv_submatrix_equiv, hP'inv]
    show (L * K⁻¹ * Lᵀ) (splitEquiv j (Sum.inl ())) (splitEquiv j (Sum.inl ())) = _
    rw [splitEquiv_inl, hL, projMat_conj_apply]
  have hκpos : 0 < a ⬝ᵥ (K⁻¹ *ᵥ a) := by
    simpa using hK.inv.dotProduct_mulVec_pos ha
  rw [inv_unit_apply _ (by rw [hblock]; exact hκpos.ne'), hblock] at h38
  exact h38

omit [DecidableEq ι] in
/-- **Lemma A.1 (tilts).** Under the density `e^{s aᵀx} p₀(x)`, the law of
`aᵀX` is the tilt `e^{sw}` of its law under `p₀`, whatever `s`. -/
theorem lemma_A1_tilt {p₀ : (ι → ℝ) → ℝ≥0∞} (hp₀ : Measurable p₀) (a : ι → ℝ) (s : ℝ) :
    (volume.withDensity fun x => ENNReal.ofReal (Real.exp (s * (a ⬝ᵥ x))) * p₀ x).map
        (fun x => a ⬝ᵥ x)
      = ((volume.withDensity p₀).map fun x => a ⬝ᵥ x).withDensity
          fun w => ENNReal.ofReal (Real.exp (s * w)) :=
  map_withDensity_tilt (Φ := fun x : ι → ℝ => a ⬝ᵥ x)
    (g := fun w : ℝ => ENNReal.ofReal (Real.exp (s * w)))
    (continuous_const.dotProduct continuous_id).measurable (by fun_prop) hp₀

end TwoBlockGibbs.LogConcaveGroups
