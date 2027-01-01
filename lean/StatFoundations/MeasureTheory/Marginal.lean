module

public import StatFoundations.MeasureTheory.Map
public import Mathlib.MeasureTheory.Measure.Prod
public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
public import Mathlib.MeasureTheory.Constructions.Pi

/-!
# Densities of linear images and of one coordinate

* `map_withDensity_measurableEquiv`: the image of `f · μ` under a
  measure-preserving equivalence `F` is `(f ∘ F⁻¹) · ν`;
* `map_withDensity_tilt`: a factor `g(Φ(x))` passes through the image
  under `Φ` (exponential tilts of a projection);
* `map_fst_withDensity_prod`: the first marginal of `f · (μ ⊗ ν)` has
  density `x ↦ ∫ f(x, y) dν(y)` (Tonelli);
* `map_mulVec_withDensity`: for an invertible matrix `L`, the law of `LX`,
  `X ~ p`, has density `y ↦ |det L|⁻¹ p(L⁻¹y)`;
* `map_unit_withDensity`: from `Unit → ℝ` to `ℝ`;
* `map_eval_withDensity`: the law of one coordinate `X_{e(inl ())}` of
  `X ~ q` on `ℝ^ι`, with `e : Unit ⊕ κ ≃ ι` splitting off that coordinate,
  has density `w ↦ ∫ q((w, y) ∘ e⁻¹) dy` over the other coordinates.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory Matrix
open scoped ENNReal

namespace StatFoundations

/-- The image of `f · μ` under a measure-preserving equivalence. -/
theorem map_withDensity_measurableEquiv {α β : Type*} [MeasurableSpace α] [MeasurableSpace β]
    {μ : Measure α} {ν : Measure β} (F : α ≃ᵐ β) (hF : MeasurePreserving F μ ν)
    {f : α → ℝ≥0∞} (hf : Measurable f) :
    (μ.withDensity f).map F = ν.withDensity (f ∘ F.symm) := by
  have e : f = (f ∘ F.symm) ∘ F := by
    funext x
    simp
  conv_lhs => rw [e]
  rw [map_withDensity_comp F.measurable (hf.comp F.symm.measurable), hF.map_eq]

/-- **Exponential tilts pass to images:** the image of `(g ∘ Φ) · h · μ`
under `Φ` is `g` times the image of `h · μ`. -/
theorem map_withDensity_tilt {α β : Type*} [MeasurableSpace α] [MeasurableSpace β]
    {μ : Measure α} {Φ : α → β} (hΦ : Measurable Φ) {g : β → ℝ≥0∞} (hg : Measurable g)
    {h : α → ℝ≥0∞} (hh : Measurable h) :
    (μ.withDensity fun x => g (Φ x) * h x).map Φ = ((μ.withDensity h).map Φ).withDensity g := by
  rw [show (fun x => g (Φ x) * h x) = h * (g ∘ Φ) from funext fun x => mul_comm _ _,
    withDensity_mul _ hh (hg.comp hΦ), map_withDensity_comp hΦ hg]

/-- **The first marginal of a density on a product** (Tonelli). -/
theorem map_fst_withDensity_prod {α β : Type*} [MeasurableSpace α] [MeasurableSpace β]
    {μ : Measure α} {ν : Measure β} [SFinite ν] {f : α × β → ℝ≥0∞} (hf : Measurable f) :
    ((μ.prod ν).withDensity f).map Prod.fst = μ.withDensity fun x => ∫⁻ y, f (x, y) ∂ν := by
  ext s hs
  rw [Measure.map_apply measurable_fst hs, withDensity_apply _ (measurable_fst hs),
    withDensity_apply _ hs, ← lintegral_indicator (measurable_fst hs),
    lintegral_prod _ (hf.indicator (measurable_fst hs)).aemeasurable, ← lintegral_indicator hs]
  congr 1
  funext x
  by_cases hx : x ∈ s <;> simp [Set.indicator, hx]

/-- **Linear change of variables for densities:** for `det L ≠ 0`, the law
of `LX` with `X ~ p` has density `y ↦ |det L⁻¹| p(L⁻¹y)`. -/
theorem map_mulVec_withDensity {ι : Type*} [Fintype ι] [DecidableEq ι] {L : Matrix ι ι ℝ}
    (hL : IsUnit L.det) {p : (ι → ℝ) → ℝ≥0∞} (hp : Measurable p) :
    (volume.withDensity p).map (fun x => L *ᵥ x)
      = volume.withDensity fun y => ENNReal.ofReal |L.det⁻¹| * p (L⁻¹ *ᵥ y) := by
  have hΦ : Measurable fun x : ι → ℝ => L *ᵥ x := by fun_prop
  have hg : Measurable fun y : ι → ℝ => p (L⁻¹ *ᵥ y) := hp.comp (by fun_prop)
  have e : p = (fun y => p (L⁻¹ *ᵥ y)) ∘ fun x => L *ᵥ x := by
    funext x
    simp [Function.comp, Matrix.mulVec_mulVec, Matrix.nonsing_inv_mul _ hL]
  conv_lhs => rw [e]
  rw [map_withDensity_comp hΦ hg]
  have hV : Measure.map (fun x : ι → ℝ => L *ᵥ x) volume = ENNReal.ofReal |L.det⁻¹| • volume :=
    Real.map_matrix_volume_pi_eq_smul_volume_pi hL.ne_zero
  rw [hV, withDensity_smul_measure, ← withDensity_smul _ hg]
  rfl

/-- `piCongrLeft` for a constant family is precomposition with `e⁻¹`. -/
lemma piCongrLeft_const_apply {ι ι' : Type*} (e : ι' ≃ ι) (z : ι' → ℝ) :
    MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e z = z ∘ e.symm := by
  funext i
  obtain ⟨a, rfl⟩ := e.surjective i
  rw [MeasurableEquiv.piCongrLeft_apply_apply (β := fun _ : ι => ℝ) e z a]
  simp

lemma piCongrLeft_symm_const_apply {ι ι' : Type*} (e : ι' ≃ ι) (y : ι → ℝ) (a : ι') :
    (MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e).symm y a = y (e a) := by
  have h := MeasurableEquiv.piCongrLeft_apply_apply (β := fun _ : ι => ℝ) e
    ((MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e).symm y) a
  rw [MeasurableEquiv.apply_symm_apply] at h
  exact h.symm

/-- Passing from `Unit → ℝ` to `ℝ`. -/
theorem map_unit_withDensity {m : (Unit → ℝ) → ℝ≥0∞}
    (hm : Measurable fun w : ℝ => m fun _ => w) :
    (volume.withDensity m).map (fun u : Unit → ℝ => u ())
      = volume.withDensity fun w => m fun _ => w := by
  have e1 : m = (fun w : ℝ => m fun _ => w) ∘ fun u : Unit → ℝ => u () := by
    funext u
    show m u = m fun _ => u ()
    congr 1
  have hU : Measure.map (fun u : Unit → ℝ => u ()) volume = (volume : Measure ℝ) :=
    (volume_preserving_funUnique Unit ℝ).map_eq
  conv_lhs => rw [e1]
  rw [map_withDensity_comp (measurable_pi_apply ()) hm, hU]

/-- **The law of one coordinate.** With `e : Unit ⊕ κ ≃ ι` splitting off
the coordinate `e (inl ())`, the law of that coordinate of `X ~ q` has
density `w ↦ ∫ q((w, y) ∘ e⁻¹) dy`, the integral over the other
coordinates. -/
theorem map_eval_withDensity {ι κ : Type*} [Fintype ι] [Fintype κ] (e : Unit ⊕ κ ≃ ι)
    {q : (ι → ℝ) → ℝ≥0∞} (hq : Measurable q) :
    (volume.withDensity q).map (fun y => y (e (Sum.inl ())))
      = volume.withDensity fun w => ∫⁻ y : κ → ℝ, q (Sum.elim (fun _ : Unit => w) y ∘ e.symm) := by
  have hΨ : MeasurePreserving (MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e) volume volume :=
    volume_measurePreserving_piCongrLeft (fun _ : ι => ℝ) e
  have hS : MeasurePreserving (MeasurableEquiv.sumPiEquivProdPi (fun _ : Unit ⊕ κ => ℝ))
      volume volume :=
    volume_measurePreserving_sumPiEquivProdPi _
  have hqΨ : Measurable (q ∘ MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e) :=
    hq.comp (MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e).measurable
  have hqΨS : Measurable (q ∘ MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e
      ∘ (MeasurableEquiv.sumPiEquivProdPi (fun _ : Unit ⊕ κ => ℝ)).symm) :=
    hqΨ.comp (MeasurableEquiv.sumPiEquivProdPi (fun _ : Unit ⊕ κ => ℝ)).symm.measurable
  -- the four steps
  have ha : (volume.withDensity q).map (MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e).symm
      = volume.withDensity (q ∘ MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e) := by
    rw [map_withDensity_measurableEquiv _ hΨ.symm hq, MeasurableEquiv.symm_symm]
  have hb : (volume.withDensity (q ∘ MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e)).map
        (MeasurableEquiv.sumPiEquivProdPi (fun _ : Unit ⊕ κ => ℝ))
      = volume.withDensity (q ∘ MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e
          ∘ (MeasurableEquiv.sumPiEquivProdPi (fun _ : Unit ⊕ κ => ℝ)).symm) :=
    map_withDensity_measurableEquiv _ hS hqΨ
  have hc : (volume.withDensity (q ∘ MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e
          ∘ (MeasurableEquiv.sumPiEquivProdPi (fun _ : Unit ⊕ κ => ℝ)).symm)).map Prod.fst
      = volume.withDensity fun u : Unit → ℝ => ∫⁻ y : κ → ℝ,
          (q ∘ MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e
            ∘ (MeasurableEquiv.sumPiEquivProdPi (fun _ : Unit ⊕ κ => ℝ)).symm) (u, y) := by
    rw [Measure.volume_eq_prod (Unit → ℝ) (κ → ℝ)]
    exact map_fst_withDensity_prod hqΨS
  have hm : Measurable fun w : ℝ => ∫⁻ y : κ → ℝ,
      (q ∘ MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e
        ∘ (MeasurableEquiv.sumPiEquivProdPi (fun _ : Unit ⊕ κ => ℝ)).symm)
        ((fun _ : Unit => w), y) := by
    refine Measurable.lintegral_prod_right' (f := fun x : ℝ × (κ → ℝ) =>
      (q ∘ MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e
        ∘ (MeasurableEquiv.sumPiEquivProdPi (fun _ : Unit ⊕ κ => ℝ)).symm)
        ((fun _ : Unit => x.1), x.2)) ?_
    exact hqΨS.comp (by fun_prop)
  have hd := map_unit_withDensity (m := fun u : Unit → ℝ => ∫⁻ y : κ → ℝ,
    (q ∘ MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e
      ∘ (MeasurableEquiv.sumPiEquivProdPi (fun _ : Unit ⊕ κ => ℝ)).symm) (u, y)) hm
  -- the coordinate as a composition
  have hcomp : (fun y : ι → ℝ => y (e (Sum.inl ())))
      = (fun u : Unit → ℝ => u ()) ∘ Prod.fst
        ∘ (MeasurableEquiv.sumPiEquivProdPi (fun _ : Unit ⊕ κ => ℝ))
        ∘ (MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e).symm := by
    funext y
    exact (piCongrLeft_symm_const_apply e y (Sum.inl ())).symm
  have hSm := (MeasurableEquiv.sumPiEquivProdPi (fun _ : Unit ⊕ κ => ℝ)).measurable
  have hΨsm := (MeasurableEquiv.piCongrLeft (fun _ : ι => ℝ) e).symm.measurable
  rw [hcomp, ← Measure.map_map (measurable_pi_apply ()) (measurable_fst.comp (hSm.comp hΨsm)),
    ← Measure.map_map measurable_fst (hSm.comp hΨsm), ← Measure.map_map hSm hΨsm,
    ha, hb, hc, hd]
  have hSs : ∀ (u : Unit → ℝ) (y : κ → ℝ),
      (MeasurableEquiv.sumPiEquivProdPi (fun _ : Unit ⊕ κ => ℝ)).symm (u, y) = Sum.elim u y :=
    fun u y => funext fun i => by cases i <;> rfl
  congr 1
  funext w
  simp only [Function.comp_apply, hSs, piCongrLeft_const_apply]

end StatFoundations
