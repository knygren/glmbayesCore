module

public import Mathlib.MeasureTheory.Integral.Pi
public import Mathlib.MeasureTheory.Constructions.Pi
public import Mathlib.MeasureTheory.Measure.WithDensity
public import Mathlib.MeasureTheory.Integral.Bochner.Basic

/-!
# Product densities on finite products

* `lintegral_pi_prod`: `∫ Πᵢ fᵢ(xᵢ) d(Πᵢ μᵢ) = Πᵢ ∫ fᵢ dμᵢ` for finite-valued
  `fᵢ` with finite integrals (from Mathlib's Bochner version,
  `integral_fintype_prod_eq_prod`).
* `withDensity_pi`: `(Πᵢ μᵢ).withDensity (Πᵢ fᵢ(xᵢ)) = Πᵢ (μᵢ.withDensity fᵢ)`.

Used for Core 29's block 1: given `γ`, the group effects are independent,
`Πᵢ fᵢ(· | γ)`.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace StatFoundations

variable {ι : Type*} [Fintype ι] {X : ι → Type*} [∀ i, MeasurableSpace (X i)]
  {μ : ∀ i, Measure (X i)} [∀ i, SigmaFinite (μ i)]

/-- **Fubini for products**, nonnegative finite-valued version. -/
theorem lintegral_pi_prod {f : ∀ i, X i → ℝ≥0∞} (hf : ∀ i, Measurable (f i))
    (hfin : ∀ i x, f i x ≠ ⊤) (hint : ∀ i, ∫⁻ x, f i x ∂μ i ≠ ⊤) :
    ∫⁻ x, ∏ i, f i (x i) ∂Measure.pi μ = ∏ i, ∫⁻ x, f i x ∂μ i := by
  have hg : ∀ i, Integrable (fun y => (f i y).toReal) (μ i) := fun i =>
    integrable_toReal_of_lintegral_ne_top (hf i).aemeasurable (hint i)
  have hprod : Integrable (fun x : ∀ i, X i => ∏ i, (f i (x i)).toReal) (Measure.pi μ) :=
    Integrable.fintype_prod_dep (f := fun i y => (f i y).toReal) hg
  have e1 : ∀ x : ∀ i, X i, ∏ i, f i (x i) = ENNReal.ofReal (∏ i, (f i (x i)).toReal) :=
    fun x => by
      rw [ENNReal.ofReal_prod_of_nonneg (fun i _ => ENNReal.toReal_nonneg)]
      exact Finset.prod_congr rfl fun i _ => (ENNReal.ofReal_toReal (hfin i (x i))).symm
  have e2 : ∀ i, ∫⁻ y, f i y ∂μ i = ENNReal.ofReal (∫ y, (f i y).toReal ∂μ i) := fun i => by
    rw [ofReal_integral_eq_lintegral_ofReal (hg i) (ae_of_all _ fun _ => ENNReal.toReal_nonneg)]
    exact lintegral_congr fun y => (ENNReal.ofReal_toReal (hfin i y)).symm
  rw [lintegral_congr e1, ← ofReal_integral_eq_lintegral_ofReal hprod
      (ae_of_all _ fun x => Finset.prod_nonneg fun i _ => ENNReal.toReal_nonneg),
    integral_fintype_prod_eq_prod (fun i y => (f i y).toReal),
    ENNReal.ofReal_prod_of_nonneg (fun i _ => integral_nonneg fun _ => ENNReal.toReal_nonneg)]
  exact Finset.prod_congr rfl fun i _ => (e2 i).symm

/-- **Product densities.** `(Πᵢ μᵢ).withDensity (x ↦ Πᵢ fᵢ(xᵢ)) = Πᵢ μᵢ.withDensity fᵢ`. -/
theorem withDensity_pi {f : ∀ i, X i → ℝ≥0∞} (hf : ∀ i, Measurable (f i))
    (hfin : ∀ i x, f i x ≠ ⊤) (hint : ∀ i, ∫⁻ x, f i x ∂μ i ≠ ⊤)
    [∀ i, SigmaFinite ((μ i).withDensity (f i))] :
    (Measure.pi μ).withDensity (fun x => ∏ i, f i (x i))
      = Measure.pi fun i => (μ i).withDensity (f i) := by
  classical
  refine (Measure.pi_eq fun s hs => ?_).symm
  rw [withDensity_apply _ (MeasurableSet.univ_pi hs), ← lintegral_indicator (MeasurableSet.univ_pi hs)]
  have e : (univ.pi s).indicator (fun x => ∏ i, f i (x i)) = fun x => ∏ i, (s i).indicator (f i) (x i) := by
    funext x
    by_cases hx : x ∈ univ.pi s
    · rw [indicator_of_mem hx]
      exact Finset.prod_congr rfl fun i _ => (indicator_of_mem (hx i (mem_univ i)) _).symm
    · rw [indicator_of_notMem hx]
      simp only [mem_pi, mem_univ, true_implies, not_forall] at hx
      obtain ⟨i, hi⟩ := hx
      exact (Finset.prod_eq_zero (Finset.mem_univ i) (indicator_of_notMem hi _)).symm
  rw [e, lintegral_pi_prod (fun i => (hf i).indicator (hs i))
      (fun i x => by
        by_cases h : x ∈ s i
        · rw [indicator_of_mem h]; exact hfin i x
        · rw [indicator_of_notMem h]; exact ENNReal.zero_ne_top)
      (fun i => ne_top_of_le_ne_top (hint i) (lintegral_mono fun x => indicator_le_self _ _ x))]
  exact Finset.prod_congr rfl fun i _ => by
    rw [lintegral_indicator (hs i), withDensity_apply _ (hs i)]

end StatFoundations
