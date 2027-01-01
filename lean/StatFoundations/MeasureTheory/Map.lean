module

public import Mathlib.MeasureTheory.Measure.WithDensity
public import Mathlib.MeasureTheory.Integral.Lebesgue.Map

/-!
# Images of measures with densities

* `map_withDensity_comp`: if `Φ` is measurable, the image of `(g ∘ Φ) · μ`
  under `Φ` is `g · (Φ # μ)`. With `Φ # μ = c · Lebesgue` (a linear or
  affine change of variables), this moves a density from one set of
  coordinates to another.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace StatFoundations

/-- **Moving a density through a map.** `Φ # ((g ∘ Φ) · μ) = g · (Φ # μ)`. -/
theorem map_withDensity_comp {α β : Type*} [MeasurableSpace α] [MeasurableSpace β]
    {μ : Measure α} {Φ : α → β} (hΦ : Measurable Φ) {g : β → ℝ≥0∞} (hg : Measurable g) :
    (μ.withDensity (g ∘ Φ)).map Φ = (μ.map Φ).withDensity g := by
  ext s hs
  rw [Measure.map_apply hΦ hs, withDensity_apply _ (hΦ hs), withDensity_apply _ hs,
    setLIntegral_map hs hg hΦ]
  rfl

end StatFoundations
