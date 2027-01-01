module

public import Mathlib.Analysis.Convex.Deriv

/-!
# Tangent lines of concave functions

* `ConcaveOn.le_tangent`: a concave function on `ℝ` lies below each of its
  tangent lines, `f x ≤ f a + f'(a) (x - a)`.

Nothing is assumed; this is Mathlib's slope–derivative comparison for concave
functions rearranged.
-/

@[expose] public section

namespace StatFoundations

/-- A concave function on `ℝ` lies below its tangent at any point where it is
differentiable. -/
theorem ConcaveOn.le_tangent {f : ℝ → ℝ} (hf : ConcaveOn ℝ Set.univ f) {a f' : ℝ}
    (hd : HasDerivAt f f' a) (x : ℝ) : f x ≤ f a + f' * (x - a) := by
  rcases lt_trichotomy x a with h | rfl | h
  · have hs := hf.le_slope_of_hasDerivAt (Set.mem_univ x) (Set.mem_univ a) h hd
    rw [slope_def_field, le_div_iff₀ (sub_pos.2 h)] at hs
    nlinarith
  · simp
  · have hs := hf.slope_le_of_hasDerivAt (Set.mem_univ a) (Set.mem_univ x) h hd
    rw [slope_def_field, div_le_iff₀ (sub_pos.2 h)] at hs
    nlinarith

end StatFoundations
