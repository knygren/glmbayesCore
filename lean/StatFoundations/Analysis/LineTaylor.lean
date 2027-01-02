module

public import Mathlib.Analysis.Calculus.MeanValue
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Comp
public import Mathlib.Analysis.Calculus.FDeriv.Basic
public import Mathlib.Analysis.Convex.Deriv

/-!
# One-dimensional Taylor bounds from derivative bounds

* `sub_le_of_hasDerivAt_le`: if `f' ≤ g'` on `[0, ∞)`, then
  `f t - f 0 ≤ g t - g 0` for `t ≥ 0`.
* `taylor2_upper`, `taylor2_lower`: if `f' s ≤ f' 0 + s c` (resp. `≥ … - s c`)
  for `s ≥ 0`, then `f t - f 0 - t f'(0) ≤ c t²/2` (resp. `≥ -c t²/2`).
* `taylor3_upper`: if `f'' s ≤ f'' 0 + s c` for `s ≥ 0`, then
  `f t ≤ f 0 + t f'(0) + t² f''(0)/2 + c t³/6`.

No continuity of the highest derivative is needed: the bounds are proved by
monotonicity.

Nothing is assumed.
-/

@[expose] public section

open Set

namespace StatFoundations

theorem sub_le_of_hasDerivAt_le {f g f' g' : ℝ → ℝ} (hf : ∀ s, HasDerivAt f (f' s) s)
    (hg : ∀ s, HasDerivAt g (g' s) s) (hle : ∀ s, 0 ≤ s → f' s ≤ g' s) {t : ℝ} (ht : 0 ≤ t) :
    f t - f 0 ≤ g t - g 0 := by
  have hd : ∀ s, HasDerivAt (fun s => g s - f s) (g' s - f' s) s := fun s => (hg s).sub (hf s)
  have hmono : MonotoneOn (fun s => g s - f s) (Ici 0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ici 0) ?_ ?_ ?_
    · exact (continuous_iff_continuousAt.2 fun s => (hd s).continuousAt).continuousOn
    · exact fun s _ => (hd s).differentiableAt.differentiableWithinAt
    · intro s hs
      rw [interior_Ici] at hs
      rw [(hd s).deriv]
      linarith [hle s (le_of_lt hs)]
  have h := hmono (mem_Ici.2 le_rfl) (mem_Ici.2 ht) ht
  simp only at h
  linarith

/-- The derivative of `a s + b s² + c s³`. -/
theorem hasDerivAt_cubic (a b c s : ℝ) :
    HasDerivAt (fun x => a * x + b * (x * x) + c * (x * (x * x)))
      (a + 2 * b * s + 3 * c * (s * s)) s := by
  have h1 := (hasDerivAt_id' s).const_mul a
  have h2 : HasDerivAt (fun x : ℝ => x * x) (1 * s + s * 1) s :=
    (hasDerivAt_id' s).mul (hasDerivAt_id' s)
  have h3 : HasDerivAt (fun x : ℝ => x * (x * x)) (1 * (s * s) + s * (1 * s + s * 1)) s :=
    (hasDerivAt_id' s).mul h2
  refine ((h1.add (h2.const_mul b)).add (h3.const_mul c)).congr_deriv ?_
  ring

theorem taylor2_upper {f f' : ℝ → ℝ} {c : ℝ} (hf : ∀ s, HasDerivAt f (f' s) s)
    (hb : ∀ s, 0 ≤ s → f' s ≤ f' 0 + s * c) {t : ℝ} (ht : 0 ≤ t) :
    f t - f 0 - t * f' 0 ≤ c / 2 * (t * t) := by
  have h := sub_le_of_hasDerivAt_le hf (hasDerivAt_cubic (f' 0) (c / 2) 0)
    (fun s hs => by linarith [hb s hs]) ht
  simp only [mul_zero, add_zero, zero_mul] at h
  linarith

theorem taylor2_lower {f f' : ℝ → ℝ} {c : ℝ} (hf : ∀ s, HasDerivAt f (f' s) s)
    (hb : ∀ s, 0 ≤ s → f' 0 - s * c ≤ f' s) {t : ℝ} (ht : 0 ≤ t) :
    -(c / 2 * (t * t)) ≤ f t - f 0 - t * f' 0 := by
  have h := sub_le_of_hasDerivAt_le (hasDerivAt_cubic (f' 0) (-(c / 2)) 0) hf
    (fun s hs => by linarith [hb s hs]) ht
  simp only [mul_zero, add_zero, zero_mul] at h
  linarith

theorem taylor3_upper {f f' f'' : ℝ → ℝ} {c : ℝ} (hf : ∀ s, HasDerivAt f (f' s) s)
    (hf' : ∀ s, HasDerivAt f' (f'' s) s) (hb : ∀ s, 0 ≤ s → f'' s ≤ f'' 0 + s * c) {t : ℝ}
    (ht : 0 ≤ t) :
    f t ≤ f 0 + t * f' 0 + f'' 0 / 2 * (t * t) + c / 6 * (t * (t * t)) := by
  have h1 : ∀ s, 0 ≤ s → f' s ≤ f' 0 + f'' 0 * s + c / 2 * (s * s) := fun s hs => by
    have := taylor2_upper hf' hb hs
    linarith
  have h := sub_le_of_hasDerivAt_le hf (hasDerivAt_cubic (f' 0) (f'' 0 / 2) (c / 6))
    (fun s hs => by linarith [h1 s hs]) ht
  simp only [mul_zero, add_zero] at h
  linarith

end StatFoundations
