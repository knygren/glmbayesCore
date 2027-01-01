module

public import Mathlib.Analysis.Convex.Function
public import Mathlib.Analysis.SpecialFunctions.Pow.NNReal
public import Mathlib.Analysis.SpecialFunctions.Exp
public import Mathlib.LinearAlgebra.Matrix.PosDef

/-!
# Log-concave functions and strongly log-concave densities

General definitions for Core 29 (and any later log-concave work):

* `LogConcaveFun f`: `f : E → [0, ∞]` with
  `f (t x + (1 - t) y) ≥ f x ^ t * f y ^ (1 - t)` for `0 < t < 1`. Zeros are
  allowed, as in Saumard and Wellner (2014) and in Stat-Lean's
  Prékopa–Leindler inequality, which uses the same form.
* `gaussKer P x = exp(-½ xᵀPx)`: the Gaussian kernel with precision `P`.
* `SLC P p`: `p = g · gaussKer P` with `g` log-concave and finite, the class
  `SLC₂(0, P⁻¹, d)` of Saumard and Wellner (2014), Definition 2.9, written
  with the precision `P` instead of the covariance.
* `StrongConvexWith K U`: `U` and `U - ½ xᵀKx` are convex (Core 29,
  Definition 2.6: `e^{-U}` is then `K`-strongly log-concave).
* `logConcaveFun_exp_neg`: `e^{-U}` is log-concave when `U` is convex.
* `convexOn_quadForm`: `x ↦ xᵀCx` is convex for `C ⪰ 0`;
  `convexOn_dotProduct`, `concaveOn_dotProduct`: linear functions are both.
* `slc_of_strongConvexWith`: if `U` is `K`-strongly convex, `e^{-U}` is in
  `SLC K`; `StrongConvexWith.add_affine`: adding an affine function keeps
  `K`-strong convexity (exponential tilts).

Nothing is assumed.
-/

@[expose] public section

open Matrix
open scoped ENNReal

namespace StatFoundations

section LogConcave

variable {E : Type*} [AddCommGroup E] [Module ℝ E]

/-- A function `f : E → [0, ∞]` is **log-concave** if
`f x ^ t * f y ^ (1 - t) ≤ f (t • x + (1 - t) • y)` for `0 < t < 1`. -/
def LogConcaveFun (f : E → ℝ≥0∞) : Prop :=
  ∀ x y : E, ∀ t : ℝ, 0 < t → t < 1 → f x ^ t * f y ^ (1 - t) ≤ f (t • x + (1 - t) • y)

/-- `e^{-U}` is log-concave when `U` is convex. -/
theorem logConcaveFun_exp_neg {U : E → ℝ} (hU : ConvexOn ℝ Set.univ U) :
    LogConcaveFun fun x => ENNReal.ofReal (Real.exp (-U x)) := by
  intro x y t ht0 ht1
  show ENNReal.ofReal (Real.exp (-U x)) ^ t * ENNReal.ofReal (Real.exp (-U y)) ^ (1 - t)
    ≤ ENNReal.ofReal (Real.exp (-U (t • x + (1 - t) • y)))
  have h1t : (0 : ℝ) ≤ 1 - t := by linarith
  have hc := hU.2 (Set.mem_univ x) (Set.mem_univ y) ht0.le h1t (by ring)
  simp only [smul_eq_mul] at hc
  rw [ENNReal.ofReal_rpow_of_nonneg (Real.exp_pos _).le ht0.le,
    ENNReal.ofReal_rpow_of_nonneg (Real.exp_pos _).le h1t, ← Real.exp_mul, ← Real.exp_mul,
    ← ENNReal.ofReal_mul (Real.exp_pos _).le, ← Real.exp_add]
  exact ENNReal.ofReal_le_ofReal (Real.exp_le_exp.2 (by linarith))

end LogConcave

variable {ι : Type*} [Fintype ι]

/-- The Gaussian kernel `exp(-½ xᵀPx)` with precision `P`. -/
noncomputable def gaussKer (P : Matrix ι ι ℝ) (x : ι → ℝ) : ℝ≥0∞ :=
  ENNReal.ofReal (Real.exp (-(1 / 2) * (x ⬝ᵥ (P *ᵥ x))))

/-- **Strongly log-concave densities, centred at 0** (Saumard and Wellner
2014, Definition 2.9, the class `SLC₂(0, P⁻¹, d)`): `p = g · exp(-½ xᵀPx)`
with `g` log-concave and finite. -/
def SLC (P : Matrix ι ι ℝ) (p : (ι → ℝ) → ℝ≥0∞) : Prop :=
  ∃ g : (ι → ℝ) → ℝ≥0∞, LogConcaveFun g ∧ (∀ x, g x ≠ ⊤) ∧ ∀ x, p x = g x * gaussKer P x

/-- **`K`-strong convexity** of a potential `U` (Core 29, Definition 2.6):
`U` and `x ↦ U x - ½ xᵀKx` are convex. Then `e^{-U}` is `K`-strongly
log-concave. No differentiability is required. -/
def StrongConvexWith (K : Matrix ι ι ℝ) (U : (ι → ℝ) → ℝ) : Prop :=
  ConvexOn ℝ Set.univ U ∧ ConvexOn ℝ Set.univ fun x => U x - 1 / 2 * (x ⬝ᵥ (K *ᵥ x))

/-- **Quadratic forms of positive semidefinite matrices are convex.** -/
theorem convexOn_quadForm {C : Matrix ι ι ℝ} (hC : C.PosSemidef) :
    ConvexOn ℝ Set.univ fun x : ι → ℝ => x ⬝ᵥ (C *ᵥ x) := by
  refine ⟨convex_univ, fun x _ y _ a b ha hb hab => ?_⟩
  have h : 0 ≤ (x - y) ⬝ᵥ (C *ᵥ (x - y)) := by
    simpa using hC.dotProduct_mulVec_nonneg (x - y)
  have e1 : (x - y) ⬝ᵥ (C *ᵥ (x - y))
      = x ⬝ᵥ (C *ᵥ x) - x ⬝ᵥ (C *ᵥ y) - y ⬝ᵥ (C *ᵥ x) + y ⬝ᵥ (C *ᵥ y) := by
    simp only [mulVec_sub, dotProduct_sub, sub_dotProduct]
    ring
  have e2 : (a • x + b • y) ⬝ᵥ (C *ᵥ (a • x + b • y))
      = a * a * (x ⬝ᵥ (C *ᵥ x)) + a * b * (x ⬝ᵥ (C *ᵥ y)) + a * b * (y ⬝ᵥ (C *ᵥ x))
        + b * b * (y ⬝ᵥ (C *ᵥ y)) := by
    simp only [mulVec_add, mulVec_smul, dotProduct_add, add_dotProduct, dotProduct_smul,
      smul_dotProduct, smul_eq_mul]
    ring
  simp only [smul_eq_mul]
  rw [e2]
  rw [e1] at h
  have key : a * (x ⬝ᵥ (C *ᵥ x)) + b * (y ⬝ᵥ (C *ᵥ y))
      - (a * a * (x ⬝ᵥ (C *ᵥ x)) + a * b * (x ⬝ᵥ (C *ᵥ y)) + a * b * (y ⬝ᵥ (C *ᵥ x))
        + b * b * (y ⬝ᵥ (C *ᵥ y)))
      = a * b * (x ⬝ᵥ (C *ᵥ x) - x ⬝ᵥ (C *ᵥ y) - y ⬝ᵥ (C *ᵥ x) + y ⬝ᵥ (C *ᵥ y)) := by
    have hb' : b = 1 - a := by linarith
    subst hb'
    ring
  linarith [mul_nonneg (mul_nonneg ha hb) h, key]

/-- Linear functions are convex. -/
theorem convexOn_dotProduct (w : ι → ℝ) : ConvexOn ℝ Set.univ fun x : ι → ℝ => w ⬝ᵥ x :=
  ⟨convex_univ, fun x _ y _ a b _ _ _ => by simp [dotProduct_add, dotProduct_smul]⟩

/-- Linear functions are concave. -/
theorem concaveOn_dotProduct (w : ι → ℝ) : ConcaveOn ℝ Set.univ fun x : ι → ℝ => w ⬝ᵥ x :=
  ⟨convex_univ, fun x _ y _ a b _ _ _ => by simp [dotProduct_add, dotProduct_smul]⟩

/-- **`K`-strongly convex potentials give `SLC K` densities**: `e^{-U}` is
`g · exp(-½ xᵀKx)` with `g = e^{-(U - ½ xᵀKx)}` log-concave and finite. -/
theorem slc_of_strongConvexWith {K : Matrix ι ι ℝ} {U : (ι → ℝ) → ℝ}
    (hU : StrongConvexWith K U) : SLC K fun x => ENNReal.ofReal (Real.exp (-U x)) := by
  refine ⟨fun x => ENNReal.ofReal (Real.exp (-(U x - 1 / 2 * (x ⬝ᵥ (K *ᵥ x))))),
    logConcaveFun_exp_neg hU.2, fun _ => ENNReal.ofReal_ne_top, fun x => ?_⟩
  rw [gaussKer, ← ENNReal.ofReal_mul (Real.exp_pos _).le, ← Real.exp_add]
  ring_nf

/-- **Tilts keep strong convexity**: `U + (c + wᵀx)` is `K`-strongly convex
when `U` is. -/
theorem StrongConvexWith.add_affine {K : Matrix ι ι ℝ} {U : (ι → ℝ) → ℝ}
    (h : StrongConvexWith K U) (c : ℝ) (w : ι → ℝ) :
    StrongConvexWith K fun x => U x + (c + w ⬝ᵥ x) := by
  have ha : ConvexOn ℝ Set.univ fun x : ι → ℝ => c + w ⬝ᵥ x :=
    (convexOn_const c convex_univ).add (convexOn_dotProduct w)
  refine ⟨(h.1.add ha).congr fun x _ => ?_, (h.2.add ha).congr fun x _ => ?_⟩
  · simp only [Pi.add_apply]
  · simp only [Pi.add_apply]
    ring

end StatFoundations
