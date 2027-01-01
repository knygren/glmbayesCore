module

public import StatFoundations.Analysis.LogConcave
public import StatFoundations.LinearAlgebra.Loewner
public import Mathlib.LinearAlgebra.Matrix.ToLin
public import Mathlib.LinearAlgebra.Pi

/-!
# Strongly log-concave densities under linear maps

How the class `SLC P` (Saumard and Wellner 2014, Definition 2.9, with the
precision `P`) behaves under the operations used to pass from a density to
the law of a linear projection:

* `LogConcaveFun.comp_linearMap`, `LogConcaveFun.const_mul`: log-concavity
  is kept by linear changes of variables and finite constant factors;
* `SLC.const_mul`: `c · p ∈ SLC P` for `p ∈ SLC P` and `c < ∞`;
* `SLC.comp_mulVec`: `y ↦ p(Sy) ∈ SLC(SᵀPS)`;
* `SLC.comp_equiv`: reindexing the coordinates reindexes the precision;
* `SLC1 κ f`: one-dimensional strong log-concavity, `f = g · e^{-κw²/2}`
  with `g` log-concave and finite; `SLC.toSLC1` converts `SLC` on
  `Unit → ℝ` to it.

Nothing is assumed.
-/

@[expose] public section

open Matrix
open scoped ENNReal

namespace StatFoundations

section General

variable {E F : Type*} [AddCommGroup E] [Module ℝ E] [AddCommGroup F] [Module ℝ F]

/-- Log-concavity is kept by linear changes of variables. -/
theorem LogConcaveFun.comp_linearMap {g : F → ℝ≥0∞} (hg : LogConcaveFun g) (L : E →ₗ[ℝ] F) :
    LogConcaveFun (g ∘ L) := by
  intro x y t ht0 ht1
  simp only [Function.comp_apply, map_add, map_smul]
  exact hg (L x) (L y) t ht0 ht1

/-- Log-concavity is kept by a finite constant factor. -/
theorem LogConcaveFun.const_mul {g : E → ℝ≥0∞} (hg : LogConcaveFun g) {c : ℝ≥0∞}
    (hc : c ≠ ⊤) : LogConcaveFun fun x => c * g x := by
  intro x y t ht0 ht1
  have h1t : (0 : ℝ) ≤ 1 - t := by linarith
  show (c * g x) ^ t * (c * g y) ^ (1 - t) ≤ c * g (t • x + (1 - t) • y)
  rw [ENNReal.mul_rpow_of_nonneg _ _ ht0.le, ENNReal.mul_rpow_of_nonneg _ _ h1t]
  rcases eq_or_ne c 0 with rfl | hc0
  · simp [ENNReal.zero_rpow_of_pos ht0]
  · calc c ^ t * g x ^ t * (c ^ (1 - t) * g y ^ (1 - t))
        = c ^ (t + (1 - t)) * (g x ^ t * g y ^ (1 - t)) := by
          rw [ENNReal.rpow_add _ _ hc0 hc]
          ring
      _ ≤ c * g (t • x + (1 - t) • y) := by
          rw [show t + (1 - t) = 1 by ring, ENNReal.rpow_one]
          gcongr
          exact hg x y t ht0 ht1

end General

variable {ι : Type*} [Fintype ι]

/-- A finite constant factor keeps `SLC P`. -/
theorem SLC.const_mul {P : Matrix ι ι ℝ} {p : (ι → ℝ) → ℝ≥0∞} (h : SLC P p) {c : ℝ≥0∞}
    (hc : c ≠ ⊤) : SLC P fun x => c * p x := by
  obtain ⟨g, hg, hgt, hp⟩ := h
  refine ⟨fun x => c * g x, hg.const_mul hc, fun x => ENNReal.mul_ne_top hc (hgt x),
    fun x => ?_⟩
  show c * p x = c * g x * gaussKer P x
  rw [hp, mul_assoc]

/-- **Linear change of variables:** if `p ∈ SLC P`, then `y ↦ p(Sy)` is in
`SLC(SᵀPS)`. -/
theorem SLC.comp_mulVec {ι' : Type*} [Fintype ι'] {P : Matrix ι ι ℝ} {p : (ι → ℝ) → ℝ≥0∞}
    (h : SLC P p) (S : Matrix ι ι' ℝ) : SLC (Sᵀ * P * S) fun y => p (S *ᵥ y) := by
  obtain ⟨g, hg, hgt, hp⟩ := h
  refine ⟨fun y => g (S *ᵥ y), hg.comp_linearMap S.mulVecLin, fun y => hgt _, fun y => ?_⟩
  show p (S *ᵥ y) = g (S *ᵥ y) * gaussKer (Sᵀ * P * S) y
  rw [hp, gaussKer, gaussKer, quad_rect]

lemma quad_comp_equiv {ι' : Type*} [Fintype ι'] (P : Matrix ι ι ℝ) (e : ι' ≃ ι) (z : ι' → ℝ) :
    (z ∘ e.symm) ⬝ᵥ (P *ᵥ (z ∘ e.symm)) = z ⬝ᵥ (P.submatrix e e *ᵥ z) := by
  rw [submatrix_mulVec_equiv, comp_equiv_symm_dotProduct]

/-- **Reindexing:** for `e : ι' ≃ ι`, if `p ∈ SLC P` then `z ↦ p(z ∘ e⁻¹)`
is in `SLC(P(e·, e·))`. -/
theorem SLC.comp_equiv {ι' : Type*} [Fintype ι'] {P : Matrix ι ι ℝ} {p : (ι → ℝ) → ℝ≥0∞}
    (h : SLC P p) (e : ι' ≃ ι) : SLC (P.submatrix e e) fun z => p (z ∘ e.symm) := by
  obtain ⟨g, hg, hgt, hp⟩ := h
  refine ⟨fun z => g (z ∘ e.symm), hg.comp_linearMap (LinearMap.funLeft ℝ ℝ e.symm),
    fun z => hgt _, fun z => ?_⟩
  show p (z ∘ e.symm) = g (z ∘ e.symm) * gaussKer (P.submatrix e e) z
  rw [hp, gaussKer, gaussKer, quad_comp_equiv]

/-- **One-dimensional strong log-concavity:** `f = g · e^{-κw²/2}` with `g`
log-concave and finite (`SLC₂(0, 1/κ, 1)`). -/
def SLC1 (κ : ℝ) (f : ℝ → ℝ≥0∞) : Prop :=
  ∃ g : ℝ → ℝ≥0∞, LogConcaveFun g ∧ (∀ w, g w ≠ ⊤) ∧
    ∀ w, f w = g w * ENNReal.ofReal (Real.exp (-(κ / 2) * w ^ 2))

/-- `SLC` on `Unit → ℝ` is `SLC1` on `ℝ`. -/
theorem SLC.toSLC1 {P : Matrix Unit Unit ℝ} {p : (Unit → ℝ) → ℝ≥0∞} (h : SLC P p) :
    SLC1 (P () ()) fun w => p fun _ => w := by
  obtain ⟨g, hg, hgt, hp⟩ := h
  refine ⟨fun w => g fun _ => w, hg.comp_linearMap (LinearMap.pi fun _ : Unit => LinearMap.id),
    fun w => hgt _, fun w => ?_⟩
  have e : (fun _ : Unit => w) ⬝ᵥ (P *ᵥ fun _ => w) = P () () * w ^ 2 := by
    simp only [dotProduct, mulVec, Fintype.sum_unique, PUnit.default_eq_unit]
    ring
  show p (fun _ => w) = g (fun _ => w) * ENNReal.ofReal (Real.exp (-(P () () / 2) * w ^ 2))
  rw [hp, gaussKer, e, show -(1 / 2) * (P () () * w ^ 2) = -(P () () / 2) * w ^ 2 by ring]

end StatFoundations
