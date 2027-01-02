module

public import TwoBlockGibbs.LogConcaveGroups.Defs
public import StatFoundations.Analysis.ConvexSmooth

/-!
# Core 29, Lemma 2.8: smoothness from UB

**Lemma 2.8.** Under LC and UB, each `ℓᵢ` is differentiable, `∇ℓᵢ` is
globally Lipschitz with constant `λ_max(C_{i,max})`, and
`-∇²ℓᵢ ⪯ C_{i,max}` almost everywhere.

**As stated here** (`lemma2_8`). `L` is any number with
`dᵀC_{i,max}d ≤ L dᵀd` for all `d`; `λ_max(C_{i,max})` is the least such.
Norms are Euclidean, written with `⬝ᵥ`. The Lipschitz bound is stated
squared. The almost-everywhere Hessian bound is stated in two parts: the
gradient is differentiable almost everywhere (Rademacher), and at every point
where it is differentiable, with derivative `D`, `0 ≤ -vᵀDv ≤ vᵀC_{i,max}v`.
The second part holds at every such point, not only almost everywhere.

**Proof.** `StatFoundations.Analysis.ConvexSmooth`, applied to
`f = -ℓᵢ`, which is convex by LC and has `q_C - f = ℓᵢ + ½bᵀCb` convex by
UB. Steps 1 and 3 are the paper's. Step 2 does not use E6 (Rockafellar,
Corollary 25.5.1) or E7 (Nesterov, Theorem 2.1.5): the Lipschitz bound is
proved from the two-sided sandwich inequality at every point, which gives
cocoercivity directly.
-/

@[expose] public section

open Matrix MeasureTheory StatFoundations

namespace TwoBlockGibbs.LogConcaveGroups

variable {q : ℕ}

/-- **Core 29, Lemma 2.8 for one likelihood.** A concave `ℓ` with a curvature
ceiling `C`, `C ⪯ L I`. -/
theorem smooth_of_ceiling {ℓ : (Fin q → ℝ) → ℝ} {C : Matrix (Fin q) (Fin q) ℝ}
    (hℓ : ConcaveOn ℝ Set.univ ℓ) (hC : CurvCeiling C ℓ) {L : ℝ} (hL0 : 0 ≤ L)
    (hL : ∀ d, d ⬝ᵥ (C *ᵥ d) ≤ L * (d ⬝ᵥ d)) :
    ∃ G : (Fin q → ℝ) → (Fin q → ℝ),
      (∀ b, HasFDerivAt ℓ (dotL (G b)) b) ∧
      (∀ b b', (G b' - G b) ⬝ᵥ (G b' - G b) ≤ L ^ 2 * ((b' - b) ⬝ᵥ (b' - b))) ∧
      (∀ᵐ b, DifferentiableAt ℝ G b) ∧
      (∀ b (D : (Fin q → ℝ) →L[ℝ] (Fin q → ℝ)), HasFDerivAt G D b →
        ∀ v, 0 ≤ -(v ⬝ᵥ D v) ∧ -(v ⬝ᵥ D v) ≤ v ⬝ᵥ (C *ᵥ v)) := by
  set f : (Fin q → ℝ) → ℝ := fun b => -ℓ b with hf
  have hfc : ConvexOn ℝ Set.univ f := hℓ.neg
  have hh : ConvexOn ℝ Set.univ fun b => qf C b - f b := by
    convert hC.2 using 1
    funext b
    simp only [qf, hf]
    ring
  choose g hg using sandwich_of_ceiling hfc hh
  have hS : ∀ x d, g x ⬝ᵥ d ≤ f (x + d) - f x ∧ f (x + d) - f x - g x ⬝ᵥ d ≤ qf C d := hg
  refine ⟨fun b => -g b, fun b => ?_, fun b b' => ?_, ?_, fun b D hD v => ?_⟩
  · have h := (hasFDerivAt_of_sandwich (hS b)).neg
    rw [← dotL_neg] at h
    convert h using 1
    funext x
    simp [hf]
  · have h := lipschitz_sq_of_sandwich hL0 hS hL b b'
    have e : (-g b' - -g b) ⬝ᵥ (-g b' - -g b) = (g b' - g b) ⬝ᵥ (g b' - g b) := by
      rw [show -g b' - -g b = -(g b' - g b) by abel, neg_dotProduct, dotProduct_neg, neg_neg]
    rw [e]; exact h
  · have h := lipschitz_sq_of_sandwich hL0 hS hL
    filter_upwards [ae_differentiableAt_of_lipschitz_sq hL0 fun x y => h x y] with b hb
    exact hb.neg
  · have hD' : HasFDerivAt g (-D) b := by simpa using hD.neg
    have h := hessian_bound_of_sandwich hS hD' v
    simp only [FunLike.coe_neg, Pi.neg_apply, dotProduct_neg] at h
    exact h

namespace Model

variable {J p : ℕ} (M : Model J p q)

/-- **Core 29, Lemma 2.8 (smoothness from UB).** Under LC and UB, with
`C_{i,max} ⪯ L I`: `ℓᵢ` is differentiable with gradient `Gᵢ`;
`‖Gᵢ b' - Gᵢ b‖ ≤ L ‖b' - b‖`; `Gᵢ` is differentiable almost everywhere; and
where it is, `0 ≤ -∇²ℓᵢ ⪯ C_{i,max}`. -/
theorem lemma2_8 (hLC : M.LC) {Cmin Cmax : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hUB : M.UB Cmin Cmax) (i : Fin J) {L : ℝ} (hL0 : 0 ≤ L)
    (hL : ∀ d, d ⬝ᵥ (Cmax i *ᵥ d) ≤ L * (d ⬝ᵥ d)) :
    ∃ G : (Fin q → ℝ) → (Fin q → ℝ),
      (∀ b, HasFDerivAt (M.ell i) (dotL (G b)) b) ∧
      (∀ b b', (G b' - G b) ⬝ᵥ (G b' - G b) ≤ L ^ 2 * ((b' - b) ⬝ᵥ (b' - b))) ∧
      (∀ᵐ b, DifferentiableAt ℝ G b) ∧
      (∀ b (D : (Fin q → ℝ) →L[ℝ] (Fin q → ℝ)), HasFDerivAt G D b →
        ∀ v, 0 ≤ -(v ⬝ᵥ D v) ∧ -(v ⬝ᵥ D v) ≤ v ⬝ᵥ (Cmax i *ᵥ v)) :=
  smooth_of_ceiling (hLC i) (hUB i).1 hL0 hL

end Model

end TwoBlockGibbs.LogConcaveGroups
