module

public import StatFoundations.Analysis.LogPartition
public import Mathlib.Analysis.LocallyConvex.Separation
public import Mathlib.Analysis.Convex.Continuous
public import Mathlib.Analysis.Calculus.Rademacher
public import Mathlib.Analysis.Calculus.Deriv.Slope
public import Mathlib.Analysis.Calculus.Deriv.Comp
public import Mathlib.Analysis.SpecialFunctions.Sqrt
public import Mathlib.Algebra.QuadraticDiscriminant

/-!
# Convex functions with a quadratic ceiling

Let `f : ℝⁿ → ℝ` be convex and let `C` be a matrix such that
`h = q_C - f` is convex, where `q_C(b) = ½ bᵀCb`. This file proves:

* `ConvexOn.exists_subgradient`: a convex function on a finite-dimensional
  space has a subgradient at every point (Hahn–Banach on the strict
  epigraph), and its coordinate form `ConvexOn.exists_subgradient_dot`.
* `sandwich_of_ceiling`: `f` is differentiable at every point, with
  gradient `g` satisfying `0 ≤ f(x + d) - f(x) - gᵀd ≤ q_C(d)`.
* `cocoercive_of_sandwich`: if also `dᵀCd ≤ L dᵀd`, the gradient `G` is
  `1/L`-cocoercive, `‖G y - G x‖² ≤ L ⟨G y - G x, y - x⟩`, hence
  `L`-Lipschitz (`lipschitz_sq_of_sandwich`).
* `hessian_bound_of_sandwich`: wherever `G` is differentiable with
  derivative `D`, `0 ≤ vᵀDv ≤ vᵀCv`.
* `ae_differentiableAt_of_lipschitz_sq`: `G` is differentiable almost
  everywhere (Rademacher's theorem).

This is Core 29's Lemma 2.8 for a general convex function. The proof does
not go through Rockafellar's Corollary 25.5.1 (E6) or Nesterov's Theorem
2.1.5 (E7): the Lipschitz bound comes from the sandwich inequality at every
point by the usual descent-step argument, which needs no continuity of the
gradient.

Euclidean quantities are written with `⬝ᵥ`, since the norm on `ι → ℝ` is the
sup norm.
-/

@[expose] public section

open Set Filter Matrix Topology Asymptotics MeasureTheory

namespace StatFoundations

/-! ### Subgradients -/

/-- **Existence of subgradients.** A convex function on a finite-dimensional
real normed space has a subgradient at every point. -/
theorem ConvexOn.exists_subgradient {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [FiniteDimensional ℝ E] {f : E → ℝ} (hf : ConvexOn ℝ univ f) (x : E) :
    ∃ φ : E →L[ℝ] ℝ, ∀ y, f x + φ (y - x) ≤ f y := by
  have hc : Continuous f := continuousOn_univ.mp (hf.continuousOn isOpen_univ)
  set s : Set (E × ℝ) := {p | f p.1 < p.2} with hs_def
  have hso : IsOpen s := isOpen_lt (hc.comp continuous_fst) continuous_snd
  have hsc : Convex ℝ s := by
    intro p hp r hr a b ha hb hab
    have hp' : f p.1 < p.2 := hp
    have hr' : f r.1 < r.2 := hr
    show f (a • p + b • r).1 < (a • p + b • r).2
    simp only [Prod.fst_add, Prod.smul_fst, Prod.snd_add, Prod.smul_snd, smul_eq_mul]
    have hcv := hf.2 (mem_univ p.1) (mem_univ r.1) ha hb hab
    simp only [smul_eq_mul] at hcv
    refine lt_of_le_of_lt hcv ?_
    rcases ha.eq_or_lt with h0 | ha'
    · have hb1 : b = 1 := by linarith
      subst hb1
      rw [← h0]
      linarith
    · nlinarith [mul_lt_mul_of_pos_left hp' ha', mul_le_mul_of_nonneg_left hr'.le hb]
  have hx : ((x, f x) : E × ℝ) ∉ s := fun h => lt_irrefl (f x) h
  obtain ⟨Φ, hΦ⟩ := geometric_hahn_banach_open_point hsc hso hx
  have hdec : ∀ (y : E) (t : ℝ), Φ (y, t) = Φ (y, 0) + t * Φ (0, 1) := by
    intro y t
    have e : ((y, t) : E × ℝ) = (y, 0) + t • ((0 : E), (1 : ℝ)) := by
      ext <;> simp
    rw [e, map_add, map_smul, smul_eq_mul]
  set c := Φ (0, 1)
  have hc0 : c < 0 := by
    have h := hΦ (x, f x + 1) (show f x < f x + 1 by linarith)
    rw [hdec x (f x + 1), hdec x (f x)] at h
    nlinarith
  have key : ∀ y, Φ (y, 0) + f y * c ≤ Φ (x, 0) + f x * c := by
    intro y
    by_contra hlt
    push Not at hlt
    set δ := Φ (y, 0) + f y * c - (Φ (x, 0) + f x * c) with hδ
    have hδ0 : 0 < δ := by linarith
    set ε := -δ / (2 * c) with hε
    have hε0 : 0 < ε := div_pos_iff.mpr (Or.inr ⟨by linarith, by linarith⟩)
    have hεc : ε * c = -(δ / 2) := by
      rw [hε, div_mul_eq_mul_div, div_eq_iff (mul_ne_zero two_ne_zero hc0.ne)]
      ring
    have h := hΦ (y, f y + ε) (show f y < f y + ε by linarith)
    rw [hdec y (f y + ε), hdec x (f x)] at h
    have : (f y + ε) * c = f y * c - δ / 2 := by rw [add_mul, hεc]; ring
    rw [this] at h
    linarith
  refine ⟨(-c⁻¹) • Φ.comp (ContinuousLinearMap.inl ℝ E ℝ), fun y => ?_⟩
  have hsub : Φ (y - x, 0) = Φ (y, 0) - Φ (x, 0) := by
    rw [← map_sub]; congr 1; ext <;> simp
  change f x + -c⁻¹ * Φ (y - x, 0) ≤ f y
  rw [hsub]
  have hu : 0 < -c⁻¹ := by
    have h := inv_pos.mpr (show 0 < -c by linarith)
    rwa [inv_neg] at h
  have hcu : c * -c⁻¹ = -1 := by rw [mul_neg, mul_inv_cancel₀ hc0.ne]
  have h1 : Φ (y, 0) - Φ (x, 0) ≤ c * (f x - f y) := by linarith [key y]
  have h2 := mul_le_mul_of_nonneg_left h1 hu.le
  have h3 : -c⁻¹ * (c * (f x - f y)) = -(f x - f y) := by
    rw [← mul_assoc, mul_comm (-c⁻¹) c, hcu]; ring
  linarith

/-- Every continuous linear functional on `ι → ℝ` is a dot product. -/
theorem clm_eq_dot {ι : Type*} [Fintype ι] [DecidableEq ι] (φ : (ι → ℝ) →L[ℝ] ℝ)
    (v : ι → ℝ) :
    φ v = (fun i => φ (fun j => if i = j then (1 : ℝ) else 0)) ⬝ᵥ v := by
  conv_lhs => rw [pi_eq_sum_univ v]
  rw [map_sum, dotProduct]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [map_smul, smul_eq_mul, mul_comm]

/-- **Subgradients in coordinates.** -/
theorem ConvexOn.exists_subgradient_dot {ι : Type*} [Fintype ι] {f : (ι → ℝ) → ℝ}
    (hf : ConvexOn ℝ univ f) (x : ι → ℝ) :
    ∃ g : ι → ℝ, ∀ y, f x + g ⬝ᵥ (y - x) ≤ f y := by
  classical
  obtain ⟨φ, hφ⟩ := ConvexOn.exists_subgradient hf x
  exact ⟨fun i => φ (fun j => if i = j then (1 : ℝ) else 0),
    fun y => by rw [← clm_eq_dot]; exact hφ y⟩

/-! ### Quadratic forms -/

variable {ι : Type*} [Fintype ι]

/-- `q_C(b) = ½ bᵀCb`. -/
noncomputable def qf (C : Matrix ι ι ℝ) (b : ι → ℝ) : ℝ := 1 / 2 * (b ⬝ᵥ (C *ᵥ b))

theorem qf_add (C : Matrix ι ι ℝ) (x d : ι → ℝ) :
    qf C (x + d) = qf C x + ((1 / 2 : ℝ) • (C *ᵥ x + x ᵥ* C)) ⬝ᵥ d + qf C d := by
  have e1 : x ⬝ᵥ (C *ᵥ d) = (x ᵥ* C) ⬝ᵥ d := dotProduct_mulVec x C d
  have e2 : d ⬝ᵥ (C *ᵥ x) = (C *ᵥ x) ⬝ᵥ d := dotProduct_comm _ _
  simp only [qf, mulVec_add, dotProduct_add, add_dotProduct, smul_dotProduct, smul_eq_mul]
  rw [e1, e2]
  ring

theorem qf_smul (C : Matrix ι ι ℝ) (a : ℝ) (v : ι → ℝ) : qf C (a • v) = a ^ 2 * qf C v := by
  simp only [qf, mulVec_smul, smul_dotProduct, dotProduct_smul, smul_eq_mul]
  ring

theorem qf_neg (C : Matrix ι ι ℝ) (v : ι → ℝ) : qf C (-v) = qf C v := by
  simp [qf, mulVec_neg]

theorem dot_self_nonneg' (v : ι → ℝ) : 0 ≤ v ⬝ᵥ v :=
  Finset.sum_nonneg fun i _ => mul_self_nonneg (v i)

/-- `|dᵀCd| ≤ (Σᵢⱼ |Cᵢⱼ|) ‖d‖²` in the sup norm. -/
theorem abs_quad_le (C : Matrix ι ι ℝ) (d : ι → ℝ) :
    |d ⬝ᵥ (C *ᵥ d)| ≤ (∑ i, ∑ j, |C i j|) * ‖d‖ ^ 2 := by
  have hd : ∀ i, |d i| ≤ ‖d‖ := fun i => by
    simpa [Real.norm_eq_abs] using norm_le_pi_norm d i
  rw [show d ⬝ᵥ (C *ᵥ d) = ∑ i, ∑ j, d i * (C i j * d j) by
    simp [dotProduct, mulVec, Finset.mul_sum]]
  calc |∑ i, ∑ j, d i * (C i j * d j)| ≤ ∑ i, ∑ j, |d i * (C i j * d j)| :=
        (Finset.abs_sum_le_sum_abs _ _).trans
          (Finset.sum_le_sum fun i _ => Finset.abs_sum_le_sum_abs _ _)
    _ ≤ ∑ i, ∑ j, |C i j| * ‖d‖ ^ 2 := Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => by
        rw [abs_mul, abs_mul]
        refine (mul_le_mul (hd i) (mul_le_mul_of_nonneg_left (hd j) (abs_nonneg _))
          (by positivity) (norm_nonneg _)).trans_eq ?_
        ring
    _ = (∑ i, ∑ j, |C i j|) * ‖d‖ ^ 2 := by simp only [Finset.sum_mul]

/-- Cauchy–Schwarz for the dot product on `ι → ℝ`. -/
theorem dot_sq_le_dot_mul_dot (w d : ι → ℝ) : (w ⬝ᵥ d) ^ 2 ≤ (w ⬝ᵥ w) * (d ⬝ᵥ d) := by
  have h : ∀ s : ℝ, 0 ≤ (d ⬝ᵥ d) * (s * s) + (-2 * (w ⬝ᵥ d)) * s + (w ⬝ᵥ w) := by
    intro s
    have h0 := dot_self_nonneg' (w - s • d)
    have e : (w - s • d) ⬝ᵥ (w - s • d)
        = (d ⬝ᵥ d) * (s * s) + (-2 * (w ⬝ᵥ d)) * s + (w ⬝ᵥ w) := by
      simp only [sub_dotProduct, dotProduct_sub, smul_dotProduct, dotProduct_smul, smul_eq_mul,
        dotProduct_comm d w]
      ring
    linarith
  have := discrim_le_zero h
  unfold discrim at this
  nlinarith

/-! ### The sandwich inequality -/

/-- **Differentiability from a quadratic ceiling (Core 29, Lemma 2.8, step 1).**
If `f` and `q_C - f` are convex, then at every `x` there is a `g` with
`gᵀd ≤ f(x + d) - f(x)` and `f(x + d) - f(x) - gᵀd ≤ q_C(d)` for all `d`. -/
theorem sandwich_of_ceiling {f : (ι → ℝ) → ℝ} {C : Matrix ι ι ℝ} (hf : ConvexOn ℝ univ f)
    (hh : ConvexOn ℝ univ fun b => qf C b - f b) (x : ι → ℝ) :
    ∃ g : ι → ℝ, ∀ d, g ⬝ᵥ d ≤ f (x + d) - f x ∧ f (x + d) - f x - g ⬝ᵥ d ≤ qf C d := by
  obtain ⟨g, hg⟩ := ConvexOn.exists_subgradient_dot hf x
  obtain ⟨u, hu⟩ := ConvexOn.exists_subgradient_dot hh x
  set m : ι → ℝ := (1 / 2 : ℝ) • (C *ᵥ x + x ᵥ* C) with hm
  have lo : ∀ d, g ⬝ᵥ d ≤ f (x + d) - f x := fun d => by
    have := hg (x + d); rw [add_sub_cancel_left] at this; linarith
  have hi : ∀ d, f (x + d) - f x - (m - u) ⬝ᵥ d ≤ qf C d := fun d => by
    have := hu (x + d)
    beta_reduce at this
    rw [add_sub_cancel_left, qf_add, ← hm] at this
    rw [sub_dotProduct]
    linarith
  -- `g = m - u`
  set w := m - u - g with hw
  have hw0 : ∀ d, 0 ≤ w ⬝ᵥ d + qf C d := fun d => by
    have := lo d; have := hi d
    rw [hw, sub_dotProduct]; linarith
  have hww : w ⬝ᵥ w ≤ 0 := by
    by_contra hpos
    push Not at hpos
    obtain ⟨Q, hQ⟩ : ∃ Q : ℝ, Q = |qf C w| + 1 := ⟨_, rfl⟩
    have hQ0 : 0 < Q := by rw [hQ]; positivity
    obtain ⟨t, ht⟩ : ∃ t : ℝ, t = (w ⬝ᵥ w) / (2 * Q) := ⟨_, rfl⟩
    have ht0 : 0 < t := by rw [ht]; exact div_pos hpos (by linarith)
    have h := hw0 (-(t • w))
    rw [qf_neg, qf_smul, dotProduct_neg, dotProduct_smul, smul_eq_mul] at h
    have hqQ : qf C w ≤ Q := by rw [hQ]; linarith [le_abs_self (qf C w)]
    have h1 : t * (w ⬝ᵥ w) ≤ t * (t * Q) := by
      nlinarith [mul_le_mul_of_nonneg_left hqQ (sq_nonneg t)]
    have h2 : w ⬝ᵥ w ≤ t * Q := le_of_mul_le_mul_left h1 ht0
    have h3 : t * Q = (w ⬝ᵥ w) / 2 := by
      rw [ht, div_mul_eq_mul_div, mul_div_mul_right _ _ hQ0.ne']
    linarith
  have hw00 : w = 0 := dotProduct_self_eq_zero.mp (le_antisymm hww (dot_self_nonneg' w))
  have hgm : m - u = g := by
    have := hw00; rw [hw, sub_eq_zero] at this; exact this
  exact ⟨g, fun d => ⟨lo d, by rw [← hgm]; exact hi d⟩⟩

/-- The sandwich inequality gives a Fréchet derivative. -/
theorem hasFDerivAt_of_sandwich {f : (ι → ℝ) → ℝ} {C : Matrix ι ι ℝ} {x g : ι → ℝ}
    (hS : ∀ d, g ⬝ᵥ d ≤ f (x + d) - f x ∧ f (x + d) - f x - g ⬝ᵥ d ≤ qf C d) :
    HasFDerivAt f (dotL g) x := by
  rw [hasFDerivAt_iff_isLittleO_nhds_zero]
  have hbig : (fun d : ι → ℝ => f (x + d) - f x - dotL g d) =O[𝓝 0] fun d => ‖d‖ ^ 2 := by
    refine Asymptotics.IsBigO.of_bound (1 / 2 * ∑ i, ∑ j, |C i j|)
      (Eventually.of_forall fun d => ?_)
    simp only [dotL_apply, Real.norm_eq_abs, abs_pow, abs_norm]
    have h := hS d
    have hq := abs_quad_le C d
    have hS0 : 0 ≤ (∑ i, ∑ j, |C i j|) * ‖d‖ ^ 2 := by positivity
    have hqf : qf C d ≤ 1 / 2 * (∑ i, ∑ j, |C i j|) * ‖d‖ ^ 2 := by
      simp only [qf]
      have := le_abs_self (d ⬝ᵥ (C *ᵥ d))
      nlinarith
    rw [abs_le]
    constructor <;> nlinarith [h.1, h.2]
  exact hbig.trans_isLittleO (Asymptotics.isLittleO_norm_pow_id one_lt_two)

/-! ### Lipschitz gradient -/

/-- One half of the descent-step argument: with `d = y - x`,
`w = G y - G x` and any `t > 0`,
`f x + G xᵀd + (t - L t²/2) wᵀw ≤ f y`. -/
theorem descent_step {f : (ι → ℝ) → ℝ} {C : Matrix ι ι ℝ} {G : (ι → ℝ) → ι → ℝ} {L : ℝ}
    (hS : ∀ x d, G x ⬝ᵥ d ≤ f (x + d) - f x ∧ f (x + d) - f x - G x ⬝ᵥ d ≤ qf C d)
    (hL : ∀ d, d ⬝ᵥ (C *ᵥ d) ≤ L * (d ⬝ᵥ d)) (x y : ι → ℝ) (t : ℝ) :
    f x + G x ⬝ᵥ (y - x) + (t - L * t ^ 2 / 2) * ((G y - G x) ⬝ᵥ (G y - G x)) ≤ f y := by
  set w := G y - G x with hw
  set z := y + -(t • w) with hz
  have h1 := (hS x (z - x)).1
  rw [add_sub_cancel] at h1
  have h2 := (hS y (-(t • w))).2
  rw [← hz, qf_neg, qf_smul] at h2
  have hq : qf C w ≤ L / 2 * (w ⬝ᵥ w) := by
    have := hL w; simp only [qf]; linarith
  have e1 : G x ⬝ᵥ (z - x) = G x ⬝ᵥ (y - x) - t * (G x ⬝ᵥ w) := by
    rw [hz, show y + -(t • w) - x = (y - x) - t • w by abel, dotProduct_sub, dotProduct_smul,
      smul_eq_mul]
  have e2 : G y ⬝ᵥ -(t • w) = -(t * (G y ⬝ᵥ w)) := by
    rw [dotProduct_neg, dotProduct_smul, smul_eq_mul]
  have e3 : w ⬝ᵥ w = G y ⬝ᵥ w - G x ⬝ᵥ w := by
    rw [← sub_dotProduct, hw]
  rw [e1] at h1
  rw [e2] at h2
  have ht2 : t ^ 2 * qf C w ≤ t ^ 2 * (L / 2 * (w ⬝ᵥ w)) :=
    mul_le_mul_of_nonneg_left hq (sq_nonneg t)
  have : (t - L * t ^ 2 / 2) * (w ⬝ᵥ w) = t * (G y ⬝ᵥ w - G x ⬝ᵥ w) - t ^ 2 * (L / 2 * (w ⬝ᵥ w)) := by
    rw [← e3]; ring
  linarith

/-- **Cocoercivity (Core 29, Lemma 2.8, step 2).** Under the sandwich
inequality at every point and `C ⪯ L I`,
`‖G y - G x‖² ≤ L ⟨G y - G x, y - x⟩`. -/
theorem cocoercive_of_sandwich {f : (ι → ℝ) → ℝ} {C : Matrix ι ι ℝ} {G : (ι → ℝ) → ι → ℝ}
    {L : ℝ} (hL0 : 0 ≤ L)
    (hS : ∀ x d, G x ⬝ᵥ d ≤ f (x + d) - f x ∧ f (x + d) - f x - G x ⬝ᵥ d ≤ qf C d)
    (hL : ∀ d, d ⬝ᵥ (C *ᵥ d) ≤ L * (d ⬝ᵥ d)) (x y : ι → ℝ) :
    (G y - G x) ⬝ᵥ (G y - G x) ≤ L * ((G y - G x) ⬝ᵥ (y - x)) := by
  obtain ⟨A, hA⟩ : ∃ A, A = (G y - G x) ⬝ᵥ (G y - G x) := ⟨_, rfl⟩
  obtain ⟨B, hB⟩ : ∃ B, B = (G y - G x) ⬝ᵥ (y - x) := ⟨_, rfl⟩
  rw [← hA, ← hB]
  have hA0 : 0 ≤ A := by rw [hA]; exact dot_self_nonneg' _
  -- `(2t - L t²) A ≤ B` for every `t`
  have key : ∀ t : ℝ, (2 * t - L * t ^ 2) * A ≤ B := by
    intro t
    have h1 := descent_step hS hL x y t
    have h2 := descent_step hS hL y x t
    have eA : (G x - G y) ⬝ᵥ (G x - G y) = A := by
      rw [hA, ← neg_sub (G y) (G x), neg_dotProduct, dotProduct_neg, neg_neg]
    rw [← hA] at h1
    rw [eA] at h2
    have eB : B = G y ⬝ᵥ (y - x) - G x ⬝ᵥ (y - x) := by rw [hB, sub_dotProduct]
    have eyx : G y ⬝ᵥ (x - y) = -(G y ⬝ᵥ (y - x)) := by
      rw [← neg_sub y x, dotProduct_neg]
    rw [eyx] at h2
    nlinarith
  rcases hL0.eq_or_lt with hL' | hLp
  · subst hL'
    have hA00 : A = 0 := by
      by_contra hne
      have hApos : 0 < A := lt_of_le_of_ne hA0 (Ne.symm hne)
      have h := key ((|B| + 1) / A)
      have e : (2 * ((|B| + 1) / A) - 0 * ((|B| + 1) / A) ^ 2) * A = 2 * (|B| + 1) := by
        rw [zero_mul, sub_zero, mul_assoc, div_mul_cancel₀ _ hApos.ne']
      rw [e] at h
      have := le_abs_self B
      linarith [abs_nonneg B]
    rw [hA00]; simp
  · have h := key (1 / L)
    have e0 : L * (1 / L) ^ 2 = 1 / L := by
      rw [sq, ← mul_assoc, mul_one_div_cancel hLp.ne', one_mul]
    have e : (2 * (1 / L) - L * (1 / L) ^ 2) * A = A / L := by rw [e0]; ring
    rw [e, div_le_iff₀ hLp] at h
    linarith

/-- **Lipschitz gradient (Core 29, Lemma 2.8).**
`‖G x - G y‖² ≤ L² ‖x - y‖²` (Euclidean). -/
theorem lipschitz_sq_of_sandwich {f : (ι → ℝ) → ℝ} {C : Matrix ι ι ℝ} {G : (ι → ℝ) → ι → ℝ}
    {L : ℝ} (hL0 : 0 ≤ L)
    (hS : ∀ x d, G x ⬝ᵥ d ≤ f (x + d) - f x ∧ f (x + d) - f x - G x ⬝ᵥ d ≤ qf C d)
    (hL : ∀ d, d ⬝ᵥ (C *ᵥ d) ≤ L * (d ⬝ᵥ d)) (x y : ι → ℝ) :
    (G y - G x) ⬝ᵥ (G y - G x) ≤ L ^ 2 * ((y - x) ⬝ᵥ (y - x)) := by
  obtain ⟨A, hA⟩ : ∃ A, A = (G y - G x) ⬝ᵥ (G y - G x) := ⟨_, rfl⟩
  obtain ⟨B, hB⟩ : ∃ B, B = (G y - G x) ⬝ᵥ (y - x) := ⟨_, rfl⟩
  obtain ⟨D, hD⟩ : ∃ D, D = (y - x) ⬝ᵥ (y - x) := ⟨_, rfl⟩
  rw [← hA, ← hD]
  have hA0 : 0 ≤ A := by rw [hA]; exact dot_self_nonneg' _
  have hD0 : 0 ≤ D := by rw [hD]; exact dot_self_nonneg' _
  have hco : A ≤ L * B := by
    have := cocoercive_of_sandwich hL0 hS hL x y
    rwa [← hA, ← hB] at this
  have hCS : B ^ 2 ≤ A * D := by
    have := dot_sq_le_dot_mul_dot (G y - G x) (y - x)
    rwa [← hA, ← hB, ← hD] at this
  have hsq : A ^ 2 ≤ (L * B) ^ 2 := pow_le_pow_left₀ hA0 hco 2
  have hL2 := mul_le_mul_of_nonneg_left hCS (sq_nonneg L)
  rcases hA0.eq_or_lt with h0 | hpos
  · rw [← h0]; exact mul_nonneg (sq_nonneg L) hD0
  · have : A * A ≤ A * (L ^ 2 * D) := by nlinarith
    exact le_of_mul_le_mul_left this hpos

/-! ### The Hessian bound -/

/-- **Curvature bound (Core 29, Lemma 2.8, step 3).** Wherever the gradient `G`
is differentiable, with derivative `D`, `0 ≤ vᵀDv ≤ vᵀCv`. -/
theorem hessian_bound_of_sandwich {f : (ι → ℝ) → ℝ} {C : Matrix ι ι ℝ}
    {G : (ι → ℝ) → ι → ℝ}
    (hS : ∀ x d, G x ⬝ᵥ d ≤ f (x + d) - f x ∧ f (x + d) - f x - G x ⬝ᵥ d ≤ qf C d)
    {x : ι → ℝ} {D : (ι → ℝ) →L[ℝ] (ι → ℝ)} (hD : HasFDerivAt G D x) (v : ι → ℝ) :
    0 ≤ v ⬝ᵥ D v ∧ v ⬝ᵥ D v ≤ v ⬝ᵥ (C *ᵥ v) := by
  -- two-sided monotonicity bound along `d`
  have hmono : ∀ d, 0 ≤ (G (x + d) - G x) ⬝ᵥ d ∧
      (G (x + d) - G x) ⬝ᵥ d ≤ d ⬝ᵥ (C *ᵥ d) := by
    intro d
    have a1 := hS x d
    have a2 := hS (x + d) (-d)
    rw [add_neg_cancel_right, qf_neg, dotProduct_neg] at a2
    rw [sub_dotProduct]
    simp only [qf] at a1 a2
    constructor <;> linarith [a1.1, a1.2, a2.1, a2.2]
  set ψ : ℝ → ℝ := fun t => v ⬝ᵥ (G (x + t • v) - G x) with hψ
  have hline : HasDerivAt (fun t : ℝ => x + t • v) v 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const v).const_add x
  have hD0 : HasFDerivAt G D (x + (0 : ℝ) • v) := by simpa using hD
  have hGl : HasDerivAt (fun t : ℝ => G (x + t • v)) (D v) 0 := hD0.comp_hasDerivAt 0 hline
  have hψd : HasDerivAt ψ (v ⬝ᵥ D v) 0 := by
    have h := (dotL v).hasFDerivAt.comp_hasDerivAt (0 : ℝ) (hGl.sub_const (G x))
    simpa [Function.comp_def, dotL_apply, hψ] using h
  have hψ0 : ψ 0 = 0 := by simp [hψ]
  have ht := (hasDerivAt_iff_tendsto_slope_zero.mp hψd).mono_left
    (nhdsWithin_mono (0 : ℝ) (fun t (h : t ∈ Ioi (0 : ℝ)) => ((Set.mem_Ioi.mp h).ne' : t ≠ 0)))
  have hb : ∀ t : ℝ, 0 < t → 0 ≤ t⁻¹ • (ψ (0 + t) - ψ 0) ∧
      t⁻¹ • (ψ (0 + t) - ψ 0) ≤ v ⬝ᵥ (C *ᵥ v) := by
    intro t htp
    rw [zero_add, hψ0, sub_zero, smul_eq_mul]
    have h := hmono (t • v)
    simp only [dotProduct_smul, smul_dotProduct, mulVec_smul, smul_eq_mul] at h
    have hc : (G (x + t • v) - G x) ⬝ᵥ v = ψ t := dotProduct_comm _ _
    rw [hc] at h
    constructor
    · have : 0 ≤ ψ t := by
        by_contra hneg; push Not at hneg; nlinarith [h.1]
      exact mul_nonneg (inv_nonneg.mpr htp.le) this
    · rw [inv_mul_le_iff₀ htp]
      exact le_of_mul_le_mul_left h.2 htp
  constructor
  · exact ge_of_tendsto ht (eventually_nhdsWithin_of_forall fun t htp => (hb t htp).1)
  · exact le_of_tendsto ht (eventually_nhdsWithin_of_forall fun t htp => (hb t htp).2)

/-! ### Almost-everywhere differentiability -/

theorem norm_sq_le_dot (w : ι → ℝ) : ‖w‖ ≤ Real.sqrt (w ⬝ᵥ w) := by
  refine (pi_norm_le_iff_of_nonneg (Real.sqrt_nonneg _)).mpr fun i => ?_
  rw [Real.norm_eq_abs]
  refine Real.abs_le_sqrt ?_
  have : w i * w i ≤ ∑ j, w j * w j :=
    Finset.single_le_sum (f := fun j => w j * w j) (fun j _ => mul_self_nonneg (w j))
      (Finset.mem_univ i)
  simpa [dotProduct, sq] using this

theorem dot_le_card_mul_norm_sq (d : ι → ℝ) : d ⬝ᵥ d ≤ Fintype.card ι * ‖d‖ ^ 2 := by
  have hd : ∀ i, d i * d i ≤ ‖d‖ ^ 2 := fun i => by
    have h := norm_le_pi_norm d i
    rw [Real.norm_eq_abs] at h
    rw [← abs_mul_abs_self, sq]
    exact mul_le_mul h h (abs_nonneg _) (norm_nonneg _)
  calc d ⬝ᵥ d = ∑ i, d i * d i := rfl
    _ ≤ ∑ _i : ι, ‖d‖ ^ 2 := Finset.sum_le_sum fun i _ => hd i
    _ = Fintype.card ι * ‖d‖ ^ 2 := by simp

/-- **Rademacher step.** A map with `‖G y - G x‖² ≤ L²‖y - x‖²` is
differentiable almost everywhere. -/
theorem ae_differentiableAt_of_lipschitz_sq {G : (ι → ℝ) → ι → ℝ} {L : ℝ} (hL0 : 0 ≤ L)
    (h : ∀ x y, (G y - G x) ⬝ᵥ (G y - G x) ≤ L ^ 2 * ((y - x) ⬝ᵥ (y - x))) :
    ∀ᵐ x, DifferentiableAt ℝ G x := by
  have hK0 : 0 ≤ L * Real.sqrt (Fintype.card ι) := mul_nonneg hL0 (Real.sqrt_nonneg _)
  have hlip : LipschitzWith (Real.toNNReal (L * Real.sqrt (Fintype.card ι))) G := by
    refine LipschitzWith.of_dist_le_mul fun y x => ?_
    rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal _ hK0]
    refine (norm_sq_le_dot _).trans ?_
    calc Real.sqrt ((G y - G x) ⬝ᵥ (G y - G x))
        ≤ Real.sqrt (L ^ 2 * ((y - x) ⬝ᵥ (y - x))) := Real.sqrt_le_sqrt (h x y)
      _ ≤ Real.sqrt (L ^ 2 * (Fintype.card ι * ‖y - x‖ ^ 2)) :=
          Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left (dot_le_card_mul_norm_sq _) (sq_nonneg L))
      _ = L * Real.sqrt (Fintype.card ι) * ‖y - x‖ := by
          rw [show L ^ 2 * (Fintype.card ι * ‖y - x‖ ^ 2)
              = (L * ‖y - x‖) ^ 2 * Fintype.card ι by ring,
            Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (mul_nonneg hL0 (norm_nonneg _))]
          ring
  exact hlip.ae_differentiableAt

/-! ### Cocoercivity in a general geometry -/

/-- The descent step of `descent_step` in the geometry of `S ≻ 0`. -/
theorem descent_step_S {f : (ι → ℝ) → ℝ} {C S : Matrix ι ι ℝ} {G : (ι → ℝ) → ι → ℝ} {L : ℝ}
    [DecidableEq ι] (hSpd : S.PosDef)
    (hS : ∀ x d, G x ⬝ᵥ d ≤ f (x + d) - f x ∧ f (x + d) - f x - G x ⬝ᵥ d ≤ qf C d)
    (hL : ∀ d, d ⬝ᵥ (C *ᵥ d) ≤ L * (d ⬝ᵥ (S *ᵥ d))) (x y : ι → ℝ) (t : ℝ) :
    f x + G x ⬝ᵥ (y - x) + (t - L * t ^ 2 / 2) * ((G y - G x) ⬝ᵥ (S⁻¹ *ᵥ (G y - G x)))
      ≤ f y := by
  set w := G y - G x with hw
  set u := S⁻¹ *ᵥ w with hu
  set z := y + -(t • u) with hz
  have h1 := (hS x (z - x)).1
  rw [add_sub_cancel] at h1
  have h2 := (hS y (-(t • u))).2
  rw [← hz, qf_neg, qf_smul] at h2
  have hSu : S *ᵥ u = w := by
    rw [hu, mulVec_mulVec, mul_nonsing_inv _ ((isUnit_iff_isUnit_det _).1 hSpd.isUnit),
      one_mulVec]
  have hq : qf C u ≤ L / 2 * (w ⬝ᵥ u) := by
    have h := hL u
    rw [hSu, dotProduct_comm u w] at h
    simp only [qf]; linarith
  have e1 : G x ⬝ᵥ (z - x) = G x ⬝ᵥ (y - x) - t * (G x ⬝ᵥ u) := by
    rw [hz, show y + -(t • u) - x = (y - x) - t • u by abel, dotProduct_sub, dotProduct_smul,
      smul_eq_mul]
  have e2 : G y ⬝ᵥ -(t • u) = -(t * (G y ⬝ᵥ u)) := by
    rw [dotProduct_neg, dotProduct_smul, smul_eq_mul]
  have e3 : w ⬝ᵥ u = G y ⬝ᵥ u - G x ⬝ᵥ u := by rw [← sub_dotProduct, hw]
  rw [e1] at h1
  rw [e2] at h2
  have ht2 : t ^ 2 * qf C u ≤ t ^ 2 * (L / 2 * (w ⬝ᵥ u)) :=
    mul_le_mul_of_nonneg_left hq (sq_nonneg t)
  have : (t - L * t ^ 2 / 2) * (w ⬝ᵥ u)
      = t * (G y ⬝ᵥ u - G x ⬝ᵥ u) - t ^ 2 * (L / 2 * (w ⬝ᵥ u)) := by rw [← e3]; ring
  linarith

/-- **Cocoercivity in the geometry of `S`.** Under the sandwich inequality
and `C ⪯ L S`, `‖G y - G x‖²_{S⁻¹} ≤ L ⟨G y - G x, y - x⟩`. -/
theorem cocoercive_S {f : (ι → ℝ) → ℝ} {C S : Matrix ι ι ℝ} {G : (ι → ℝ) → ι → ℝ} {L : ℝ}
    [DecidableEq ι] (hSpd : S.PosDef) (hL0 : 0 ≤ L)
    (hS : ∀ x d, G x ⬝ᵥ d ≤ f (x + d) - f x ∧ f (x + d) - f x - G x ⬝ᵥ d ≤ qf C d)
    (hL : ∀ d, d ⬝ᵥ (C *ᵥ d) ≤ L * (d ⬝ᵥ (S *ᵥ d))) (x y : ι → ℝ) :
    (G y - G x) ⬝ᵥ (S⁻¹ *ᵥ (G y - G x)) ≤ L * ((G y - G x) ⬝ᵥ (y - x)) := by
  obtain ⟨A, hA⟩ : ∃ A, A = (G y - G x) ⬝ᵥ (S⁻¹ *ᵥ (G y - G x)) := ⟨_, rfl⟩
  obtain ⟨B, hB⟩ : ∃ B, B = (G y - G x) ⬝ᵥ (y - x) := ⟨_, rfl⟩
  rw [← hA, ← hB]
  have hA0 : 0 ≤ A := by
    rw [hA]; simpa using hSpd.inv.posSemidef.dotProduct_mulVec_nonneg (G y - G x)
  have key : ∀ t : ℝ, (2 * t - L * t ^ 2) * A ≤ B := by
    intro t
    have h1 := descent_step_S hSpd hS hL x y t
    have h2 := descent_step_S hSpd hS hL y x t
    have eA : (G x - G y) ⬝ᵥ (S⁻¹ *ᵥ (G x - G y)) = A := by
      rw [hA, ← neg_sub (G y) (G x), mulVec_neg, neg_dotProduct, dotProduct_neg, neg_neg]
    rw [← hA] at h1
    rw [eA] at h2
    have eB : B = G y ⬝ᵥ (y - x) - G x ⬝ᵥ (y - x) := by rw [hB, sub_dotProduct]
    have eyx : G y ⬝ᵥ (x - y) = -(G y ⬝ᵥ (y - x)) := by
      rw [← neg_sub y x, dotProduct_neg]
    rw [eyx] at h2
    nlinarith
  rcases hL0.eq_or_lt with hL' | hLp
  · subst hL'
    have hA00 : A = 0 := by
      by_contra hne
      have hApos : 0 < A := lt_of_le_of_ne hA0 (Ne.symm hne)
      have h := key ((|B| + 1) / A)
      have e : (2 * ((|B| + 1) / A) - 0 * ((|B| + 1) / A) ^ 2) * A = 2 * (|B| + 1) := by
        rw [zero_mul, sub_zero, mul_assoc, div_mul_cancel₀ _ hApos.ne']
      rw [e] at h
      have := le_abs_self B
      linarith [abs_nonneg B]
    rw [hA00]; simp
  · have h := key (1 / L)
    have e0 : L * (1 / L) ^ 2 = 1 / L := by
      rw [sq, ← mul_assoc, mul_one_div_cancel hLp.ne', one_mul]
    have e : (2 * (1 / L) - L * (1 / L) ^ 2) * A = A / L := by rw [e0]; ring
    rw [e, div_le_iff₀ hLp] at h
    linarith

/-- The Euclidean bound `dᵀCd ≤ (Σᵢⱼ |Cᵢⱼ|) dᵀd`. -/
theorem quad_le_sum_abs_mul_dot (C : Matrix ι ι ℝ) (d : ι → ℝ) :
    d ⬝ᵥ (C *ᵥ d) ≤ (∑ i, ∑ j, |C i j|) * (d ⬝ᵥ d) := by
  have h1 := (le_abs_self _).trans (abs_quad_le C d)
  have h2 : ‖d‖ ^ 2 ≤ d ⬝ᵥ d := by
    calc ‖d‖ ^ 2 ≤ Real.sqrt (d ⬝ᵥ d) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) (norm_sq_le_dot d) 2
      _ = d ⬝ᵥ d := Real.sq_sqrt (dot_self_nonneg' d)
  exact h1.trans (mul_le_mul_of_nonneg_left h2 (by positivity))

/-- A map with `‖G y - G x‖² ≤ L²‖y - x‖²` is Lipschitz. -/
theorem lipschitzWith_of_lipschitz_sq {G : (ι → ℝ) → ι → ℝ} {L : ℝ} (hL0 : 0 ≤ L)
    (h : ∀ x y, (G y - G x) ⬝ᵥ (G y - G x) ≤ L ^ 2 * ((y - x) ⬝ᵥ (y - x))) :
    LipschitzWith (Real.toNNReal (L * Real.sqrt (Fintype.card ι))) G := by
  have hK0 : 0 ≤ L * Real.sqrt (Fintype.card ι) := mul_nonneg hL0 (Real.sqrt_nonneg _)
  refine LipschitzWith.of_dist_le_mul fun y x => ?_
  rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal _ hK0]
  refine (norm_sq_le_dot _).trans ?_
  calc Real.sqrt ((G y - G x) ⬝ᵥ (G y - G x))
      ≤ Real.sqrt (L ^ 2 * ((y - x) ⬝ᵥ (y - x))) := Real.sqrt_le_sqrt (h x y)
    _ ≤ Real.sqrt (L ^ 2 * (Fintype.card ι * ‖y - x‖ ^ 2)) :=
        Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left (dot_le_card_mul_norm_sq _) (sq_nonneg L))
    _ = L * Real.sqrt (Fintype.card ι) * ‖y - x‖ := by
        rw [show L ^ 2 * (Fintype.card ι * ‖y - x‖ ^ 2)
            = (L * ‖y - x‖) ^ 2 * Fintype.card ι by ring,
          Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (mul_nonneg hL0 (norm_nonneg _))]
        ring

/-- If `a ≤ t b` for every `t ∈ (0, 1]`, then `a ≤ 0`. -/
theorem le_zero_of_forall_small {a b : ℝ} (h : ∀ t : ℝ, 0 < t → t ≤ 1 → a ≤ t * b) : a ≤ 0 := by
  by_contra ha
  push Not at ha
  set t := min 1 (a / (2 * (|b| + 1))) with ht
  have hb1 : 0 < |b| + 1 := by positivity
  have ht0 : 0 < t := lt_min one_pos (div_pos ha (by positivity))
  have ht1 : t ≤ 1 := min_le_left _ _
  have ht2 : t ≤ a / (2 * (|b| + 1)) := min_le_right _ _
  have h1 := h t ht0 ht1
  have h2 : t * b ≤ t * (|b| + 1) := mul_le_mul_of_nonneg_left (by linarith [le_abs_self b]) ht0.le
  have h3 : t * (|b| + 1) ≤ a / 2 := by
    calc t * (|b| + 1) ≤ a / (2 * (|b| + 1)) * (|b| + 1) :=
          mul_le_mul_of_nonneg_right ht2 hb1.le
      _ = a / 2 := by rw [div_mul_eq_mul_div, mul_div_mul_right _ _ hb1.ne']
  linarith

end StatFoundations
