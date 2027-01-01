module

public import TwoBlockGibbs.LogConcaveGroups.Projection
public import TwoBlockGibbs.LogConcaveGroups.StrongLogConcave
public import StatFoundations.Analysis.ConvexIBP
public import StatFoundations.Analysis.ConvexGrowth
public import StatFoundations.Analysis.SecondMoment

/-!
# Core 29, Lemmas A.2 and A.6(1): second moments and the covariance bound

Round 3c, first part.

**Lemma A.2(iii)** (`lemma_A2_iii`). If `X` has a probability density
`p ∈ SLC K`, `K ≻ 0`, that vanishes nowhere, then for every `a ≠ 0` there
is a point `c` (the mode of `aᵀX`) with `E(aᵀX - c)² ≤ aᵀK⁻¹a`. Since
`Var(aᵀX) ≤ E(aᵀX - c)²` for every `c`, this is `Cov(X) ⪯ K⁻¹`. The proof
is Core 29's: `aᵀX` is `(aᵀK⁻¹a)⁻¹`-strongly log-concave (Lemma A.1, from
Saumard and Wellner's Theorem 3.8), and Lemma A.2(ii) in dimension one
(`StatFoundations.moment_bound_1d`, by integration by parts with the right
derivative of the potential) bounds its second moment about its mode.

**Lemma A.6(1)** (`lemma_A6_1`). Under LC and LB, the same holds for each
block-1 conditional `fᵢ(· | γ)` with `K = K_i^lo = C_{i,min} + Ψᵢ⁻¹`:
`Cov(βᵢ | γ) ⪯ (K_i^lo)⁻¹`. On the way: the normalizing constant
`condNorm` is positive and finite (`condNorm_ne_zero`, `condNorm_ne_top`).

**Lemma A.2(ii)** (`lemma_A2_ii`, proved in
`StatFoundations.second_moment_le_of_min`): for `X ∝ e^{-U}` with `U`
`K`-strongly convex and `x⋆` its minimizer, `E‖X - x⋆‖²_K ≤ d`. No
differentiability of `U` is needed (the proof uses the scaling form of the
integration by parts).

Lemma A.2(i) and the statement of (iii) with the variance itself come next.
-/

@[expose] public section

open MeasureTheory Matrix StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

section General

variable {ι : Type} [Fintype ι] [DecidableEq ι]

/-- **Lemma A.2(iii) (covariance bound).** For a probability density
`p ∈ SLC K` (`K ≻ 0`) that vanishes nowhere and `a ≠ 0`, some `c` has
`∫ (aᵀx - c)² p(x) dx ≤ aᵀK⁻¹a`. Uses Saumard and Wellner (2014),
Theorem 3.8, through Lemma A.1. -/
theorem lemma_A2_iii (hE1 : Literature.SaumardWellner2014.Theorem38) {K : Matrix ι ι ℝ}
    (hK : K.PosDef) {p : (ι → ℝ) → ℝ≥0∞} (hp : Measurable p) (h1 : ∫⁻ x, p x = 1)
    (hslc : SLC K p) (hpos : ∀ x, p x ≠ 0) {a : ι → ℝ} (ha : a ≠ 0) :
    ∃ c : ℝ, ∫⁻ x, ENNReal.ofReal ((a ⬝ᵥ x - c) ^ 2) * p x
      ≤ ENNReal.ofReal (a ⬝ᵥ (K⁻¹ *ᵥ a)) := by
  obtain ⟨f, hfm, hmap, hslc1, hfpos⟩ := lemma_A1 hE1 hK hp h1 hslc ha
  have hs : 0 < a ⬝ᵥ (K⁻¹ *ᵥ a) := by simpa using hK.inv.dotProduct_mulVec_pos ha
  obtain ⟨V, hV, hW, hfV⟩ := hslc1.exists_potential (inv_nonneg.2 hs.le) (hfpos hpos)
  obtain ⟨m, hm⟩ := moment_bound_1d (inv_pos.2 hs) hV hW
  have hΦ : Measurable fun x : ι → ℝ => a ⬝ᵥ x :=
    (continuous_const.dotProduct continuous_id).measurable
  have hf1 : ∫⁻ t, f t = 1 := by
    have h := congrArg (fun μ : Measure ℝ => μ Set.univ) hmap
    simp only [Measure.map_apply hΦ MeasurableSet.univ, Set.preimage_univ,
      withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ] at h
    rw [← h, h1]
  simp only [← hfV] at hm
  rw [hf1] at hm
  have hh : Measurable fun t : ℝ => ENNReal.ofReal ((t - m) ^ 2) := by fun_prop
  have hM : ∫⁻ x, ENNReal.ofReal ((a ⬝ᵥ x - m) ^ 2) * p x
      = ∫⁻ t, ENNReal.ofReal ((t - m) ^ 2) * f t := by
    have e1 := lintegral_withDensity_eq_lintegral_mul volume hfm hh
    have e2 := lintegral_withDensity_eq_lintegral_mul volume hp
      (g := fun x : ι → ℝ => ENNReal.ofReal ((a ⬝ᵥ x - m) ^ 2)) (hh.comp hΦ)
    rw [← hmap, lintegral_map hh hΦ, e2] at e1
    simpa only [Pi.mul_apply, mul_comm] using e1
  refine ⟨m, ?_⟩
  rw [hM]
  set s := a ⬝ᵥ (K⁻¹ *ᵥ a) with hsdef
  calc ∫⁻ t, ENNReal.ofReal ((t - m) ^ 2) * f t
      = ENNReal.ofReal s * (ENNReal.ofReal s⁻¹ * ∫⁻ t, ENNReal.ofReal ((t - m) ^ 2) * f t) := by
        rw [← mul_assoc, ← ENNReal.ofReal_mul hs.le, mul_inv_cancel₀ hs.ne', ENNReal.ofReal_one,
          one_mul]
    _ ≤ ENNReal.ofReal s * 1 := by gcongr
    _ = ENNReal.ofReal s := mul_one _

/-- **Lemma A.2(ii) (second moment about the mode).** For `X ∝ e^{-U}` with
`U` `K`-strongly convex (`K ≻ 0`) and `x⋆` a minimizer of `U`,
`E‖X - x⋆‖²_K ≤ d`: `∫ ‖x - x⋆‖²_K e^{-U} ≤ d ∫ e^{-U}`. A minimizer exists
(`StatFoundations.StrongConvexWith.exists_isMin`). -/
theorem lemma_A2_ii {K : Matrix ι ι ℝ} (hK : K.PosDef) {U : (ι → ℝ) → ℝ}
    (hU : StrongConvexWith K U) {xs : ι → ℝ} (hmin : ∀ x, U xs ≤ U x) :
    ∫⁻ x, ENNReal.ofReal ((x - xs) ⬝ᵥ (K *ᵥ (x - xs)) * Real.exp (-U x))
      ≤ (Fintype.card ι : ℝ≥0∞) * ∫⁻ x, ENNReal.ofReal (Real.exp (-U x)) :=
  second_moment_le_of_min hK hU hmin

end General

namespace Model

variable {J p q : ℕ} (M : Model J p q)

/-- The block-1 density as `e^{-U}`, with `U = Vᵢ` plus an affine function
(the proof of Lemma A.5). -/
theorem condDensU_eq_exp (i : Fin J) (γ : Fin p → ℝ) :
    M.condDensU i γ = fun b => ENNReal.ofReal (Real.exp (-(M.Vpot i b
      + (1 / 2 * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ))) + (-(M.A i *ᵥ γ)) ⬝ᵥ b)))) := by
  funext b
  unfold condDensU
  rw [M.condDensU_exponent, neg_dotProduct]
  congr 2
  ring

/-- Under LC and LB, the normalizing constant of `fᵢ(· | γ)` is finite. -/
theorem condNorm_ne_top (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) (i : Fin J) (γ : Fin p → ℝ) : M.condNorm i γ ≠ ⊤ := by
  unfold condNorm
  rw [M.condDensU_eq_exp]
  exact (((M.Vpot_strongConvex hLC hLB i).add_affine _ _).lintegral_exp_neg_lt_top
    (M.Klo_posDef hLB i)).ne

/-- The normalizing constant of `fᵢ(· | γ)` is positive. -/
theorem condNorm_ne_zero (hLC : M.LC) (i : Fin J) (γ : Fin p → ℝ) : M.condNorm i γ ≠ 0 := by
  unfold condNorm
  exact (lintegral_pos_of_ne_zero
    ((M.measurable_condDensU hLC i).comp (measurable_const.prodMk measurable_id))
    fun b => (ENNReal.ofReal_pos.2 (Real.exp_pos _)).ne').ne'

/-- **Lemma A.6(1) (covariance upper bound).** Under LC and LB, for every
`γ` and `a ≠ 0`, some `c` has `E[(aᵀβᵢ - c)² | γ] ≤ aᵀ(K_i^lo)⁻¹a`, that is,
`Cov(βᵢ | γ) ⪯ (K_i^lo)⁻¹`. Uses Saumard and Wellner (2014), Theorem 3.8. -/
theorem lemma_A6_1 (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin) (i : Fin J) (γ : Fin p → ℝ)
    {a : Fin q → ℝ} (ha : a ≠ 0) :
    ∃ c : ℝ, ∫⁻ b, ENNReal.ofReal ((a ⬝ᵥ b - c) ^ 2) * (M.condDensU i γ b / M.condNorm i γ)
      ≤ ENNReal.ofReal (a ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a)) := by
  have hN0 := M.condNorm_ne_zero hLC i γ
  have hNt := M.condNorm_ne_top hLC hLB i γ
  have hm : Measurable (M.condDensU i γ) :=
    (M.measurable_condDensU hLC i).comp (measurable_const.prodMk measurable_id)
  have hmeas : Measurable fun b => M.condDensU i γ b / M.condNorm i γ := by
    simpa only [div_eq_mul_inv] using hm.mul_const (M.condNorm i γ)⁻¹
  have h1 : ∫⁻ b, M.condDensU i γ b / M.condNorm i γ = 1 := by
    simp_rw [div_eq_mul_inv]
    rw [lintegral_mul_const' _ _ (ENNReal.inv_ne_top.2 hN0)]
    exact ENNReal.mul_inv_cancel hN0 hNt
  have hslc : SLC (M.Klo Cmin i) fun b => M.condDensU i γ b / M.condNorm i γ := by
    have e : (fun b => M.condDensU i γ b / M.condNorm i γ)
        = fun b => (M.condNorm i γ)⁻¹ * M.condDensU i γ b :=
      funext fun b => by rw [div_eq_mul_inv, mul_comm]
    rw [e]
    exact (M.condDensU_slc hLC hLB i γ).const_mul (ENNReal.inv_ne_top.2 hN0)
  have hpos : ∀ b, M.condDensU i γ b / M.condNorm i γ ≠ 0 := fun b =>
    (ENNReal.div_pos_iff.2 ⟨(ENNReal.ofReal_pos.2 (Real.exp_pos _)).ne', hNt⟩).ne'
  exact lemma_A2_iii hE1 (M.Klo_posDef hLB i) hmeas h1 hslc hpos ha

end Model

end TwoBlockGibbs.LogConcaveGroups
