module

public import TwoBlockGibbs.LogConcaveGroups.PropositionF3
public import StatFoundations.Analysis.LineTaylor

/-!
# Core 29, Proposition F.3(b): the third-derivative offset bound

**Proposition F.3(b)** (`propositionF3b`). Let `X ∝ e^{-U}` on `ℝ^ι`,
`U = V - θᵀx` `K`-strongly convex, with mode `m`, mean `μ`, `δ = μ - m`.
Suppose `U` is twice differentiable, with gradient `G` and symmetric,
continuous Hessian `H`, and let `A = H(m)`. If

* (TD) `|hᵀ(H(y + h) - H(y))v| ≤ L ‖h‖²_K ‖v‖_A` for all `y, h, v`, and
* (regularity) `|uᵀ(H(y) - H(y'))v| ≤ L_H ‖y - y'‖_K ‖u‖_K ‖v‖_K` for some `L_H`,

then `‖δ‖_A ≤ Lq/2`.

**Relation to Assumption TD.** If `U ∈ C³` with
`|D³U(y)[u, u, v]| ≤ L ‖u‖²_K ‖v‖_A` (the paper's hypothesis), then
`hᵀ(H(y + h) - H(y))v = ∫₀¹ D³U(y + th)[h, h, v] dt`, which gives (TD); and a
bounded third derivative gives (regularity) for some `L_H`, since all norms
on `ℝ^ι` are equivalent. The constant `L_H` does not enter the bound: it is
used only to show that the score and the Hessian quadratic forms are
integrable.

**Proof.**
1. `G(m) = 0`, and `vᵀG(X)` and `vᵀH(X)v` are integrable.
2. `E G(X) = 0`: by translation invariance and the third-order Taylor bound
   `U(x + tv) ≤ U(x) + t vᵀG(x) + ½t² vᵀH(x)v + ⅙t³ L‖v‖²_K‖v‖_A`,
   `E e^{-t vᵀG - ½t² vᵀHv} ≤ e^{t³c/6}`; with `e^y ≥ 1 + y`,
   `-t E vᵀG ≤ ½t² E vᵀHv + (e^{t³c/6} - 1)`, and `t → 0`.
3. `δᵀG(x) = δᵀA(x - m) + R(x)` with `|R(x)| ≤ ½L‖x - m‖²_K ‖δ‖_A` (Taylor
   with the (TD) bound on the change of the Hessian).
4. Taking expectations, `‖δ‖²_A = -E R ≤ ½L‖δ‖_A E‖X - m‖²_K ≤ ½Lq‖δ‖_A`
   (Lemma A.2(ii)).

Nothing is assumed.
-/

@[expose] public section

open Matrix MeasureTheory Set Filter StatFoundations Topology
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

section General

variable {ι : Type} [Fintype ι] [DecidableEq ι]

/-- **Lemma A.2(ii) under the normalized law**: `E‖X - m‖²_K ≤ q`, with the
quadratic integrable. -/
theorem gibbs_second_moment {K : Matrix ι ι ℝ} (hK : K.PosDef) {V : (ι → ℝ) → ℝ}
    (hV : StrongConvexWith K V) (θ : ι → ℝ) {xs : ι → ℝ}
    (hmin : ∀ x, tiltPot V θ xs ≤ tiltPot V θ x) :
    Integrable (fun x : ι → ℝ => (x - xs) ⬝ᵥ (K *ᵥ (x - xs))) (gibbs (tiltPot V θ)) ∧
      ∫ x, (x - xs) ⬝ᵥ (K *ᵥ (x - xs)) ∂gibbs (tiltPot V θ) ≤ Fintype.card ι := by
  set U := tiltPot V θ
  have hU : StrongConvexWith K U := strongConvexWith_tiltPot hV θ
  have hUm : Measurable U := hU.continuous.measurable
  have hZ0 : gibbsNorm U ≠ 0 := gibbsNorm_ne_zero hUm
  have hZt : gibbsNorm U ≠ ⊤ := gibbsNorm_ne_top hK hU
  have hq0 : ∀ x : ι → ℝ, 0 ≤ (x - xs) ⬝ᵥ (K *ᵥ (x - xs)) := fun x => by
    simpa using hK.posSemidef.dotProduct_mulVec_nonneg (x - xs)
  have hqc : Continuous fun x : ι → ℝ => (x - xs) ⬝ᵥ (K *ᵥ (x - xs)) :=
    (continuous_id.sub continuous_const).dotProduct
      (continuous_const.matrix_mulVec (continuous_id.sub continuous_const))
  have hqm : Measurable fun x : ι → ℝ => ENNReal.ofReal ((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) :=
    ENNReal.measurable_ofReal.comp hqc.measurable
  have hA2 := lemma_A2_ii hK hU hmin
  have hLq : ∫⁻ x, ENNReal.ofReal ((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) ∂gibbs U
      ≤ Fintype.card ι := by
    rw [lintegral_gibbs hUm hqm]
    have e : ∫⁻ x, ENNReal.ofReal (Real.exp (-U x)) * ENNReal.ofReal ((x - xs) ⬝ᵥ (K *ᵥ (x - xs)))
        = ∫⁻ x, ENNReal.ofReal ((x - xs) ⬝ᵥ (K *ᵥ (x - xs)) * Real.exp (-U x)) :=
      lintegral_congr fun x => by rw [ENNReal.ofReal_mul (hq0 x), mul_comm]
    rw [e]
    calc _ ≤ (Fintype.card ι : ℝ≥0∞) * gibbsNorm U * (gibbsNorm U)⁻¹ :=
          mul_le_mul_of_nonneg_right hA2 zero_le
      _ = Fintype.card ι := by rw [mul_assoc, ENNReal.mul_inv_cancel hZ0 hZt, mul_one]
  have hqi : Integrable (fun x : ι → ℝ => (x - xs) ⬝ᵥ (K *ᵥ (x - xs))) (gibbs U) :=
    ⟨hqc.aestronglyMeasurable, (hasFiniteIntegral_iff_ofReal (ae_of_all _ hq0)).2
      (lt_of_le_of_lt hLq (ENNReal.natCast_ne_top _).lt_top)⟩
  refine ⟨hqi, ?_⟩
  rw [integral_eq_lintegral_of_nonneg_ae (ae_of_all _ hq0) hqc.aestronglyMeasurable]
  exact (ENNReal.toReal_mono (ENNReal.natCast_ne_top _) hLq).trans_eq (ENNReal.toReal_natCast _)

omit [DecidableEq ι] in
theorem hasDerivAt_line (x v : ι → ℝ) (s : ℝ) : HasDerivAt (fun t : ℝ => x + t • v) v s := by
  simpa using ((hasDerivAt_id s).smul_const v).const_add x

omit [DecidableEq ι] in
theorem dot_mulVec_symm {M : Matrix ι ι ℝ} (hM : Mᵀ = M) (u v : ι → ℝ) :
    u ⬝ᵥ (M *ᵥ v) = v ⬝ᵥ (M *ᵥ u) := by
  rw [dotProduct_mulVec, ← mulVec_transpose, hM, dotProduct_comm]

omit [DecidableEq ι] in
/-- **Strong convexity bounds the Hessian below**: `K ⪯ H(x)`. -/
theorem quad_le_hess {K : Matrix ι ι ℝ} (hK : K.PosDef) {U : (ι → ℝ) → ℝ}
    (hU : StrongConvexWith K U) {G : (ι → ℝ) → ι → ℝ} {H : (ι → ℝ) → Matrix ι ι ℝ}
    (hG : ∀ y, HasFDerivAt U (dotL (G y)) y) (hH : ∀ y, HasFDerivAt G (mulVecL (H y)) y)
    (x v : ι → ℝ) : v ⬝ᵥ (K *ᵥ v) ≤ v ⬝ᵥ (H x *ᵥ v) := by
  have hKs : Kᵀ = K := transpose_eq_of_posDef hK
  set φ : (ι → ℝ) → ℝ := fun y => U y - 1 / 2 * (y ⬝ᵥ (K *ᵥ y)) with hφ
  have hgφ : ∀ y, HasFDerivAt φ (dotL (G y - K *ᵥ y)) y := fun y => by
    have h := (hG y).sub ((hasFDerivAt_quad K y).const_mul (1 / 2 : ℝ))
    refine h.congr_fderiv (ContinuousLinearMap.ext fun w => ?_)
    simp only [FunLike.coe_sub, FunLike.coe_smul, Pi.sub_apply, Pi.smul_apply, dotL_apply,
      smul_eq_mul, sub_dotProduct, add_dotProduct, hKs]
    ring
  -- monotonicity of the gradient of `φ`
  have hmono : ∀ y y', 0 ≤ (G y' - K *ᵥ y' - (G y - K *ᵥ y)) ⬝ᵥ (y' - y) := fun y y' => by
    have h1 := dirDeriv_ge (U := φ) hU.2 y y'
    have h2 := dirDeriv_ge (U := φ) hU.2 y' y
    rw [dirDeriv_eq_of_hasFDerivAt (hgφ y'), dotL_apply] at h1
    rw [dirDeriv_eq_of_hasFDerivAt (hgφ y), dotL_apply] at h2
    have e : (G y - K *ᵥ y) ⬝ᵥ (y - y') = -((G y - K *ᵥ y) ⬝ᵥ (y' - y)) := by
      rw [← neg_sub y' y, dotProduct_neg]
    rw [e] at h2
    rw [sub_dotProduct]
    linarith
  -- the slope of `s ↦ vᵀG(x + sv)` at `0`
  set ψ : ℝ → ℝ := fun s => v ⬝ᵥ G (x + s • v) with hψ
  have hψd : HasDerivAt ψ (v ⬝ᵥ (H x *ᵥ v)) 0 := by
    have hl : HasFDerivAt G (mulVecL (H x)) (x + (0 : ℝ) • v) := by simpa using hH x
    have h := (dotL v).hasFDerivAt.comp_hasDerivAt (0 : ℝ) (hl.comp_hasDerivAt 0 (hasDerivAt_line x v 0))
    simpa [Function.comp_def, dotL_apply, mulVecL_apply, hψ] using h
  have ht := (hasDerivAt_iff_tendsto_slope_zero.mp hψd).mono_left
    (nhdsWithin_mono (0 : ℝ) (fun t (h : t ∈ Ioi (0 : ℝ)) => ((Set.mem_Ioi.mp h).ne' : t ≠ 0)))
  refine ge_of_tendsto ht (eventually_nhdsWithin_of_forall fun t htp => ?_)
  have htp' : 0 < t := htp
  rw [zero_add, smul_eq_mul, inv_mul_eq_div, le_div_iff₀ htp']
  have h := hmono x (x + t • v)
  simp only [hψ, zero_smul, add_zero, add_sub_cancel_left, mulVec_add, mulVec_smul] at h ⊢
  simp only [sub_dotProduct, add_dotProduct, smul_dotProduct, dotProduct_smul, smul_eq_mul] at h
  rw [dotProduct_comm (G (x + t • v)) v, dotProduct_comm (G x) v, dotProduct_comm (K *ᵥ v) v] at h
  nlinarith

/-- **Core 29, Proposition F.3(b).** `‖δ‖²_A ≤ (Lq/2)²`, `A = H(m)`. -/
theorem propositionF3b {K : Matrix ι ι ℝ} (hK : K.PosDef) {V : (ι → ℝ) → ℝ}
    (hV : StrongConvexWith K V) (θ : ι → ℝ)
    {G : (ι → ℝ) → ι → ℝ} {H : (ι → ℝ) → Matrix ι ι ℝ}
    (hG : ∀ y, HasFDerivAt (tiltPot V θ) (dotL (G y)) y)
    (hH : ∀ y, HasFDerivAt G (mulVecL (H y)) y) (hHs : ∀ y, (H y)ᵀ = H y)
    (hHc : Continuous H) {xs : ι → ℝ} (hmin : ∀ x, tiltPot V θ xs ≤ tiltPot V θ x)
    {L LH : ℝ} (hL0 : 0 ≤ L) (hLH0 : 0 ≤ LH)
    (hTD : ∀ y h v, |h ⬝ᵥ ((H (y + h) - H y) *ᵥ v)|
      ≤ L * (h ⬝ᵥ (K *ᵥ h)) * √(v ⬝ᵥ (H xs *ᵥ v)))
    (hLH : ∀ y y' u v, |u ⬝ᵥ ((H y - H y') *ᵥ v)|
      ≤ LH * √((y - y') ⬝ᵥ (K *ᵥ (y - y'))) * √(u ⬝ᵥ (K *ᵥ u)) * √(v ⬝ᵥ (K *ᵥ v))) :
    ((∫ x, x ∂gibbs (tiltPot V θ)) - xs) ⬝ᵥ (H xs *ᵥ ((∫ x, x ∂gibbs (tiltPot V θ)) - xs))
      ≤ (L * Fintype.card ι / 2) ^ 2 := by
  set U := tiltPot V θ with hUdef
  have hU : StrongConvexWith K U := strongConvexWith_tiltPot hV θ
  have hUm : Measurable U := hU.continuous.measurable
  have hμ : IsProbabilityMeasure (gibbs U) := isProbabilityMeasure_gibbs hK hU
  have hZ0 : gibbsNorm U ≠ 0 := gibbsNorm_ne_zero hUm
  have hZt : gibbsNorm U ≠ ⊤ := gibbsNorm_ne_top hK hU
  obtain ⟨hqi, hEq⟩ := gibbs_second_moment hK hV θ hmin
  have hGc : Continuous G := continuous_iff_continuousAt.2 fun y => (hH y).continuousAt
  have hKnn : ∀ w : ι → ℝ, 0 ≤ w ⬝ᵥ (K *ᵥ w) := fun w => by
    simpa using hK.posSemidef.dotProduct_mulVec_nonneg w
  have hAnn : ∀ w : ι → ℝ, 0 ≤ w ⬝ᵥ (H xs *ᵥ w) := fun w =>
    (hKnn w).trans (quad_le_hess hK hU hG hH xs w)
  -- 1. the gradient vanishes at the mode
  have hG0 : G xs = 0 := by
    have hloc : IsLocalMin U xs := Filter.Eventually.of_forall hmin
    have h := hloc.hasFDerivAt_eq_zero (hG xs)
    have h2 : dotL (G xs) (G xs) = 0 := by rw [h]; rfl
    simp only [dotL_apply] at h2
    exact dotProduct_self_eq_zero.mp h2
  -- derivatives along lines
  have hd1 : ∀ x v s, HasDerivAt (fun t : ℝ => U (x + t • v)) (v ⬝ᵥ G (x + s • v)) s :=
    fun x v s => by
      have h := (hG (x + s • v)).comp_hasDerivAt s (hasDerivAt_line x v s)
      simp only [Function.comp_def, dotL_apply] at h
      rwa [dotProduct_comm] at h
  have hd2 : ∀ x v w s, HasDerivAt (fun t : ℝ => w ⬝ᵥ G (x + t • v))
      (w ⬝ᵥ (H (x + s • v) *ᵥ v)) s := fun x v w s => by
    have h := (dotL w).hasFDerivAt.comp_hasDerivAt s
      ((hH (x + s • v)).comp_hasDerivAt s (hasDerivAt_line x v s))
    simpa [Function.comp_def, dotL_apply, mulVecL_apply] using h
  -- the change of the Hessian along a direction
  have hTDs : ∀ y h v s, 0 ≤ s →
      |h ⬝ᵥ ((H (y + s • h) - H y) *ᵥ v)| ≤ s * (L * (h ⬝ᵥ (K *ᵥ h)) * √(v ⬝ᵥ (H xs *ᵥ v))) := by
    intro y h v s hs
    rcases hs.eq_or_lt with h0 | hpos
    · subst h0; simp
    · have h1 := hTD y (s • h) v
      simp only [smul_dotProduct, mulVec_smul, dotProduct_smul, smul_eq_mul, abs_mul,
        abs_of_pos hpos] at h1
      have h2 : s * |h ⬝ᵥ ((H (y + s • h) - H y) *ᵥ v)|
          ≤ s * (s * (L * (h ⬝ᵥ (K *ᵥ h)) * √(v ⬝ᵥ (H xs *ᵥ v)))) := by linarith
      exact le_of_mul_le_mul_left h2 hpos
  -- second-order Taylor bound for the gradient along `xs + s(x - xs)`
  have htay : ∀ (w x : ι → ℝ) (c : ℝ), (∀ s, 0 ≤ s →
      |w ⬝ᵥ ((H (xs + s • (x - xs)) - H xs) *ᵥ (x - xs))| ≤ s * c) →
      |w ⬝ᵥ G x - w ⬝ᵥ (H xs *ᵥ (x - xs))| ≤ c / 2 := by
    intro w x c hc
    have e : ∀ s : ℝ, w ⬝ᵥ (H (xs + s • (x - xs)) *ᵥ (x - xs))
        = w ⬝ᵥ (H xs *ᵥ (x - xs)) + w ⬝ᵥ ((H (xs + s • (x - xs)) - H xs) *ᵥ (x - xs)) :=
      fun s => by rw [sub_mulVec, dotProduct_sub]; ring
    have hb1 : ∀ s, 0 ≤ s → w ⬝ᵥ (H (xs + s • (x - xs)) *ᵥ (x - xs))
        ≤ w ⬝ᵥ (H (xs + (0 : ℝ) • (x - xs)) *ᵥ (x - xs)) + s * c := fun s hs => by
      rw [e s, zero_smul, add_zero]
      linarith [(le_abs_self _).trans (hc s hs)]
    have hb2 : ∀ s, 0 ≤ s → w ⬝ᵥ (H (xs + (0 : ℝ) • (x - xs)) *ᵥ (x - xs)) - s * c
        ≤ w ⬝ᵥ (H (xs + s • (x - xs)) *ᵥ (x - xs)) := fun s hs => by
      rw [e s, zero_smul, add_zero]
      linarith [neg_abs_le (w ⬝ᵥ ((H (xs + s • (x - xs)) - H xs) *ᵥ (x - xs))), hc s hs]
    have h1 := taylor2_upper (hd2 xs (x - xs) w) hb1 zero_le_one
    have h2 := taylor2_lower (hd2 xs (x - xs) w) hb2 zero_le_one
    simp only [one_smul, zero_smul, add_zero, one_mul, mul_one, add_sub_cancel, hG0,
      dotProduct_zero, sub_zero] at h1 h2
    rw [abs_le]
    constructor <;> linarith
  -- integrability of the score and of the Hessian forms
  have hsq : ∀ a : ℝ, 0 ≤ a → √a ≤ 1 + a := fun a ha => by
    nlinarith [Real.sq_sqrt ha, Real.sqrt_nonneg a]
  have iQ : ∀ v, Integrable (fun x => v ⬝ᵥ (H x *ᵥ v)) (gibbs U) := fun v => by
    have hc : Continuous fun x => v ⬝ᵥ (H x *ᵥ v) :=
      continuous_const.dotProduct (hHc.matrix_mulVec continuous_const)
    obtain ⟨C, hC⟩ : ∃ C : ℝ, C = LH * √(v ⬝ᵥ (K *ᵥ v)) * √(v ⬝ᵥ (K *ᵥ v)) := ⟨_, rfl⟩
    have hC0 : 0 ≤ C := by rw [hC]; positivity
    refine ((integrable_const (|v ⬝ᵥ (H xs *ᵥ v)| + C)).add (hqi.const_mul C)).mono'
      hc.aestronglyMeasurable (ae_of_all _ fun x => ?_)
    have h1 := hLH x xs v v
    have h2 := hsq _ (hKnn (x - xs))
    have e : v ⬝ᵥ (H x *ᵥ v) = v ⬝ᵥ (H xs *ᵥ v) + v ⬝ᵥ ((H x - H xs) *ᵥ v) := by
      rw [sub_mulVec, dotProduct_sub]; ring
    have h3 : |v ⬝ᵥ ((H x - H xs) *ᵥ v)| ≤ C * (1 + (x - xs) ⬝ᵥ (K *ᵥ (x - xs))) := by
      refine h1.trans ?_
      calc LH * √((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) * √(v ⬝ᵥ (K *ᵥ v)) * √(v ⬝ᵥ (K *ᵥ v))
          = C * √((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) := by rw [hC]; ring
        _ ≤ C * (1 + (x - xs) ⬝ᵥ (K *ᵥ (x - xs))) := mul_le_mul_of_nonneg_left h2 hC0
    show ‖v ⬝ᵥ (H x *ᵥ v)‖ ≤ |v ⬝ᵥ (H xs *ᵥ v)| + C + C * ((x - xs) ⬝ᵥ (K *ᵥ (x - xs)))
    rw [Real.norm_eq_abs, e]
    linarith [abs_add_le (v ⬝ᵥ (H xs *ᵥ v)) (v ⬝ᵥ ((H x - H xs) *ᵥ v))]
  have iS : ∀ v, Integrable (fun x => v ⬝ᵥ G x) (gibbs U) := fun v => by
    have hc : Continuous fun x => v ⬝ᵥ G x := continuous_const.dotProduct hGc
    obtain ⟨B1, hB1⟩ : ∃ B : ℝ, B = √(((H xs)ᵀ *ᵥ v) ⬝ᵥ (K⁻¹ *ᵥ ((H xs)ᵀ *ᵥ v))) :=
      ⟨_, rfl⟩
    obtain ⟨B2, hB2⟩ : ∃ B : ℝ, B = LH * √(v ⬝ᵥ (K *ᵥ v)) / 2 := ⟨_, rfl⟩
    have hB20 : 0 ≤ B2 := by rw [hB2]; positivity
    refine ((integrable_const (B1 + B2)).add (hqi.const_mul (B1 + B2))).mono'
      hc.aestronglyMeasurable (ae_of_all _ fun x => ?_)
    have hT := htay v x (LH * √(v ⬝ᵥ (K *ᵥ v)) * ((x - xs) ⬝ᵥ (K *ᵥ (x - xs)))) fun s hs => by
      have h1 := hLH (xs + s • (x - xs)) xs v (x - xs)
      rw [show xs + s • (x - xs) - xs = s • (x - xs) by abel] at h1
      simp only [mulVec_smul, smul_dotProduct, dotProduct_smul, smul_eq_mul] at h1
      rw [show s * (s * ((x - xs) ⬝ᵥ (K *ᵥ (x - xs))))
          = s ^ 2 * ((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) by ring,
        Real.sqrt_mul (sq_nonneg s), Real.sqrt_sq hs] at h1
      have hh : √((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) * √((x - xs) ⬝ᵥ (K *ᵥ (x - xs)))
          = (x - xs) ⬝ᵥ (K *ᵥ (x - xs)) := Real.mul_self_sqrt (hKnn _)
      calc _ ≤ _ := h1
        _ = s * (LH * √(v ⬝ᵥ (K *ᵥ v)) * (√((x - xs) ⬝ᵥ (K *ᵥ (x - xs)))
              * √((x - xs) ⬝ᵥ (K *ᵥ (x - xs))))) := by ring
        _ = _ := by rw [hh]
    have hlin : |v ⬝ᵥ (H xs *ᵥ (x - xs))| ≤ B1 * (1 + (x - xs) ⬝ᵥ (K *ᵥ (x - xs))) := by
      have e : v ⬝ᵥ (H xs *ᵥ (x - xs)) = ((H xs)ᵀ *ᵥ v) ⬝ᵥ (x - xs) := by
        rw [dotProduct_mulVec, ← mulVec_transpose]
      rw [e]
      have h1 := Real.abs_le_sqrt (dot_sq_le hK ((H xs)ᵀ *ᵥ v) (x - xs))
      have hnn : 0 ≤ ((H xs)ᵀ *ᵥ v) ⬝ᵥ (K⁻¹ *ᵥ ((H xs)ᵀ *ᵥ v)) := by
        simpa using hK.inv.posSemidef.dotProduct_mulVec_nonneg ((H xs)ᵀ *ᵥ v)
      rw [Real.sqrt_mul hnn, ← hB1] at h1
      exact h1.trans (mul_le_mul_of_nonneg_left (hsq _ (hKnn (x - xs))) (by rw [hB1]; positivity))
    have hKx := hKnn (x - xs)
    have hB2b : B2 * ((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) ≤ B2 * (1 + (x - xs) ⬝ᵥ (K *ᵥ (x - xs))) :=
      mul_le_mul_of_nonneg_left (by linarith) hB20
    have hc2 : LH * √(v ⬝ᵥ (K *ᵥ v)) * ((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) / 2
        = B2 * ((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) := by rw [hB2]; ring
    rw [hc2] at hT
    show ‖v ⬝ᵥ G x‖ ≤ B1 + B2 + (B1 + B2) * ((x - xs) ⬝ᵥ (K *ᵥ (x - xs)))
    rw [Real.norm_eq_abs, abs_le]
    obtain ⟨hT1, hT2⟩ := abs_le.mp hT
    obtain ⟨hl1, hl2⟩ := abs_le.mp hlin
    constructor <;> nlinarith
  -- 2. the score has mean zero
  have half : ∀ v, -(∫ x, v ⬝ᵥ G x ∂gibbs U) ≤ 0 := by
    intro v
    obtain ⟨c, hc⟩ : ∃ c : ℝ, c = L * (v ⬝ᵥ (K *ᵥ v)) * √(v ⬝ᵥ (H xs *ᵥ v)) := ⟨_, rfl⟩
    have hc0 : 0 ≤ c := by
      rw [hc]; exact mul_nonneg (mul_nonneg hL0 (hKnn v)) (Real.sqrt_nonneg _)
    refine le_zero_of_forall_small (b := (∫ x, v ⬝ᵥ (H x *ᵥ v) ∂gibbs U) / 2
      + c / 6 * Real.exp (c / 6)) fun t ht ht1 => ?_
    have hup : ∀ x, U (x + t • v) ≤ U x + t * (v ⬝ᵥ G x) + v ⬝ᵥ (H x *ᵥ v) / 2 * (t * t)
        + c / 6 * (t * (t * t)) := fun x => by
      have hb : ∀ s, 0 ≤ s → v ⬝ᵥ (H (x + s • v) *ᵥ v)
          ≤ v ⬝ᵥ (H (x + (0 : ℝ) • v) *ᵥ v) + s * c := fun s hs => by
        have h1 := hTDs x v v s hs
        rw [← hc] at h1
        have e : v ⬝ᵥ (H (x + s • v) *ᵥ v)
            = v ⬝ᵥ (H x *ᵥ v) + v ⬝ᵥ ((H (x + s • v) - H x) *ᵥ v) := by
          rw [sub_mulVec, dotProduct_sub]; ring
        rw [e, zero_smul, add_zero]
        linarith [(le_abs_self _).trans h1]
      have h := taylor3_upper (f := fun s : ℝ => U (x + s • v)) (hd1 x v) (hd2 x v v) hb ht.le
      simpa only [zero_smul, add_zero] using h
    have hm : Measurable fun x => Real.exp (-(t * (v ⬝ᵥ G x)) - v ⬝ᵥ (H x *ᵥ v) / 2 * (t * t)) :=
      (Real.continuous_exp.comp (((continuous_const.mul
        (continuous_const.dotProduct hGc)).neg).sub
        (((continuous_const.dotProduct (hHc.matrix_mulVec continuous_const)).div_const 2).mul
          continuous_const))).measurable
    have hpt : ∀ x, ENNReal.ofReal (Real.exp (-U x))
        * ENNReal.ofReal (Real.exp (-(t * (v ⬝ᵥ G x)) - v ⬝ᵥ (H x *ᵥ v) / 2 * (t * t)))
        ≤ ENNReal.ofReal (Real.exp (c / 6 * (t * (t * t))))
          * ENNReal.ofReal (Real.exp (-U (x + t • v))) := fun x => by
      rw [← ENNReal.ofReal_mul (Real.exp_pos _).le, ← ENNReal.ofReal_mul (Real.exp_pos _).le,
        ← Real.exp_add, ← Real.exp_add]
      refine ENNReal.ofReal_le_ofReal (Real.exp_le_exp.mpr ?_)
      linarith [hup x]
    have hm2 : Measurable fun x => ENNReal.ofReal (Real.exp (-U (x + t • v))) :=
      (measurable_exp_neg hUm).comp (measurable_add_const (t • v))
    have hlint : ∫⁻ x, ENNReal.ofReal
          (Real.exp (-(t * (v ⬝ᵥ G x)) - v ⬝ᵥ (H x *ᵥ v) / 2 * (t * t))) ∂gibbs U
        ≤ ENNReal.ofReal (Real.exp (c / 6 * (t * (t * t)))) := by
      rw [lintegral_gibbs (g := fun x => ENNReal.ofReal
        (Real.exp (-(t * (v ⬝ᵥ G x)) - v ⬝ᵥ (H x *ᵥ v) / 2 * (t * t)))) hUm
        (ENNReal.measurable_ofReal.comp hm)]
      calc (∫⁻ x, ENNReal.ofReal (Real.exp (-U x)) * ENNReal.ofReal
              (Real.exp (-(t * (v ⬝ᵥ G x)) - v ⬝ᵥ (H x *ᵥ v) / 2 * (t * t)))) * (gibbsNorm U)⁻¹
          ≤ (∫⁻ x, ENNReal.ofReal (Real.exp (c / 6 * (t * (t * t))))
              * ENNReal.ofReal (Real.exp (-U (x + t • v)))) * (gibbsNorm U)⁻¹ :=
            mul_le_mul_of_nonneg_right (lintegral_mono hpt) zero_le
        _ = ENNReal.ofReal (Real.exp (c / 6 * (t * (t * t))))
              * (∫⁻ x, ENNReal.ofReal (Real.exp (-U x))) * (gibbsNorm U)⁻¹ := by
            rw [lintegral_const_mul _ hm2,
              lintegral_add_right_eq_self (fun x => ENNReal.ofReal (Real.exp (-U x))) (t • v)]
        _ = _ := by
            rw [mul_assoc, show (∫⁻ x, ENNReal.ofReal (Real.exp (-U x))) = gibbsNorm U from rfl,
              ENNReal.mul_inv_cancel hZ0 hZt, mul_one]
    have hint : Integrable
        (fun x => Real.exp (-(t * (v ⬝ᵥ G x)) - v ⬝ᵥ (H x *ᵥ v) / 2 * (t * t))) (gibbs U) :=
      ⟨hm.aestronglyMeasurable, (hasFiniteIntegral_iff_ofReal
        (ae_of_all _ fun x => (Real.exp_pos _).le)).2 (hlint.trans_lt ENNReal.ofReal_lt_top)⟩
    have hle : ∫ x, Real.exp (-(t * (v ⬝ᵥ G x)) - v ⬝ᵥ (H x *ᵥ v) / 2 * (t * t)) ∂gibbs U
        ≤ Real.exp (c / 6 * (t * (t * t))) := by
      rw [integral_eq_lintegral_of_nonneg_ae (ae_of_all _ fun x => (Real.exp_pos _).le)
        hm.aestronglyMeasurable]
      exact (ENNReal.toReal_mono ENNReal.ofReal_ne_top hlint).trans_eq
        (ENNReal.toReal_ofReal (Real.exp_pos _).le)
    have i1 : Integrable (fun x => 1 - t * (v ⬝ᵥ G x)) (gibbs U) :=
      (integrable_const 1).sub ((iS v).const_mul t)
    have i3 : Integrable (fun x => v ⬝ᵥ (H x *ᵥ v) / 2 * (t * t)) (gibbs U) :=
      ((iQ v).div_const 2).mul_const _
    have iL : Integrable (fun x => 1 - t * (v ⬝ᵥ G x) - v ⬝ᵥ (H x *ᵥ v) / 2 * (t * t))
        (gibbs U) := i1.sub i3
    have hlin : ∫ x, (1 - t * (v ⬝ᵥ G x) - v ⬝ᵥ (H x *ᵥ v) / 2 * (t * t)) ∂gibbs U
        ≤ ∫ x, Real.exp (-(t * (v ⬝ᵥ G x)) - v ⬝ᵥ (H x *ᵥ v) / 2 * (t * t)) ∂gibbs U :=
      integral_mono iL hint fun x => by
        linarith [Real.add_one_le_exp (-(t * (v ⬝ᵥ G x)) - v ⬝ᵥ (H x *ᵥ v) / 2 * (t * t))]
    rw [integral_sub i1 i3, integral_sub (integrable_const 1) ((iS v).const_mul t),
      integral_const, probReal_univ, one_smul, integral_const_mul, integral_mul_const,
      integral_div] at hlin
    have hy : Real.exp (c / 6 * (t * (t * t))) - 1
        ≤ c / 6 * (t * (t * t)) * Real.exp (c / 6 * (t * (t * t))) := by
      have h0 := Real.add_one_le_exp (-(c / 6 * (t * (t * t))))
      have h1 : Real.exp (c / 6 * (t * (t * t))) * Real.exp (-(c / 6 * (t * (t * t)))) = 1 := by
        rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
      have h2 := mul_le_mul_of_nonneg_left h0 (Real.exp_pos (c / 6 * (t * (t * t)))).le
      rw [h1] at h2
      nlinarith
    have ht3 : t * (t * t) ≤ t * t := by nlinarith
    have ht2 : t * t ≤ t := by nlinarith
    have hmono : Real.exp (c / 6 * (t * (t * t))) ≤ Real.exp (c / 6) :=
      Real.exp_le_exp.mpr (by nlinarith)
    have hc6 : 0 ≤ c / 6 := div_nonneg hc0 (by norm_num)
    have hc2 : c / 6 * (t * (t * t)) * Real.exp (c / 6 * (t * (t * t)))
        ≤ c / 6 * (t * t) * Real.exp (c / 6) :=
      mul_le_mul (mul_le_mul_of_nonneg_left ht3 hc6) hmono (Real.exp_pos _).le
        (mul_nonneg hc6 (mul_self_nonneg t))
    have h3 : t * -(∫ x, v ⬝ᵥ G x ∂gibbs U)
        ≤ t * (t * ((∫ x, v ⬝ᵥ (H x *ᵥ v) ∂gibbs U) / 2 + c / 6 * Real.exp (c / 6))) := by
      nlinarith
    exact le_of_mul_le_mul_left h3 ht
  have hES : ∀ v, ∫ x, v ⬝ᵥ G x ∂gibbs U = 0 := fun v => by
    have h1 := half v
    have h2 := half (-v)
    simp only [neg_dotProduct, integral_neg, neg_neg] at h2
    linarith
  -- 3–4. the offset
  set μ := ∫ x, x ∂gibbs U with hμdef
  set δ := μ - xs with hδ
  have hid : Integrable (fun x : ι → ℝ => x) (gibbs U) :=
    integrable_pi_iff.2 fun k => (integrable_dot hK hV θ (Pi.single k 1)).congr
      (ae_of_all _ fun x => by simp only [single_dotProduct, one_mul])
  have hdotμ : ∀ w : ι → ℝ, ∫ x, w ⬝ᵥ x ∂gibbs U = w ⬝ᵥ μ := fun w => by
    have h := (dotL w).integral_comp_comm hid
    simpa only [dotL_apply] using h
  have hAs : (H xs)ᵀ = H xs := hHs xs
  obtain ⟨R, hR⟩ : ∃ R : (ι → ℝ) → ℝ,
      ∀ x, R x = δ ⬝ᵥ G x - ((H xs *ᵥ δ) ⬝ᵥ x - (H xs *ᵥ δ) ⬝ᵥ xs) := ⟨_, fun x => rfl⟩
  have i2 : Integrable (fun x => (H xs *ᵥ δ) ⬝ᵥ x - (H xs *ᵥ δ) ⬝ᵥ xs) (gibbs U) :=
    (integrable_dot hK hV θ (H xs *ᵥ δ)).sub (integrable_const _)
  have hRi : Integrable R (gibbs U) := by
    have e : R = fun x => δ ⬝ᵥ G x - ((H xs *ᵥ δ) ⬝ᵥ x - (H xs *ᵥ δ) ⬝ᵥ xs) := funext hR
    rw [e]
    exact (iS δ).sub i2
  have hRint : ∫ x, R x ∂gibbs U = -(δ ⬝ᵥ (H xs *ᵥ δ)) := by
    rw [integral_congr_ae (ae_of_all _ hR), integral_sub (iS δ) i2,
      integral_sub (integrable_dot hK hV θ (H xs *ᵥ δ)) (integrable_const _), integral_const,
      probReal_univ, one_smul, hES δ, hdotμ, ← dotProduct_sub, ← hδ,
      dotProduct_comm (H xs *ᵥ δ) δ]
    ring
  have hD0 : 0 ≤ δ ⬝ᵥ (H xs *ᵥ δ) := hAnn δ
  have hRb : ∀ x, -(R x)
      ≤ L / 2 * √(δ ⬝ᵥ (H xs *ᵥ δ)) * ((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) := fun x => by
    have hT := htay δ x (L * ((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) * √(δ ⬝ᵥ (H xs *ᵥ δ)))
      fun s hs => by
        have h1 := hTDs xs (x - xs) δ s hs
        have hsym : (H (xs + s • (x - xs)) - H xs)ᵀ = H (xs + s • (x - xs)) - H xs := by
          rw [transpose_sub, hHs, hHs]
        rw [dot_mulVec_symm hsym δ (x - xs)]
        exact h1
    have e : (H xs *ᵥ δ) ⬝ᵥ x - (H xs *ᵥ δ) ⬝ᵥ xs = δ ⬝ᵥ (H xs *ᵥ (x - xs)) := by
      rw [← dotProduct_sub, dotProduct_comm, dot_mulVec_symm hAs (x - xs) δ]
    rw [hR x, e]
    linarith [(abs_le.mp hT).1]
  have hmain : δ ⬝ᵥ (H xs *ᵥ δ) ≤ L / 2 * √(δ ⬝ᵥ (H xs *ᵥ δ)) * Fintype.card ι := by
    have h1 : -(∫ x, R x ∂gibbs U)
        ≤ ∫ x, L / 2 * √(δ ⬝ᵥ (H xs *ᵥ δ)) * ((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) ∂gibbs U := by
      rw [← integral_neg]
      exact integral_mono hRi.neg (hqi.const_mul _) hRb
    rw [hRint, neg_neg, integral_const_mul] at h1
    exact h1.trans (mul_le_mul_of_nonneg_left hEq
      (mul_nonneg (div_nonneg hL0 (by norm_num)) (Real.sqrt_nonneg _)))
  set X := L * Fintype.card ι / 2 with hX
  rcases hD0.eq_or_lt with h0 | hpos
  · rw [← h0]; positivity
  · have hs := Real.sqrt_pos.2 hpos
    have h1 : √(δ ⬝ᵥ (H xs *ᵥ δ)) * √(δ ⬝ᵥ (H xs *ᵥ δ)) ≤ √(δ ⬝ᵥ (H xs *ᵥ δ)) * X := by
      rw [Real.mul_self_sqrt hD0, hX]
      linarith
    have h2 := le_of_mul_le_mul_left h1 hs
    have h3 := mul_self_le_mul_self (Real.sqrt_nonneg _) h2
    rw [Real.mul_self_sqrt hD0] at h3
    rw [sq]; exact h3

end General

end TwoBlockGibbs.LogConcaveGroups
