module

public import TwoBlockGibbs.LogConcaveGroups.CramerRao
public import StatFoundations.Analysis.ConvexSmooth

/-!
# Core 29, Proposition F.3(a): the curvature-ratio offset bound

**Proposition F.3(a)** (`propositionF3a`). Let `X ∝ e^{-U}` on `ℝ^ι`, with
`U = V - θᵀx`, `U` `K`-strongly convex (`K ≻ 0`), and `½xᵀK_hi x - U`
convex (a curvature ceiling `K_hi ≻ 0`). Let `m` be the mode, `μ = EX`,
`δ = μ - m`, `M̄ = ½(K + K_hi)`. If `ϑ ≥ 0` and `c ≥ 0` satisfy

* `½(K_hi - K) ⪯ ϑ M̄` (so `ϑ ≥ λ_max(M̄^{-1/2}Δ_K M̄^{-1/2})`), and
* `M̄ ⪯ c K` (so `c ≥ λ_max(K^{-1/2}M̄K^{-1/2})`),

then `‖δ‖²_{M̄} ≤ ϑ² c q`.

The paper states the bound with the two largest eigenvalues; here `ϑ` and
`c` are any valid constants, and the eigenvalues are the least ones.

**Proof.** Shift the curvature range to `[(1 - ϑ)M̄, (1 + ϑ)M̄]`, which
contains `[K, K_hi]`. Then `f₁ = U - ½(1 - ϑ)xᵀM̄x` is convex with ceiling
`2ϑM̄`, so it has a gradient `g` (`StatFoundations.sandwich_of_ceiling`) that
is `1/(2ϑ)`-cocoercive in the geometry of `M̄` (`StatFoundations.cocoercive_S`).
Write `s(x) = g(x) + (1 - ϑ)M̄x` for the score of `U`.

1. `s(m) = 0`, since `m` minimizes `U`.
2. `E s(X) = 0`. By translation invariance and the upper bound
   `U(x + tv) ≤ U(x) + t s(x)ᵀv + ½(1 + ϑ)t²‖v‖²_{M̄}`,
   `E e^{-t s(X)ᵀv} ≤ e^{t²κ/2}`; with `e^y ≥ 1 + y` this gives
   `-t E s(X)ᵀv ≤ e^{t²κ/2} - 1`, and `t → 0` gives `E s(X)ᵀv ≥ 0` for every
   `v`. No integration by parts and no second derivatives are used.
3. `a(x) = s(x) - M̄(x - m) = (g(x) - g(m)) - ϑM̄(x - m)` has
   `‖a(x)‖_{M̄⁻¹} ≤ ϑ‖x - m‖_{M̄}` by cocoercivity.
4. `‖δ‖²_{M̄} = -E[a(X)ᵀδ] ≤ ‖δ‖_{M̄} ϑ E‖X - m‖_{M̄}`, and
   `E‖X - m‖²_{M̄} ≤ c E‖X - m‖²_K ≤ c q` (Lemma A.2(ii)).

Nothing is assumed.
-/

@[expose] public section

open Matrix MeasureTheory Set Filter StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

section General

variable {ι : Type} [Fintype ι] [DecidableEq ι]

omit [DecidableEq ι] in
theorem quad_add_of_symm {M : Matrix ι ι ℝ} (hM : Mᵀ = M) (x d : ι → ℝ) :
    (x + d) ⬝ᵥ (M *ᵥ (x + d)) = x ⬝ᵥ (M *ᵥ x) + 2 * ((M *ᵥ x) ⬝ᵥ d) + d ⬝ᵥ (M *ᵥ d) := by
  have e1 : x ⬝ᵥ (M *ᵥ d) = (M *ᵥ x) ⬝ᵥ d := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hM]
  have e2 : d ⬝ᵥ (M *ᵥ x) = (M *ᵥ x) ⬝ᵥ d := dotProduct_comm _ _
  simp only [mulVec_add, dotProduct_add, add_dotProduct]
  rw [e1, e2]
  ring

theorem quad_inv_sub {M : Matrix ι ι ℝ} (hM : M.PosDef) (w d : ι → ℝ) (t : ℝ) :
    (w - t • (M *ᵥ d)) ⬝ᵥ (M⁻¹ *ᵥ (w - t • (M *ᵥ d)))
      = w ⬝ᵥ (M⁻¹ *ᵥ w) - 2 * t * (w ⬝ᵥ d) + t ^ 2 * (d ⬝ᵥ (M *ᵥ d)) := by
  have hMs : Mᵀ = M := transpose_eq_of_posDef hM
  have hMis : (M⁻¹)ᵀ = M⁻¹ := by rw [transpose_nonsing_inv, hMs]
  have h1 : M⁻¹ *ᵥ (M *ᵥ d) = d := by
    rw [mulVec_mulVec, nonsing_inv_mul _ ((isUnit_iff_isUnit_det _).1 hM.isUnit), one_mulVec]
  have h2 : (M *ᵥ d) ⬝ᵥ (M⁻¹ *ᵥ w) = w ⬝ᵥ d := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hMis, h1, dotProduct_comm]
  have h3 : (M *ᵥ d) ⬝ᵥ d = d ⬝ᵥ (M *ᵥ d) := dotProduct_comm _ _
  simp only [mulVec_sub, mulVec_smul, h1, dotProduct_sub, sub_dotProduct, dotProduct_smul,
    smul_dotProduct, smul_eq_mul, h2, h3]
  ring

/-- **Core 29, Proposition F.3(a).** -/
theorem propositionF3a {K Kh : Matrix ι ι ℝ} (hK : K.PosDef) (hKh : Kh.PosDef)
    {V : (ι → ℝ) → ℝ} (hV : StrongConvexWith K V) (θ : ι → ℝ)
    (hUB : ConvexOn ℝ univ fun x => 1 / 2 * (x ⬝ᵥ (Kh *ᵥ x)) - tiltPot V θ x)
    {ϑ c : ℝ} (hϑ0 : 0 ≤ ϑ) (hc0 : 0 ≤ c)
    (hϑ : ∀ d, d ⬝ᵥ ((Kh - K) *ᵥ d) ≤ ϑ * (d ⬝ᵥ ((K + Kh) *ᵥ d)))
    (hc : ∀ d, d ⬝ᵥ ((K + Kh) *ᵥ d) ≤ 2 * c * (d ⬝ᵥ (K *ᵥ d)))
    {xs : ι → ℝ} (hmin : ∀ x, tiltPot V θ xs ≤ tiltPot V θ x) :
    ((∫ x, x ∂gibbs (tiltPot V θ)) - xs)
        ⬝ᵥ (((1 / 2 : ℝ) • (K + Kh)) *ᵥ ((∫ x, x ∂gibbs (tiltPot V θ)) - xs))
      ≤ ϑ ^ 2 * (c * Fintype.card ι) := by
  set U := tiltPot V θ with hUdef
  have hU : StrongConvexWith K U := strongConvexWith_tiltPot hV θ
  have hUc : Continuous U := hU.continuous
  have hUm : Measurable U := hUc.measurable
  have hμ : IsProbabilityMeasure (gibbs U) := isProbabilityMeasure_gibbs hK hU
  set Mb : Matrix ι ι ℝ := (1 / 2 : ℝ) • (K + Kh) with hMb
  have hMpd : Mb.PosDef := (hK.add hKh).smul (by norm_num)
  have hMs : Mbᵀ = Mb := transpose_eq_of_posDef hMpd
  have qM : ∀ d, d ⬝ᵥ (Mb *ᵥ d) = 1 / 2 * (d ⬝ᵥ (K *ᵥ d)) + 1 / 2 * (d ⬝ᵥ (Kh *ᵥ d)) :=
    fun d => by
      simp only [hMb, smul_mulVec, add_mulVec, dotProduct_smul, dotProduct_add, smul_eq_mul]
      ring
  have hϑ' : ∀ d, d ⬝ᵥ (Kh *ᵥ d) - d ⬝ᵥ (K *ᵥ d) ≤ ϑ * (d ⬝ᵥ (K *ᵥ d) + d ⬝ᵥ (Kh *ᵥ d)) :=
    fun d => by
      have h := hϑ d
      simpa only [sub_mulVec, add_mulVec, dotProduct_sub, dotProduct_add] using h
  -- the shifted curvature range
  have hlo : ConvexOn ℝ univ fun x => U x - 1 / 2 * (1 - ϑ) * (x ⬝ᵥ (Mb *ᵥ x)) := by
    have hB : ∀ x, 0 ≤ x ⬝ᵥ (((1 / 2 : ℝ) • (K - (1 - ϑ) • Mb)) *ᵥ x) := fun x => by
      simp only [smul_mulVec, sub_mulVec, dotProduct_smul, dotProduct_sub, smul_eq_mul, qM]
      nlinarith [hϑ' x]
    convert hU.2.add (convexOn_quad_of_nonneg hB) using 1
    funext x
    simp only [Pi.add_apply, smul_mulVec, sub_mulVec, dotProduct_smul, dotProduct_sub,
      smul_eq_mul]
    ring
  set C : Matrix ι ι ℝ := (2 * ϑ) • Mb with hC
  have hhi : ConvexOn ℝ univ fun b => qf C b - (U b - 1 / 2 * (1 - ϑ) * (b ⬝ᵥ (Mb *ᵥ b))) := by
    have hB : ∀ x, 0 ≤ x ⬝ᵥ (((1 / 2 : ℝ) • ((1 + ϑ) • Mb - Kh)) *ᵥ x) := fun x => by
      simp only [smul_mulVec, sub_mulVec, dotProduct_smul, dotProduct_sub, smul_eq_mul, qM]
      nlinarith [hϑ' x]
    convert hUB.add (convexOn_quad_of_nonneg hB) using 1
    funext x
    simp only [qf, hC, Pi.add_apply, smul_mulVec, sub_mulVec, dotProduct_smul, dotProduct_sub,
      smul_eq_mul, qM]
    ring
  choose g hg using sandwich_of_ceiling hlo hhi
  set f₁ : (ι → ℝ) → ℝ := fun x => U x - 1 / 2 * (1 - ϑ) * (x ⬝ᵥ (Mb *ᵥ x)) with hf₁
  have hS : ∀ x d, g x ⬝ᵥ d ≤ f₁ (x + d) - f₁ x ∧ f₁ (x + d) - f₁ x - g x ⬝ᵥ d ≤ qf C d := hg
  have hL : ∀ d, d ⬝ᵥ (C *ᵥ d) ≤ (2 * ϑ) * (d ⬝ᵥ (Mb *ᵥ d)) := fun d =>
    le_of_eq (by rw [hC, smul_mulVec, dotProduct_smul, smul_eq_mul])
  have hco := cocoercive_S hMpd (by linarith : 0 ≤ 2 * ϑ) hS hL
  -- the gradient is continuous
  have hL'0 : 0 ≤ ∑ i, ∑ j, |C i j| := by positivity
  have hgc : Continuous g := (lipschitzWith_of_lipschitz_sq hL'0
    (lipschitz_sq_of_sandwich hL'0 hS (quad_le_sum_abs_mul_dot C))).continuous
  -- the score of `U`
  obtain ⟨sc, hsc⟩ : ∃ sc : (ι → ℝ) → ι → ℝ, ∀ x, sc x = g x + (1 - ϑ) • (Mb *ᵥ x) :=
    ⟨_, fun x => rfl⟩
  have hscc : Continuous sc := by
    have e : sc = fun x => g x + (1 - ϑ) • (Mb *ᵥ x) := funext hsc
    have hmv : Continuous fun x : ι → ℝ => Mb *ᵥ x := continuous_const.matrix_mulVec continuous_id
    rw [e]
    exact hgc.add (hmv.const_smul (1 - ϑ))
  have hup : ∀ x d, U (x + d) - U x - sc x ⬝ᵥ d ≤ 1 / 2 * (1 + ϑ) * (d ⬝ᵥ (Mb *ᵥ d)) := by
    intro x d
    have h := (hS x d).2
    simp only [hf₁, qf, hC, smul_mulVec, dotProduct_smul, smul_eq_mul] at h
    rw [quad_add_of_symm hMs x d] at h
    rw [hsc, add_dotProduct, smul_dotProduct, smul_eq_mul]
    linarith
  -- 1. the score vanishes at the mode
  have hsc0 : sc xs = 0 := by
    have hq : ∀ d, 0 ≤ sc xs ⬝ᵥ d + 1 / 2 * (1 + ϑ) * (d ⬝ᵥ (Mb *ᵥ d)) := fun d => by
      have h1 := hup xs d
      have h2 := hmin (xs + d)
      linarith
    set s := sc xs
    have hss : s ⬝ᵥ s ≤ 0 := by
      refine le_zero_of_forall_small (b := 1 / 2 * (1 + ϑ) * (s ⬝ᵥ (Mb *ᵥ s)))
        fun t ht _ => ?_
      have h := hq (-(t • s))
      simp only [dotProduct_neg, dotProduct_smul, smul_eq_mul, mulVec_neg, mulVec_smul,
        neg_dotProduct, smul_dotProduct] at h
      have h' : t * (s ⬝ᵥ s) ≤ t * (t * (1 / 2 * (1 + ϑ) * (s ⬝ᵥ (Mb *ᵥ s)))) := by nlinarith
      exact le_of_mul_le_mul_left h' ht
    exact dotProduct_self_eq_zero.mp (le_antisymm hss (dot_self_nonneg' s))
  -- 2. the score has mean zero
  have hZ0 : gibbsNorm U ≠ 0 := gibbsNorm_ne_zero hUm
  have hZt : gibbsNorm U ≠ ⊤ := gibbsNorm_ne_top hK hU
  have hexpb : ∀ v : ι → ℝ, ∀ s : ℝ, 0 < s →
      Integrable (fun x => Real.exp (-(s * (sc x ⬝ᵥ v)))) (gibbs U) ∧
      ∫ x, Real.exp (-(s * (sc x ⬝ᵥ v))) ∂gibbs U
        ≤ Real.exp (s ^ 2 * ((1 + ϑ) * (v ⬝ᵥ (Mb *ᵥ v))) / 2) := by
    intro v s hs
    have hm : Measurable fun x => Real.exp (-(s * (sc x ⬝ᵥ v))) :=
      (Real.continuous_exp.comp
        ((continuous_const.mul (hscc.dotProduct continuous_const)).neg)).measurable
    have hpt : ∀ x, ENNReal.ofReal (Real.exp (-U x)) * ENNReal.ofReal (Real.exp (-(s * (sc x ⬝ᵥ v))))
        ≤ ENNReal.ofReal (Real.exp (s ^ 2 * ((1 + ϑ) * (v ⬝ᵥ (Mb *ᵥ v))) / 2))
          * ENNReal.ofReal (Real.exp (-U (x + s • v))) := by
      intro x
      rw [← ENNReal.ofReal_mul (Real.exp_pos _).le, ← ENNReal.ofReal_mul (Real.exp_pos _).le,
        ← Real.exp_add, ← Real.exp_add]
      refine ENNReal.ofReal_le_ofReal (Real.exp_le_exp.mpr ?_)
      have h := hup x (s • v)
      simp only [dotProduct_smul, smul_eq_mul, mulVec_smul, smul_dotProduct] at h
      nlinarith
    have hm2 : Measurable fun x => ENNReal.ofReal (Real.exp (-U (x + s • v))) :=
      (measurable_exp_neg hUm).comp (measurable_add_const (s • v))
    have hlint : ∫⁻ x, ENNReal.ofReal (Real.exp (-(s * (sc x ⬝ᵥ v)))) ∂gibbs U
        ≤ ENNReal.ofReal (Real.exp (s ^ 2 * ((1 + ϑ) * (v ⬝ᵥ (Mb *ᵥ v))) / 2)) := by
      rw [lintegral_gibbs (g := fun x => ENNReal.ofReal (Real.exp (-(s * (sc x ⬝ᵥ v))))) hUm
        (ENNReal.measurable_ofReal.comp hm)]
      calc (∫⁻ x, ENNReal.ofReal (Real.exp (-U x))
              * ENNReal.ofReal (Real.exp (-(s * (sc x ⬝ᵥ v))))) * (gibbsNorm U)⁻¹
          ≤ (∫⁻ x, ENNReal.ofReal (Real.exp (s ^ 2 * ((1 + ϑ) * (v ⬝ᵥ (Mb *ᵥ v))) / 2))
              * ENNReal.ofReal (Real.exp (-U (x + s • v)))) * (gibbsNorm U)⁻¹ :=
            mul_le_mul_of_nonneg_right (lintegral_mono hpt) zero_le
        _ = ENNReal.ofReal (Real.exp (s ^ 2 * ((1 + ϑ) * (v ⬝ᵥ (Mb *ᵥ v))) / 2))
              * (∫⁻ x, ENNReal.ofReal (Real.exp (-U x))) * (gibbsNorm U)⁻¹ := by
            rw [lintegral_const_mul _ hm2,
              lintegral_add_right_eq_self (fun x => ENNReal.ofReal (Real.exp (-U x))) (s • v)]
        _ = _ := by
            rw [mul_assoc, show (∫⁻ x, ENNReal.ofReal (Real.exp (-U x))) = gibbsNorm U from rfl,
              ENNReal.mul_inv_cancel hZ0 hZt, mul_one]
    have hint : Integrable (fun x => Real.exp (-(s * (sc x ⬝ᵥ v)))) (gibbs U) :=
      ⟨hm.aestronglyMeasurable, (hasFiniteIntegral_iff_ofReal
        (ae_of_all _ fun x => (Real.exp_pos _).le)).2 (hlint.trans_lt ENNReal.ofReal_lt_top)⟩
    refine ⟨hint, ?_⟩
    rw [integral_eq_lintegral_of_nonneg_ae (ae_of_all _ fun x => (Real.exp_pos _).le)
      hm.aestronglyMeasurable]
    exact (ENNReal.toReal_mono ENNReal.ofReal_ne_top hlint).trans_eq
      (ENNReal.toReal_ofReal (Real.exp_pos _).le)
  have iS : ∀ v, Integrable (fun x => sc x ⬝ᵥ v) (gibbs U) := fun v => by
    have h1 := (hexpb v 1 one_pos).1
    have h2 := (hexpb (-v) 1 one_pos).1
    refine (h1.add h2).mono' (hscc.dotProduct continuous_const).aestronglyMeasurable
      (ae_of_all _ fun x => ?_)
    simp only [one_mul, dotProduct_neg, neg_neg, Real.norm_eq_abs, Pi.add_apply]
    rcases le_total 0 (sc x ⬝ᵥ v) with h | h
    · rw [abs_of_nonneg h]
      linarith [Real.add_one_le_exp (sc x ⬝ᵥ v), Real.exp_pos (-(sc x ⬝ᵥ v))]
    · rw [abs_of_nonpos h]
      linarith [Real.add_one_le_exp (-(sc x ⬝ᵥ v)), Real.exp_pos (sc x ⬝ᵥ v)]
  have half : ∀ v, -(∫ x, sc x ⬝ᵥ v ∂gibbs U) ≤ 0 := by
    intro v
    have hκ0 : 0 ≤ (1 + ϑ) * (v ⬝ᵥ (Mb *ᵥ v)) :=
      mul_nonneg (by linarith) (by simpa using hMpd.posSemidef.dotProduct_mulVec_nonneg v)
    refine le_zero_of_forall_small (b := (1 + ϑ) * (v ⬝ᵥ (Mb *ᵥ v)) / 2
      * Real.exp ((1 + ϑ) * (v ⬝ᵥ (Mb *ᵥ v)) / 2)) fun s hs hs1 => ?_
    obtain ⟨hi, hle⟩ := hexpb v s hs
    have hlin : ∫ x, (1 - s * (sc x ⬝ᵥ v)) ∂gibbs U
        ≤ ∫ x, Real.exp (-(s * (sc x ⬝ᵥ v))) ∂gibbs U :=
      integral_mono ((integrable_const 1).sub ((iS v).const_mul s)) hi fun x => by
        linarith [Real.add_one_le_exp (-(s * (sc x ⬝ᵥ v)))]
    rw [integral_sub (integrable_const 1) ((iS v).const_mul s), integral_const, probReal_univ,
      one_smul, integral_const_mul] at hlin
    set κ := (1 + ϑ) * (v ⬝ᵥ (Mb *ᵥ v)) with hκ
    have hy : Real.exp (s ^ 2 * κ / 2) - 1 ≤ s ^ 2 * κ / 2 * Real.exp (s ^ 2 * κ / 2) := by
      have h0 := Real.add_one_le_exp (-(s ^ 2 * κ / 2))
      have h1 : Real.exp (s ^ 2 * κ / 2) * Real.exp (-(s ^ 2 * κ / 2)) = 1 := by
        rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
      have h2 := mul_le_mul_of_nonneg_left h0 (Real.exp_pos (s ^ 2 * κ / 2)).le
      rw [h1] at h2
      nlinarith
    have hs2 : s ^ 2 ≤ 1 := by nlinarith
    have hmono : Real.exp (s ^ 2 * κ / 2) ≤ Real.exp (κ / 2) :=
      Real.exp_le_exp.mpr (by nlinarith)
    have hc2 : s ^ 2 * κ / 2 * Real.exp (s ^ 2 * κ / 2) ≤ s ^ 2 * κ / 2 * Real.exp (κ / 2) :=
      mul_le_mul_of_nonneg_left hmono (by positivity)
    have h3 : s * -(∫ x, sc x ⬝ᵥ v ∂gibbs U) ≤ s * (s * (κ / 2 * Real.exp (κ / 2))) := by
      nlinarith
    exact le_of_mul_le_mul_left h3 hs
  have hES : ∀ v, ∫ x, sc x ⬝ᵥ v ∂gibbs U = 0 := fun v => by
    have h1 := half v
    have h2 := half (-v)
    simp only [dotProduct_neg, integral_neg, neg_neg] at h2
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
  have hsym : ∀ y, (Mb *ᵥ δ) ⬝ᵥ y = (Mb *ᵥ y) ⬝ᵥ δ := fun y => by
    rw [dotProduct_comm (Mb *ᵥ δ) y, dotProduct_mulVec y Mb δ, ← mulVec_transpose, hMs]
  obtain ⟨F, hF⟩ : ∃ F : (ι → ℝ) → ℝ,
      ∀ x, F x = sc x ⬝ᵥ δ - ((Mb *ᵥ δ) ⬝ᵥ x - (Mb *ᵥ δ) ⬝ᵥ xs) := ⟨_, fun x => rfl⟩
  have i2 : Integrable (fun x => (Mb *ᵥ δ) ⬝ᵥ x - (Mb *ᵥ δ) ⬝ᵥ xs) (gibbs U) :=
    (integrable_dot hK hV θ (Mb *ᵥ δ)).sub (integrable_const _)
  have hFi : Integrable F (gibbs U) := by
    have e : F = fun x => sc x ⬝ᵥ δ - ((Mb *ᵥ δ) ⬝ᵥ x - (Mb *ᵥ δ) ⬝ᵥ xs) := funext hF
    rw [e]
    exact (iS δ).sub i2
  have hFint : ∫ x, F x ∂gibbs U = -(δ ⬝ᵥ (Mb *ᵥ δ)) := by
    rw [integral_congr_ae (ae_of_all _ hF),
      integral_sub (iS δ) i2,
      integral_sub (integrable_dot hK hV θ (Mb *ᵥ δ)) (integrable_const _), integral_const,
      probReal_univ, one_smul, hES δ, hdotμ, ← dotProduct_sub, ← hδ, dotProduct_comm (Mb *ᵥ δ) δ]
    ring
  have hg0 : g xs = -((1 - ϑ) • (Mb *ᵥ xs)) := by
    have h := hsc xs
    rw [hsc0] at h
    exact eq_neg_of_add_eq_zero_left h.symm
  have ha : ∀ x, F x = (g x - g xs - ϑ • (Mb *ᵥ (x - xs))) ⬝ᵥ δ := fun x => by
    rw [hF, hsc x, hg0, hsym x, hsym xs]
    simp only [mulVec_sub, add_dotProduct, sub_dotProduct, smul_dotProduct, neg_dotProduct,
      smul_eq_mul]
    ring
  -- the quadratic `Y(x) = ‖x - m‖²_{M̄}`
  obtain ⟨Y, hY⟩ : ∃ Y : (ι → ℝ) → ℝ, ∀ x, Y x = (x - xs) ⬝ᵥ (Mb *ᵥ (x - xs)) :=
    ⟨_, fun x => rfl⟩
  have hYc : Continuous Y := by
    have e : Y = fun x => (x - xs) ⬝ᵥ (Mb *ᵥ (x - xs)) := funext hY
    rw [e]
    exact (continuous_id.sub continuous_const).dotProduct
      (continuous_const.matrix_mulVec (continuous_id.sub continuous_const))
  have hY0 : ∀ x, 0 ≤ Y x := fun x => by
    rw [hY]; simpa using hMpd.posSemidef.dotProduct_mulVec_nonneg (x - xs)
  have hD0 : 0 ≤ δ ⬝ᵥ (Mb *ᵥ δ) := by simpa using hMpd.posSemidef.dotProduct_mulVec_nonneg δ
  have hpt : ∀ x, -(F x) ≤ √(δ ⬝ᵥ (Mb *ᵥ δ)) * (ϑ * √(Y x)) := fun x => by
    rw [ha x]
    have hcx := hco xs x
    set w := g x - g xs with hw
    set a := w - ϑ • (Mb *ᵥ (x - xs)) with ha'
    have h1 : a ⬝ᵥ (Mb⁻¹ *ᵥ a) ≤ ϑ ^ 2 * Y x := by
      rw [ha', quad_inv_sub hMpd w (x - xs) ϑ, hY]
      nlinarith
    have ha0 : 0 ≤ a ⬝ᵥ (Mb⁻¹ *ᵥ a) := by
      simpa using hMpd.inv.posSemidef.dotProduct_mulVec_nonneg a
    have h2 := dot_sq_le hMpd a δ
    have h3 : (a ⬝ᵥ δ) ^ 2 ≤ (ϑ ^ 2 * Y x) * (δ ⬝ᵥ (Mb *ᵥ δ)) :=
      h2.trans (mul_le_mul_of_nonneg_right h1 hD0)
    have h4 := Real.abs_le_sqrt h3
    rw [Real.sqrt_mul (mul_nonneg (sq_nonneg _) (hY0 x)), Real.sqrt_mul (sq_nonneg _),
      Real.sqrt_sq hϑ0] at h4
    have := neg_le_abs (a ⬝ᵥ δ)
    nlinarith [Real.sqrt_nonneg (Y x), Real.sqrt_nonneg (δ ⬝ᵥ (Mb *ᵥ δ))]
  -- second moments (Lemma A.2(ii))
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
  have hEq : ∫ x, (x - xs) ⬝ᵥ (K *ᵥ (x - xs)) ∂gibbs U ≤ Fintype.card ι := by
    rw [integral_eq_lintegral_of_nonneg_ae (ae_of_all _ hq0) hqc.aestronglyMeasurable]
    exact (ENNReal.toReal_mono (ENNReal.natCast_ne_top _) hLq).trans_eq (ENNReal.toReal_natCast _)
  have hYK : ∀ x, Y x ≤ c * ((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) := fun x => by
    have h := hc (x - xs)
    rw [hY, qM]
    simp only [add_mulVec, dotProduct_add] at h
    linarith
  have hYi : Integrable Y (gibbs U) :=
    (hqi.const_mul c).mono' hYc.aestronglyMeasurable (ae_of_all _ fun x => by
      rw [Real.norm_eq_abs, abs_of_nonneg (hY0 x)]; exact hYK x)
  have hEY : ∫ x, Y x ∂gibbs U ≤ c * Fintype.card ι := by
    calc ∫ x, Y x ∂gibbs U ≤ ∫ x, c * ((x - xs) ⬝ᵥ (K *ᵥ (x - xs))) ∂gibbs U :=
          integral_mono hYi (hqi.const_mul c) hYK
      _ = c * ∫ x, (x - xs) ⬝ᵥ (K *ᵥ (x - xs)) ∂gibbs U := integral_const_mul _ _
      _ ≤ c * Fintype.card ι := mul_le_mul_of_nonneg_left hEq hc0
  obtain ⟨hsqi, hsqle⟩ := integral_sqrt_le hYc.measurable hY0 hYi.lintegral_lt_top.ne
  -- combine
  have hmain : δ ⬝ᵥ (Mb *ᵥ δ) ≤ √(δ ⬝ᵥ (Mb *ᵥ δ)) * (ϑ * √(∫ x, Y x ∂gibbs U)) := by
    have h1 : -(∫ x, F x ∂gibbs U) ≤ ∫ x, √(δ ⬝ᵥ (Mb *ᵥ δ)) * (ϑ * √(Y x)) ∂gibbs U := by
      rw [← integral_neg]
      exact integral_mono hFi.neg ((hsqi.const_mul ϑ).const_mul _) hpt
    rw [hFint, neg_neg, integral_const_mul, integral_const_mul] at h1
    refine h1.trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hsqle hϑ0)
      (Real.sqrt_nonneg _))
  set X := ϑ * √(∫ x, Y x ∂gibbs U) with hX
  have hX0 : 0 ≤ X := mul_nonneg hϑ0 (Real.sqrt_nonneg _)
  have hDX : δ ⬝ᵥ (Mb *ᵥ δ) ≤ X ^ 2 := by
    rcases hD0.eq_or_lt with h0 | hpos
    · rw [← h0]; positivity
    · have hs := Real.sqrt_pos.2 hpos
      have h1 : √(δ ⬝ᵥ (Mb *ᵥ δ)) * √(δ ⬝ᵥ (Mb *ᵥ δ)) ≤ √(δ ⬝ᵥ (Mb *ᵥ δ)) * X := by
        rw [Real.mul_self_sqrt hD0]; exact hmain
      have h2 := le_of_mul_le_mul_left h1 hs
      have h3 := mul_self_le_mul_self (Real.sqrt_nonneg _) h2
      rw [Real.mul_self_sqrt hD0] at h3
      rw [sq]; exact h3
  calc δ ⬝ᵥ (Mb *ᵥ δ) ≤ X ^ 2 := hDX
    _ = ϑ ^ 2 * ∫ x, Y x ∂gibbs U := by
        rw [hX, mul_pow, Real.sq_sqrt (integral_nonneg hY0)]
    _ ≤ ϑ ^ 2 * (c * Fintype.card ι) := mul_le_mul_of_nonneg_left hEY (sq_nonneg ϑ)

end General

end TwoBlockGibbs.LogConcaveGroups
