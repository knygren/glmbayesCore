module

public import StatFoundations.Probability.MarkovRate
public import StatFoundations.Probability.TotalVariation.Tilt
public import StatFoundations.LinearAlgebra.SimultaneousDiag
public import Mathlib.MeasureTheory.Integral.Prod
public import Mathlib.Probability.Kernel.MeasurableIntegral

/-!
# Lower bounds on the `L²` rate from a monotone drift

* `markov_sq_le`, `markov_sq_le'`: a Markov kernel `m` with invariant
  probability `ν` is a contraction on `L²(ν)`: `‖mf‖ ≤ ‖f‖`. Hence the set
  defining `l2Rate m ν` is bounded by `1` and `l2Rate m ν ≥ 0`.
* `le_l2Rate`: a single mean-zero `f ∈ L²(ν)`, `f ≠ 0`, with
  `ρ²‖f‖² ≤ ‖mf‖²` gives `ρ ≤ l2Rate m ν`.
* `pair_integral`: `∬ (F x - F y)(G x - G y) dν dν = 2 Cov(F, G)`.
* `rate_lower_of_drift` (**the argument of Core 29, Theorem 3.1(4)**): on
  `ℝ^ι`, suppose `∫ wᵀy dm(x) = wᵀD(x)` for every `w` (the chain has drift
  `D` on linear functions) and, for some `P ≻ 0` and `ρ ≥ 0`,
  `ρ‖x - y‖²_P ≤ (x - y)ᵀP(D(x) - D(y))` for all `x, y`. If `ν` has finite
  second moments and no atoms, then `ρ ≤ l2Rate m ν`.

**Proof of the last.** Write `P = BᵀB` and `f_k(x) = (Bx)_k - E(Bx)_k`.
Then `mf_k(x) = (BD(x))_k - E(Bx)_k`, and integrating the drift inequality
over `ν ⊗ ν` with the pair identity gives
`Σ_k E[f_k · mf_k] ≥ ρ Σ_k E[f_k²]`. Since `ν` has no atoms, some `f_k` is
not zero, so some `k` has `E[f_k²] > 0` and `E[f_k · mf_k] ≥ ρE[f_k²]`; by
Cauchy–Schwarz `‖mf_k‖ ≥ ρ‖f_k‖`.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory Matrix Set Filter
open scoped ENNReal

namespace StatFoundations

section General

variable {α : Type*} [MeasurableSpace α]

/-- `(E X)² ≤ E X²`. -/
theorem jensen_sq {μ : Measure α} [IsProbabilityMeasure μ] {X : α → ℝ} (hX : MemLp X 2 μ) :
    (∫ x, X x ∂μ) ^ 2 ≤ ∫ x, X x ^ 2 ∂μ := by
  have h := variance_nonneg X μ
  rw [variance_eq_sub hX] at h
  have e : μ[X ^ 2] = ∫ x, X x ^ 2 ∂μ := rfl
  linarith

theorem memLp_two_of_lintegral' {μ : Measure α} {X : α → ℝ} (hXm : Measurable X)
    (h : ∫⁻ x, ENNReal.ofReal (X x ^ 2) ∂μ ≠ ⊤) : MemLp X 2 μ := by
  rw [memLp_two_iff_integrable_sq hXm.aestronglyMeasurable]
  exact ⟨(hXm.pow_const 2).aestronglyMeasurable,
    (hasFiniteIntegral_iff_ofReal (ae_of_all _ fun x => sq_nonneg _)).2 (lt_top_iff_ne_top.2 h)⟩

theorem ofReal_sq_integral_le {μ : Measure α} [IsProbabilityMeasure μ] {g : α → ℝ}
    (hg : Measurable g) :
    ENNReal.ofReal ((∫ y, g y ∂μ) ^ 2) ≤ ∫⁻ y, ENNReal.ofReal (g y ^ 2) ∂μ := by
  by_cases h : ∫⁻ y, ENNReal.ofReal (g y ^ 2) ∂μ = ⊤
  · rw [h]; exact le_top
  · have hL := memLp_two_of_lintegral' hg h
    rw [← ofReal_integral_eq_lintegral_ofReal hL.integrable_sq (ae_of_all _ fun y => sq_nonneg _)]
    exact ENNReal.ofReal_le_ofReal (jensen_sq hL)

variable (m : Kernel α α) [IsMarkovKernel m] {ν : Measure α}

/-- **`L²` contraction**, measurable form. -/
theorem markov_sq_le (hinv : m ∘ₘ ν = ν) {g : α → ℝ} (hg : Measurable g)
    (hL : MemLp g 2 ν) :
    MemLp (fun x => ∫ y, g y ∂m x) 2 ν ∧ ∫ x, (∫ y, g y ∂m x) ^ 2 ∂ν ≤ ∫ x, g x ^ 2 ∂ν := by
  have hKm : Measurable fun x => ∫ y, g y ∂m x :=
    (hg.stronglyMeasurable.integral_kernel (κ := m)).measurable
  have hg2 : Measurable fun y => ENNReal.ofReal (g y ^ 2) :=
    ENNReal.measurable_ofReal.comp (hg.pow_const 2)
  have hfin : ∫⁻ x, ENNReal.ofReal (g x ^ 2) ∂ν = ENNReal.ofReal (∫ x, g x ^ 2 ∂ν) :=
    (ofReal_integral_eq_lintegral_ofReal hL.integrable_sq (ae_of_all _ fun _ => sq_nonneg _)).symm
  have hbind : ∫⁻ x, ∫⁻ y, ENNReal.ofReal (g y ^ 2) ∂m x ∂ν
      = ∫⁻ y, ENNReal.ofReal (g y ^ 2) ∂ν := by
    conv_rhs => rw [← hinv]
    rw [Measure.lintegral_bind m.measurable.aemeasurable hg2.aemeasurable]
  have hle : ∫⁻ x, ENNReal.ofReal ((∫ y, g y ∂m x) ^ 2) ∂ν
      ≤ ENNReal.ofReal (∫ x, g x ^ 2 ∂ν) := by
    rw [← hfin, ← hbind]
    exact lintegral_mono fun x => ofReal_sq_integral_le hg
  have hne : ∫⁻ x, ENNReal.ofReal ((∫ y, g y ∂m x) ^ 2) ∂ν ≠ ⊤ :=
    ne_top_of_le_ne_top ENNReal.ofReal_ne_top hle
  refine ⟨memLp_two_of_lintegral' hKm hne, ?_⟩
  rw [integral_eq_lintegral_of_nonneg_ae (ae_of_all _ fun x => sq_nonneg _)
    (hKm.pow_const 2).aestronglyMeasurable]
  exact (ENNReal.toReal_mono ENNReal.ofReal_ne_top hle).trans_eq
    (ENNReal.toReal_ofReal (integral_nonneg fun x => sq_nonneg (g x)))

/-- **`L²` contraction** for every `f ∈ L²(ν)`. -/
theorem markov_sq_le' (hinv : m ∘ₘ ν = ν) {f : α → ℝ} (hf : MemLp f 2 ν) :
    ∫ x, (∫ y, f y ∂m x) ^ 2 ∂ν ≤ ∫ x, f x ^ 2 ∂ν := by
  set g := hf.aestronglyMeasurable.mk f
  have hgm : Measurable g := hf.aestronglyMeasurable.stronglyMeasurable_mk.measurable
  have hfg : f =ᵐ[ν] g := hf.aestronglyMeasurable.ae_eq_mk
  have hgL : MemLp g 2 ν := hf.ae_eq hfg
  have hN : ∀ᵐ x ∂ν, f =ᵐ[m x] g := by
    have h0 : ν {y | ¬ f y = g y} = 0 := ae_iff.mp hfg
    set N := toMeasurable ν {y | ¬ f y = g y}
    have hNm : MeasurableSet N := measurableSet_toMeasurable _ _
    have hN0 : ν N = 0 := by rw [measure_toMeasurable]; exact h0
    have hb : (m ∘ₘ ν) N = 0 := by rw [hinv]; exact hN0
    rw [Measure.bind_apply hNm m.measurable.aemeasurable] at hb
    have := (lintegral_eq_zero_iff (m.measurable_coe hNm)).mp hb
    filter_upwards [this] with x hx
    have hx' : m x N = 0 := hx
    exact ae_iff.mpr (measure_mono_null (subset_toMeasurable _ _) hx')
  have hK : (fun x => ∫ y, f y ∂m x) =ᵐ[ν] fun x => ∫ y, g y ∂m x := by
    filter_upwards [hN] with x hx
    exact integral_congr_ae hx
  have h1 : ∫ x, (∫ y, f y ∂m x) ^ 2 ∂ν = ∫ x, (∫ y, g y ∂m x) ^ 2 ∂ν :=
    integral_congr_ae (hK.fun_comp (· ^ 2))
  have h2 : ∫ x, f x ^ 2 ∂ν = ∫ x, g x ^ 2 ∂ν := integral_congr_ae (hfg.fun_comp (· ^ 2))
  rw [h1, h2]
  exact (markov_sq_le m hinv hgm hgL).2

omit [IsMarkovKernel m] in
theorem l2Rate_nonneg : 0 ≤ l2Rate m ν := by
  unfold l2Rate
  refine Real.sSup_nonneg fun r hr => ?_
  obtain ⟨f, -, -, -, rfl⟩ := hr
  positivity

/-- **One witness gives a lower bound on the rate.** -/
theorem le_l2Rate (hinv : m ∘ₘ ν = ν) {ρ : ℝ} (hρ : 0 ≤ ρ) {f : α → ℝ} (hf : MemLp f 2 ν)
    (hf0 : ∫ x, f x ∂ν = 0) (hpos : 0 < ∫ x, f x ^ 2 ∂ν)
    (h : ρ ^ 2 * ∫ x, f x ^ 2 ∂ν ≤ ∫ x, (∫ y, f y ∂m x) ^ 2 ∂ν) : ρ ≤ l2Rate m ν := by
  unfold l2Rate
  have hbdd : BddAbove {r | ∃ f : α → ℝ, MemLp f 2 ν ∧ ∫ x, f x ∂ν = 0 ∧
      0 < ∫ x, f x ^ 2 ∂ν ∧
      r = √(∫ x, (∫ y, f y ∂m x) ^ 2 ∂ν) / √(∫ x, f x ^ 2 ∂ν)} := by
    refine ⟨1, ?_⟩
    rintro r ⟨g, hg, -, hgpos, rfl⟩
    rw [div_le_one (Real.sqrt_pos.2 hgpos)]
    exact Real.sqrt_le_sqrt (markov_sq_le' m hinv hg)
  refine (le_csSup hbdd ⟨f, hf, hf0, hpos, rfl⟩).trans' ?_
  rw [le_div_iff₀ (Real.sqrt_pos.2 hpos)]
  calc ρ * √(∫ x, f x ^ 2 ∂ν) = √(ρ ^ 2 * ∫ x, f x ^ 2 ∂ν) := by
        rw [Real.sqrt_mul (sq_nonneg ρ), Real.sqrt_sq hρ]
    _ ≤ √(∫ x, (∫ y, f y ∂m x) ^ 2 ∂ν) := Real.sqrt_le_sqrt h

end General

section Pair

variable {α : Type*} [MeasurableSpace α] {μ : Measure α}

theorem integrable_mul_of_memLp_two {F G : α → ℝ} (hF : MemLp F 2 μ) (hG : MemLp G 2 μ) :
    Integrable (fun x => F x * G x) μ := by
  refine (hF.integrable_sq.add hG.integrable_sq).mono'
    (hF.aestronglyMeasurable.mul hG.aestronglyMeasurable) (ae_of_all _ fun x => ?_)
  show ‖F x * G x‖ ≤ F x ^ 2 + G x ^ 2
  rw [Real.norm_eq_abs, abs_mul]
  nlinarith [sq_nonneg (|F x| - |G x|), sq_abs (F x), sq_abs (G x), abs_nonneg (F x),
    abs_nonneg (G x)]

variable [IsProbabilityMeasure μ]

/-- **The pair identity.** `∬ (F x - F y)(G x - G y) = 2(E[FG] - E F · E G)`. -/
theorem pair_integral {F G : α → ℝ} (hF : MemLp F 2 μ) (hG : MemLp G 2 μ) :
    Integrable (fun p : α × α => (F p.1 - F p.2) * (G p.1 - G p.2)) (μ.prod μ) ∧
      ∫ p, (F p.1 - F p.2) * (G p.1 - G p.2) ∂μ.prod μ
        = 2 * (∫ x, F x * G x ∂μ - (∫ x, F x ∂μ) * ∫ x, G x ∂μ) := by
  have hFG := integrable_mul_of_memLp_two hF hG
  have hF1 := hF.integrable one_le_two
  have hG1 := hG.integrable one_le_two
  have i1 : Integrable (fun p : α × α => F p.1 * G p.1) (μ.prod μ) := hFG.comp_fst μ
  have i2 : Integrable (fun p : α × α => F p.2 * G p.2) (μ.prod μ) := hFG.comp_snd μ
  have i3 : Integrable (fun p : α × α => F p.1 * G p.2) (μ.prod μ) := hF1.mul_prod hG1
  have i4 : Integrable (fun p : α × α => F p.2 * G p.1) (μ.prod μ) :=
    (hG1.mul_prod hF1).congr (ae_of_all _ fun p => mul_comm _ _)
  have i12 : Integrable (fun p : α × α => F p.1 * G p.1 + F p.2 * G p.2) (μ.prod μ) :=
    i1.add i2
  have i123 : Integrable (fun p : α × α => F p.1 * G p.1 + F p.2 * G p.2 - F p.1 * G p.2)
      (μ.prod μ) := i12.sub i3
  have e : (fun p : α × α => (F p.1 - F p.2) * (G p.1 - G p.2))
      = fun p => F p.1 * G p.1 + F p.2 * G p.2 - F p.1 * G p.2 - F p.2 * G p.1 :=
    funext fun p => by ring
  refine ⟨by rw [e]; exact i123.sub i4, ?_⟩
  rw [e, integral_sub i123 i4, integral_sub i12 i3, integral_add i1 i2]
  have h1 : ∫ p, F p.1 * G p.1 ∂μ.prod μ = ∫ x, F x * G x ∂μ := by
    have := integral_fun_fst (μ := μ) (ν := μ) (fun x => F x * G x)
    simpa [probReal_univ] using this
  have h2 : ∫ p, F p.2 * G p.2 ∂μ.prod μ = ∫ x, F x * G x ∂μ := by
    have := integral_fun_snd (μ := μ) (ν := μ) (fun x => F x * G x)
    simpa [probReal_univ] using this
  have h3 : ∫ p, F p.1 * G p.2 ∂μ.prod μ = (∫ x, F x ∂μ) * ∫ x, G x ∂μ :=
    integral_prod_mul F G
  have h4 : ∫ p, F p.2 * G p.1 ∂μ.prod μ = (∫ x, F x ∂μ) * ∫ x, G x ∂μ := by
    have e4 : ∫ p, F p.2 * G p.1 ∂μ.prod μ = ∫ p, G p.1 * F p.2 ∂μ.prod μ :=
      integral_congr_ae (ae_of_all _ fun p : α × α => mul_comm (F p.2) (G p.1))
    rw [e4, integral_prod_mul G F]
    ring
  rw [h1, h2, h3, h4]
  ring

end Pair

section Drift

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- `P = BᵀB` with a left inverse of `B`, for `P ≻ 0`. -/
theorem exists_factor {P : Matrix ι ι ℝ} (hP : P.PosDef) :
    ∃ B R : Matrix ι ι ℝ, R * B = 1 ∧ ∀ a b, a ⬝ᵥ (P *ᵥ b) = (B *ᵥ a) ⬝ᵥ (B *ᵥ b) := by
  obtain ⟨R0, Ri, hRi, hW⟩ := exists_whitening hP
  have hPe : P = Ri * Riᴴ := by
    calc P = (Ri * R0) * P * (Ri * R0)ᴴ := by
          rw [hRi, Matrix.one_mul, conjTranspose_one, Matrix.mul_one]
      _ = Ri * (R0 * P * R0ᴴ) * Riᴴ := by
          rw [conjTranspose_mul]; simp only [Matrix.mul_assoc]
      _ = Ri * Riᴴ := by rw [hW, Matrix.mul_one]
  refine ⟨Riᴴ, R0ᴴ, ?_, fun a b => ?_⟩
  · rw [← conjTranspose_mul, hRi, conjTranspose_one]
  · rw [hPe, ← mulVec_mulVec, dotProduct_mulVec a Ri, conjTranspose_eq_transpose_of_trivial,
      ← mulVec_transpose]

variable (m : Kernel (ι → ℝ) (ι → ℝ)) [IsMarkovKernel m] {ν : Measure (ι → ℝ)}
  [IsProbabilityMeasure ν]

/-- **Core 29, Theorem 3.1(4), the argument.** A monotone drift on linear
functions bounds the `L²` rate from below. -/
theorem rate_lower_of_drift (hinv : m ∘ₘ ν = ν)
    (hmom : ∀ w : ι → ℝ, MemLp (fun x => w ⬝ᵥ x) 2 ν) (hatom : ∀ x, ν {x} = 0)
    (D : (ι → ℝ) → ι → ℝ) (hDi : ∀ x w, Integrable (fun y => w ⬝ᵥ y) (m x))
    (hD : ∀ x w, ∫ y, w ⬝ᵥ y ∂m x = w ⬝ᵥ D x)
    {P : Matrix ι ι ℝ} (hP : P.PosDef) {ρ : ℝ} (hρ : 0 ≤ ρ)
    (hdrift : ∀ x y, ρ * ((x - y) ⬝ᵥ (P *ᵥ (x - y))) ≤ (x - y) ⬝ᵥ (P *ᵥ (D x - D y))) :
    ρ ≤ l2Rate m ν := by
  obtain ⟨B, R, hRB, hB⟩ := exists_factor hP
  obtain ⟨b, hBk⟩ : ∃ b : ι → ι → ℝ, ∀ (v : ι → ℝ) k, (B *ᵥ v) k = b k ⬝ᵥ v :=
    ⟨fun k j => B k j, fun v k => rfl⟩
  set c : ι → ℝ := fun k => ∫ x, b k ⬝ᵥ x ∂ν with hc
  set f : ι → (ι → ℝ) → ℝ := fun k x => b k ⬝ᵥ x - c k with hf
  set G : ι → (ι → ℝ) → ℝ := fun k x => b k ⬝ᵥ D x - c k with hG
  have hfL : ∀ k, MemLp (f k) 2 ν := fun k => (hmom (b k)).sub (memLp_const _)
  have hfm : ∀ k, Measurable (f k) := fun k =>
    ((continuous_const.dotProduct continuous_id).sub continuous_const).measurable
  have hf0 : ∀ k, ∫ x, f k x ∂ν = 0 := fun k => by
    simp only [hf]
    rw [integral_sub ((hmom (b k)).integrable one_le_two) (integrable_const _), integral_const,
      probReal_univ, one_smul]
    exact sub_self _
  have hKf : ∀ k, (fun x => ∫ y, f k y ∂m x) = G k := fun k => funext fun x => by
    simp only [hf, hG]
    rw [integral_sub (hDi x (b k)) (integrable_const _), integral_const, probReal_univ,
      one_smul, hD]
  have hGL : ∀ k, MemLp (G k) 2 ν := fun k => by
    have := (markov_sq_le m hinv (hfm k) (hfL k)).1
    rwa [hKf k] at this
  -- the pair sums
  have hpair := fun k => pair_integral (hfL k) (hGL k)
  have hsq := fun k => pair_integral (hfL k) (hfL k)
  have hpt : ∀ p : (ι → ℝ) × (ι → ℝ),
      ρ * ∑ k, (f k p.1 - f k p.2) * (f k p.1 - f k p.2)
        ≤ ∑ k, (f k p.1 - f k p.2) * (G k p.1 - G k p.2) := by
    intro p
    have e1 : ∀ k, f k p.1 - f k p.2 = (B *ᵥ (p.1 - p.2)) k := fun k => by
      simp only [hf, hBk, dotProduct_sub]; ring
    have e2 : ∀ k, G k p.1 - G k p.2 = (B *ᵥ (D p.1 - D p.2)) k := fun k => by
      simp only [hG, hBk, dotProduct_sub]; ring
    simp only [e1, e2]
    have h := hdrift p.1 p.2
    rw [hB, hB] at h
    exact h
  set V : ι → ℝ := fun k => ∫ x, f k x * f k x ∂ν with hV
  set I : ι → ℝ := fun k => ∫ x, f k x * G k x ∂ν
  have hIk : ∀ k, ∫ p, (f k p.1 - f k p.2) * (G k p.1 - G k p.2) ∂ν.prod ν
      = 2 * I k := fun k => by rw [(hpair k).2, hf0 k, zero_mul, sub_zero]
  have hVk : ∀ k, ∫ p, (f k p.1 - f k p.2) * (f k p.1 - f k p.2) ∂ν.prod ν
      = 2 * V k := fun k => by rw [(hsq k).2, hf0 k, zero_mul, sub_zero]
  have hint := integral_mono
    ((integrable_finsetSum Finset.univ fun k _ => (hsq k).1).const_mul ρ)
    (integrable_finsetSum Finset.univ fun k _ => (hpair k).1) hpt
  rw [integral_const_mul, integral_finsetSum Finset.univ fun k _ => (hsq k).1,
    integral_finsetSum Finset.univ fun k _ => (hpair k).1] at hint
  simp only [hIk, hVk] at hint
  rw [← Finset.mul_sum, ← Finset.mul_sum] at hint
  have hV0 : ∀ k, 0 ≤ V k := fun k => integral_nonneg fun x => mul_self_nonneg _
  have hVsq : ∀ k, V k = ∫ x, f k x ^ 2 ∂ν := fun k => by
    simp only [hV, sq]
  have hCS : ∀ k, I k ≤ √(V k) * √(∫ x, G k x ^ 2 ∂ν) := fun k => by
    rw [hVsq]
    exact integral_mul_le_sqrt (hfL k).integrable_sq (hGL k).integrable_sq
      (integrable_mul_of_memLp_two (hfL k) (hGL k))
  -- nondegeneracy: some `V k > 0`
  have hne : ∃ k, 0 < V k := by
    by_contra hall
    push Not at hall
    have hz : ∀ k, f k =ᵐ[ν] 0 := fun k => by
      have h0 : ∫ x, f k x ^ 2 ∂ν = 0 := by rw [← hVsq]; exact le_antisymm (hall k) (hV0 k)
      have := (integral_eq_zero_iff_of_nonneg (fun x => sq_nonneg (f k x))
        (hfL k).integrable_sq).mp h0
      filter_upwards [this] with x hx
      simpa using hx
    have hall' : ∀ᵐ x ∂ν, ∀ k, f k x = 0 := ae_all_iff.mpr fun k => hz k
    have hpt0 : ∀ᵐ x ∂ν, x = R *ᵥ c := by
      filter_upwards [hall'] with x hx
      have hBx : B *ᵥ x = c := funext fun k => by
        have := hx k; simp only [hf] at this; rw [hBk]; linarith
      rw [← hBx, mulVec_mulVec, hRB, one_mulVec]
    have h1 : ν {R *ᵥ c}ᶜ = 0 := by
      rw [ae_iff] at hpt0
      simpa [Set.compl_def] using hpt0
    have h2 := hatom (R *ᵥ c)
    have h3 : ν univ = 0 := by
      rw [← Set.union_compl_self {R *ᵥ c}]
      exact measure_union_null h2 h1
    simp at h3
  -- pigeonhole
  have hsum' : ρ * ∑ k, V k ≤ ∑ k, I k := by linarith
  obtain ⟨k, hk, hkI⟩ : ∃ k, 0 < V k ∧ ρ * V k ≤ I k := by
    by_contra hno
    push Not at hno
    obtain ⟨k0, hk0⟩ := hne
    have hle : ∀ k, I k - ρ * V k ≤ 0 := fun k => by
      rcases (hV0 k).eq_or_lt with h0 | hpos
      · have := hCS k
        rw [← h0, Real.sqrt_zero, zero_mul] at this
        rw [← h0, mul_zero]; linarith
      · linarith [hno k hpos]
    have hlt : I k0 - ρ * V k0 < 0 := by linarith [hno k0 hk0]
    have hs := Finset.sum_lt_sum (s := Finset.univ) (f := fun k => I k - ρ * V k)
      (g := fun _ => (0 : ℝ)) (fun k _ => hle k) ⟨k0, Finset.mem_univ _, hlt⟩
    simp only [Finset.sum_const_zero] at hs
    rw [Finset.sum_sub_distrib, ← Finset.mul_sum] at hs
    linarith
  -- Cauchy–Schwarz
  have hsV := Real.sqrt_pos.2 hk
  have hG2 : 0 ≤ ∫ x, G k x ^ 2 ∂ν := integral_nonneg fun x => sq_nonneg _
  have hroot : ρ * √(V k) ≤ √(∫ x, G k x ^ 2 ∂ν) := by
    have h := hkI.trans (hCS k)
    have h' : ρ * √(V k) * √(V k) ≤ √(∫ x, G k x ^ 2 ∂ν) * √(V k) := by
      calc ρ * √(V k) * √(V k) = ρ * (√(V k) * √(V k)) := by ring
        _ = ρ * V k := by rw [Real.mul_self_sqrt (hV0 k)]
        _ ≤ √(V k) * √(∫ x, G k x ^ 2 ∂ν) := h
        _ = √(∫ x, G k x ^ 2 ∂ν) * √(V k) := by ring
    exact le_of_mul_le_mul_right h' hsV
  have hsq2 : ρ ^ 2 * V k ≤ ∫ x, G k x ^ 2 ∂ν := by
    have h := mul_self_le_mul_self (mul_nonneg hρ (Real.sqrt_nonneg _)) hroot
    rw [Real.mul_self_sqrt hG2, mul_mul_mul_comm, Real.mul_self_sqrt (hV0 k)] at h
    rw [sq]; exact h
  refine le_l2Rate m hinv hρ (hfL k) (hf0 k) (by rw [← hVsq]; exact hk) ?_
  have e : ∫ x, (∫ y, f k y ∂m x) ^ 2 ∂ν = ∫ x, G k x ^ 2 ∂ν :=
    integral_congr_ae (ae_of_all _ fun x => by rw [← hKf k])
  rw [e, ← hVsq]
  exact hsq2

end Drift

end StatFoundations
