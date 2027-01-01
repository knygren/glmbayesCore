import Core27.Remark3
import Core27.Defs
import StatFoundations.Probability.Gaussian.Diagonal
import Core27.Lemma1

/-!
# Core 27, Layer 3: Lemma 2

**Lemma 2.** Suppose `Σ₁⁻¹ − Σ₂⁻¹ ⪰ 0`, let `1 ≤ k₁ ≤ … ≤ kₙ` be the
eigenvalues of `Σ₂^{1/2} Σ₁⁻¹ Σ₂^{1/2}`, `k₀ = 1`, and `rᵢ = kᵢ / kᵢ₋₁`. Then

    ‖N(μ, Σ₁), N(μ, Σ₂)‖_TV ≤ Σᵢ dᵢ,   dᵢ = dTerm (n + 1 − i) rᵢ.

Here indices are shifted by one (`i ↦ i + 1`), so the sum is
`Σ_{i < n} dTerm (n − i) (k (i+1) / k i)`, with `k : ℕ → ℝ`, `k 0 = 1`.

## Route (`PLAN.md` §2b)

* **Diagonal case** (`lemma2_diag`). The chain `Aᵢ⁻¹ = diag(vᵢ)`, with
  `vᵢ j = 1/k_{j+1}` for `j < i` and `1/kᵢ` otherwise, runs from
  `A₀⁻¹ = I` to `Aₙ⁻¹ = diag(1/k_{j+1})`.
  * 2.2 `tv_telescope`: the triangle inequality along the chain.
  * 2.3 (StatFoundations `Gaussian/Diagonal.lean`): consecutive laws agree for `j < i`, so each step
    is the TV of the spherical block `j ≥ i`, of size `m = n − i`.
  * 2.5–2.7 `tv_block`: on the block, Scheffé with the product densities
    (StatFoundations `Gaussian/Diagonal.lean` 2.4). One density exceeds the other exactly on the
    ball `‖x‖² ≤ t` (`dens_le_iff`), and each law gives the ball
    probability `erf_m(·)` by Remark 3 (`pi_gaussian_ball`, F7). The
    difference is exactly `dTerm m r`.
* **General case** (`lemma2`): map by a `W` with `W Σ₂ Wᴴ = 1`,
  `W Σ₁ Wᴴ = diag(1/k_{j+1})`, and remove the common mean by a translation.
  That such a `W` exists (with `k` the sorted eigenvalues, F8) is left for
  later (`lemma2_eigen` in `PLAN.md`), so here `W` and `k` are hypotheses.

**Assumptions.** F7 only, as the hypothesis `ChiNormLawAll` (the χ law in
every block dimension). Everything else is proved.
-/

open Real MeasureTheory ProbabilityTheory Set Matrix WithLp
open scoped RealInnerProductSpace ENNReal

open StatFoundations

namespace Core27

/-- **F7 (cited), in every dimension.** A named hypothesis, not an axiom. -/
def ChiNormLawAll : Prop := ∀ (J : Type) [Fintype J], ChiNormLaw J

/-! ### 2.2: telescoping -/

/-- **2.2.** `TV(Pₙ, P₀) ≤ Σ_{i<n} TV(P_{i+1}, Pᵢ)`. -/
theorem tv_telescope {Ω : Type*} [MeasurableSpace Ω] (P : ℕ → Measure Ω)
    [∀ i, IsProbabilityMeasure (P i)] (n : ℕ) :
    tv (P n) (P 0) ≤ ∑ i ∈ Finset.range n, tv (P (i + 1)) (P i) := by
  induction n with
  | zero => simp [tv_self]
  | succ n ih =>
    rw [Finset.sum_range_succ]
    have := tv_triangle (P (n + 1)) (P n) (P 0)
    linarith

/-! ### The spherical block -/

/-- The product of `m` centred 1-D normal densities with variance `v`. -/
lemma prod_gaussianPDFReal {J : Type*} [Fintype J] (v : NNReal) (z : J → ℝ) :
    ∏ j, gaussianPDFReal 0 v (z j)
      = (√(2 * π * v))⁻¹ ^ Fintype.card J * exp (-(∑ j, z j ^ 2) / (2 * v)) := by
  simp only [gaussianPDFReal, sub_zero]
  rw [Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, ← Real.exp_sum]
  congr 2
  rw [neg_div, Finset.sum_div, ← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun j _ => neg_div _ _

/-- **Where one block density exceeds the other.** For `0 < s < s'`, the
variance-`s'` density is at most the variance-`s` density exactly when
`Q ≤ m ln(s'/s) · s s'/(s' − s)`, with `Q = Σ xⱼ²`. -/
lemma dens_le_iff (m : ℕ) {s s' : ℝ} (hs : 0 < s) (hss : s < s') (Q : ℝ) :
    (√(2 * π * s'))⁻¹ ^ m * exp (-Q / (2 * s')) ≤ (√(2 * π * s))⁻¹ ^ m * exp (-Q / (2 * s))
      ↔ Q ≤ m * log (s' / s) * (s * s' / (s' - s)) := by
  have hs' : 0 < s' := hs.trans hss
  have hd : 0 < s' - s := by linarith
  have hπ : 0 < 2 * π := by positivity
  have hA : 0 < (√(2 * π * s'))⁻¹ ^ m * exp (-Q / (2 * s')) := by positivity
  have hB : 0 < (√(2 * π * s))⁻¹ ^ m * exp (-Q / (2 * s)) := by positivity
  have c1 : (√(2 * π * s'))⁻¹ ^ m ≠ 0 := by positivity
  have c2 : (√(2 * π * s))⁻¹ ^ m ≠ 0 := by positivity
  rw [← Real.log_le_log_iff hA hB, Real.log_mul c1 (Real.exp_pos _).ne',
    Real.log_mul c2 (Real.exp_pos _).ne', Real.log_pow, Real.log_pow, Real.log_exp, Real.log_exp,
    Real.log_inv, Real.log_inv, Real.log_sqrt (by positivity : (0 : ℝ) ≤ 2 * π * s'),
    Real.log_sqrt (by positivity : (0 : ℝ) ≤ 2 * π * s), Real.log_mul hπ.ne' hs'.ne',
    Real.log_mul hπ.ne' hs.ne', Real.log_div hs'.ne' hs.ne']
  obtain ⟨K, hKdef⟩ : ∃ K : ℝ, K = (s' - s) / (2 * s * s') := ⟨_, rfl⟩
  have hK : 0 < K := by rw [hKdef]; positivity
  have hQK : -Q / (2 * s') = -Q / (2 * s) + Q * K := by
    rw [hKdef]
    field_simp
    ring
  have hXK : (m : ℝ) * (log s' - log s) * (s * s' / (s' - s)) * K
      = (m : ℝ) * (log s' - log s) / 2 := by
    rw [hKdef]
    field_simp
  constructor
  · intro h
    by_contra hc
    push Not at hc
    have := mul_lt_mul_of_pos_right hc hK
    linarith
  · intro h
    have := mul_le_mul_of_nonneg_right h hK.le
    linarith

/-- `diag(c) x = c • x`. -/
lemma toEuclideanCLM_diagonal_const {J : Type*} [Fintype J] [DecidableEq J] (c : ℝ)
    (x : EuclideanSpace ℝ J) : toEuclideanCLM (𝕜 := ℝ) (diagonal fun _ : J => c) x = c • x := by
  ext j
  simp [mulVec_diagonal]

/-- **Ball probabilities of the block (2.6).** Under F7, for `v > 0` and
`α ≥ 0`, `Π_J N(0, v){‖x‖ ≤ α} = erf_m(α / √v / √2)`, `m = card J ≥ 1`. -/
theorem pi_gaussian_ball {J : Type} [Fintype J] [DecidableEq J] (hF7 : ChiNormLaw J)
    (hm : 1 ≤ Fintype.card J) {v : ℝ} (hv : 0 < v) {α : ℝ} (hα : 0 ≤ α) :
    (Measure.pi fun _ : J => gaussianReal 0 v.toNNReal).real (toLp 2 ⁻¹' {y | ‖y‖ ≤ α})
      = erfN (Fintype.card J) (α / √v / √2) := by
  have hsv : 0 < √v := Real.sqrt_pos.2 hv
  have hdiag := multivariateGaussian_diagonal (ι := J) (v := fun _ => v) (fun _ => hv.le)
  have hW : diagonal (fun _ : J => (√v)⁻¹) * diagonal (fun _ : J => v)
      * (diagonal fun _ : J => (√v)⁻¹)ᴴ = 1 := by
    rw [diagonal_conjTranspose, diagonal_mul_diagonal, diagonal_mul_diagonal, ← diagonal_one]
    congr 1
    funext j
    simp only [Pi.star_apply, star_trivial]
    rw [mul_comm ((√v)⁻¹) v, mul_assoc, ← mul_inv, Real.mul_self_sqrt hv.le,
      mul_inv_cancel₀ hv.ne']
  have h3 := remark3 hF7 hm 0 (PosSemidef.diagonal (d := fun _ : J => v) fun _ => hv.le) hW
    (α := α / √v) (by positivity)
  have hset : {x : EuclideanSpace ℝ J |
      ‖toEuclideanCLM (𝕜 := ℝ) (diagonal fun _ : J => (√v)⁻¹) (x - 0)‖ ≤ α / √v}
      = {y | ‖y‖ ≤ α} := by
    ext x
    simp only [mem_ofPred_eq, sub_zero, toEuclideanCLM_diagonal_const, norm_smul, norm_inv,
      Real.norm_eq_abs, abs_of_pos hsv]
    rw [div_eq_inv_mul]
    constructor
    · intro h
      exact le_of_mul_le_mul_left h (inv_pos.2 hsv)
    · intro h
      exact mul_le_mul_of_nonneg_left h (inv_pos.2 hsv).le
  rw [hset, hdiag] at h3
  rw [← h3]
  simp only [Measure.real]
  rw [← MeasurableEquiv.coe_toLp, MeasurableEquiv.map_apply]

/-- The block size `card {j : Fin n // a ≤ j} = n − a`. -/
lemma card_block (n a : ℕ) : Fintype.card {j : Fin n // a ≤ (j : ℕ)} = n - a := by
  rw [Fintype.card_subtype, ← Nat.card_Ico, ← Finset.card_map Fin.valEmbedding]
  congr 1
  ext x
  simp only [Finset.mem_map, Finset.mem_filter, Finset.mem_univ, true_and,
    Fin.valEmbedding_apply, Finset.mem_Ico]
  constructor
  · rintro ⟨j, hj, rfl⟩
    exact ⟨hj, j.2⟩
  · rintro ⟨h1, h2⟩
    exact ⟨⟨x, h2⟩, h1, rfl⟩

/-- **The spherical block (2.5–2.7).** Under F7, for `0 < s < s'`,
`TV(Π_J N(0, s), Π_J N(0, s')) = dTerm m (s'/s)`, `m = card J ≥ 1`. -/
theorem tv_block {J : Type} [Fintype J] [DecidableEq J] (hF7 : ChiNormLaw J)
    (hm : 1 ≤ Fintype.card J) {s s' : ℝ} (hs : 0 < s) (hss : s < s') :
    tv (Measure.pi fun _ : J => gaussianReal 0 s.toNNReal)
        (Measure.pi fun _ : J => gaussianReal 0 s'.toNNReal)
      = dTerm (Fintype.card J) (s' / s) := by
  have hs' : 0 < s' := hs.trans hss
  have hd : s' - s ≠ 0 := by linarith
  have hr : 1 < s' / s := (one_lt_div hs).2 hss
  have hlog : 0 < log (s' / s) := Real.log_pos hr
  have hs0 : s ≠ 0 := hs.ne'
  have hs'0 : s' ≠ 0 := hs'.ne'
  set t : ℝ := (Fintype.card J : ℝ) * log (s' / s) * (s * s' / (s' - s)) with htdef
  have hm0 : (0 : ℝ) < Fintype.card J := by exact_mod_cast hm
  have ht : 0 ≤ t := by
    rw [htdef]
    have : 0 < s' - s := by linarith
    exact mul_nonneg (mul_nonneg hm0.le hlog.le) (div_nonneg (mul_nonneg hs.le hs'.le) this.le)
  -- densities
  have hvs : s.toNNReal ≠ 0 := (Real.toNNReal_pos.2 hs).ne'
  have hvs' : s'.toNNReal ≠ 0 := (Real.toNNReal_pos.2 hs').ne'
  have hPs := pi_gaussianReal_withDensity (J := J) hvs
  have hPs' := pi_gaussianReal_withDensity (J := J) hvs'
  have hf : Measurable fun x : J → ℝ => ENNReal.ofReal (∏ j, gaussianPDFReal 0 s.toNNReal (x j)) :=
    Measurable.ennreal_ofReal
      (Finset.measurable_prod _ fun j _ => (measurable_gaussianPDFReal 0 _).comp
        (measurable_pi_apply j))
  have hg : Measurable fun x : J → ℝ =>
      ENNReal.ofReal (∏ j, gaussianPDFReal 0 s'.toNNReal (x j)) :=
    Measurable.ennreal_ofReal
      (Finset.measurable_prod _ fun j _ => (measurable_gaussianPDFReal 0 _).comp
        (measurable_pi_apply j))
  have : IsProbabilityMeasure ((Measure.pi fun _ : J => (volume : Measure ℝ)).withDensity
      fun x => ENNReal.ofReal (∏ j, gaussianPDFReal 0 s.toNNReal (x j))) :=
    hPs ▸ (inferInstance : IsProbabilityMeasure (Measure.pi fun _ : J => gaussianReal 0 s.toNNReal))
  have : IsProbabilityMeasure ((Measure.pi fun _ : J => (volume : Measure ℝ)).withDensity
      fun x => ENNReal.ofReal (∏ j, gaussianPDFReal 0 s'.toNNReal (x j))) :=
    hPs' ▸ (inferInstance : IsProbabilityMeasure (Measure.pi fun _ : J => gaussianReal 0 s'.toNNReal))
  have hS := scheffe' (Measure.pi fun _ : J => (volume : Measure ℝ)) hf hg
  rw [← hPs, ← hPs'] at hS
  -- the Scheffé set is the ball `‖x‖ ≤ √t`
  have hset : {x : J → ℝ | ENNReal.ofReal (∏ j, gaussianPDFReal 0 s'.toNNReal (x j))
      ≤ ENNReal.ofReal (∏ j, gaussianPDFReal 0 s.toNNReal (x j))}
      = toLp 2 ⁻¹' {y : EuclideanSpace ℝ J | ‖y‖ ≤ √t} := by
    ext z
    simp only [mem_ofPred_eq, mem_preimage]
    rw [ENNReal.ofReal_le_ofReal_iff
        (Finset.prod_nonneg fun j _ => gaussianPDFReal_nonneg 0 s.toNNReal (z j)),
      prod_gaussianPDFReal, prod_gaussianPDFReal, Real.coe_toNNReal _ hs.le,
      Real.coe_toNNReal _ hs'.le, dens_le_iff (Fintype.card J) hs hss, ← htdef]
    have hn : ‖toLp 2 z‖ ^ 2 = ∑ j, z j ^ 2 := by
      rw [EuclideanSpace.real_norm_sq_eq]
    rw [← hn]
    constructor
    · intro h
      calc ‖toLp 2 z‖ = √(‖toLp 2 z‖ ^ 2) := (Real.sqrt_sq (norm_nonneg _)).symm
        _ ≤ √t := Real.sqrt_le_sqrt h
    · intro h
      calc ‖toLp 2 z‖ ^ 2 ≤ √t ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h 2
        _ = t := Real.sq_sqrt ht
  rw [hS, hset, pi_gaussian_ball hF7 hm hs (Real.sqrt_nonneg t),
    pi_gaussian_ball hF7 hm hs' (Real.sqrt_nonneg t)]
  simp only [dTerm, hr, ↓reduceIte]
  have e1 : √t / √s / √2 = √(s' / s / (s' / s - 1) * ((Fintype.card J : ℝ) * log (s' / s) / 2)) := by
    rw [← Real.sqrt_div ht s, ← Real.sqrt_div (div_nonneg ht hs.le) 2]
    congr 1
    rw [htdef]
    field_simp
  have e2 : √t / √s' / √2 = √(1 / (s' / s - 1) * ((Fintype.card J : ℝ) * log (s' / s) / 2)) := by
    rw [← Real.sqrt_div ht s', ← Real.sqrt_div (div_nonneg ht hs'.le) 2]
    congr 1
    rw [htdef]
    field_simp
  rw [e1, e2]

/-! ### Lemma 2, diagonal case -/

/-- The variances of the chain: `vᵢ j = 1/k_{j+1}` for `j < i`, else `1/kᵢ`. -/
noncomputable def chainVar {n : ℕ} (k : ℕ → ℝ) (i : ℕ) (j : Fin n) : ℝ :=
  if (j : ℕ) < i then (k ((j : ℕ) + 1))⁻¹ else (k i)⁻¹

lemma chainVar_pos {n : ℕ} {k : ℕ → ℝ} (hk : ∀ i, 1 ≤ k i) (i : ℕ) (j : Fin n) :
    0 < chainVar k i j := by
  unfold chainVar
  split_ifs
  · exact inv_pos.2 (by linarith [hk ((j : ℕ) + 1)])
  · exact inv_pos.2 (by linarith [hk i])

/-- **One step of the chain.** Under F7, for `i < n`,
`TV(N(0, diag v_{i+1}), N(0, diag vᵢ)) = dTerm (n − i) (k_{i+1}/kᵢ)`. -/
theorem tv_chain_step (hF7 : ChiNormLawAll) {n : ℕ} {k : ℕ → ℝ} (hk : ∀ i, 1 ≤ k i)
    (hmono : Monotone k) {i : ℕ} (hi : i < n) :
    tv (multivariateGaussian (0 : EuclideanSpace ℝ (Fin n)) (diagonal (chainVar k (i + 1))))
        (multivariateGaussian 0 (diagonal (chainVar k i)))
      = dTerm (n - i) (k (i + 1) / k i) := by
  have hk0 : ∀ i, 0 < k i := fun i => by linarith [hk i]
  rw [tv_diagonal_block (fun j => (chainVar_pos hk _ j).le) (fun j => (chainVar_pos hk _ j).le)
    (fun j : Fin n => i ≤ (j : ℕ)) (fun j hj => by
      push Not at hj
      unfold chainVar
      rw [ite_eq_left (show (j : ℕ) < i + 1 by omega), ite_eq_left hj])]
  have hb1 : (fun j : {j : Fin n // i ≤ (j : ℕ)} => gaussianReal 0 (chainVar k (i + 1) (j : Fin n)).toNNReal)
      = fun _ => gaussianReal 0 ((k (i + 1))⁻¹).toNNReal := by
    funext j
    have h1 := j.2
    unfold chainVar
    split_ifs with h
    · have : ((j : Fin n) : ℕ) = i := by omega
      rw [this]
    · rfl
  have hb0 : (fun j : {j : Fin n // i ≤ (j : ℕ)} => gaussianReal 0 (chainVar k i (j : Fin n)).toNNReal)
      = fun _ => gaussianReal 0 ((k i)⁻¹).toNNReal := by
    funext j
    have h1 := j.2
    unfold chainVar
    rw [ite_eq_right (show ¬ (((j : Fin n) : ℕ) < i) by omega)]
  rw [hb1, hb0]
  have hcard := card_block n i
  have hm : 1 ≤ Fintype.card {j : Fin n // i ≤ (j : ℕ)} := by rw [hcard]; omega
  rcases (hmono (Nat.le_add_right i 1)).eq_or_lt with heq | hlt
  · -- `k i = k (i+1)`: the two laws coincide and `dTerm m 1 = 0`
    rw [← heq, tv_self, div_self (hk0 i).ne']
    simp [dTerm]
  · have hlt' : (k (i + 1))⁻¹ < (k i)⁻¹ := inv_strictAnti₀ (hk0 i) hlt
    rw [tv_block (hF7 _) hm (inv_pos.2 (hk0 (i + 1))) hlt', hcard, inv_div_inv]

/-- **Lemma 2, diagonal case.** Under F7, for `k : ℕ → ℝ` monotone with
`k 0 = 1`,
`TV(N(0, diag(1/k_{j+1})), N(0, I)) ≤ Σ_{i<n} dTerm (n − i) (k_{i+1}/kᵢ)`. -/
theorem lemma2_diag (hF7 : ChiNormLawAll) {n : ℕ} {k : ℕ → ℝ} (hk0 : k 0 = 1)
    (hmono : Monotone k) :
    tv (multivariateGaussian (0 : EuclideanSpace ℝ (Fin n))
          (diagonal fun j : Fin n => (k ((j : ℕ) + 1))⁻¹))
        (multivariateGaussian 0 1)
      ≤ ∑ i ∈ Finset.range n, dTerm (n - i) (k (i + 1) / k i) := by
  have hk : ∀ i, 1 ≤ k i := fun i => hk0 ▸ hmono (Nat.zero_le i)
  have hn : diagonal (chainVar k n) = diagonal fun j : Fin n => (k ((j : ℕ) + 1))⁻¹ := by
    congr 1
    funext j
    unfold chainVar
    rw [ite_eq_left j.2]
  have h0 : diagonal (chainVar (n := n) k 0) = 1 := by
    rw [← diagonal_one]
    congr 1
    funext j
    unfold chainVar
    rw [ite_eq_right (show ¬ ((j : ℕ) < 0) by omega), hk0, inv_one]
  rw [← hn, ← h0]
  calc _ ≤ ∑ i ∈ Finset.range n, tv
          (multivariateGaussian (0 : EuclideanSpace ℝ (Fin n)) (diagonal (chainVar k (i + 1))))
          (multivariateGaussian 0 (diagonal (chainVar k i))) :=
        tv_telescope (fun i => multivariateGaussian (0 : EuclideanSpace ℝ (Fin n))
          (diagonal (chainVar k i))) n
    _ = ∑ i ∈ Finset.range n, dTerm (n - i) (k (i + 1) / k i) :=
        Finset.sum_congr rfl fun i hi =>
          tv_chain_step hF7 hk hmono (Finset.mem_range.1 hi)

/-! ### Lemma 2, general case -/

/-- **Lemma 2.** Under F7, let `Σ₁, Σ₂ ⪰ 0`, and let `W`, `V` with `V W = 1`,
`W Σ₂ Wᴴ = 1` and `W Σ₁ Wᴴ = diag(1/k_{j+1})`, where `k` is monotone with
`k 0 = 1` (Core 27: `k` are the sorted eigenvalues of `Σ₂^{1/2}Σ₁⁻¹Σ₂^{1/2}`,
prepended with `k₀ = 1`). Then
`TV(N(μ, Σ₁), N(μ, Σ₂)) ≤ Σ_{i<n} dTerm (n − i) (k_{i+1}/kᵢ)`. -/
theorem lemma2 (hF7 : ChiNormLawAll) {n : ℕ} (μ : EuclideanSpace ℝ (Fin n))
    {S₁ S₂ : Matrix (Fin n) (Fin n) ℝ} (h₁ : S₁.PosSemidef) (h₂ : S₂.PosSemidef)
    {W V : Matrix (Fin n) (Fin n) ℝ} (hVW : V * W = 1) (hW₂ : W * S₂ * Wᴴ = 1)
    {k : ℕ → ℝ} (hW₁ : W * S₁ * Wᴴ = diagonal fun j : Fin n => (k ((j : ℕ) + 1))⁻¹)
    (hk0 : k 0 = 1) (hmono : Monotone k) :
    tv (multivariateGaussian μ S₁) (multivariateGaussian μ S₂)
      ≤ ∑ i ∈ Finset.range n, dTerm (n - i) (k (i + 1) / k i) := by
  rw [← tv_map_linear_eq _ _ hVW, multivariateGaussian_map_linear μ h₁ W,
    multivariateGaussian_map_linear μ h₂ W, hW₁, hW₂]
  have e1 : multivariateGaussian (toEuclideanCLM (𝕜 := ℝ) W μ)
        (diagonal fun j : Fin n => (k ((j : ℕ) + 1))⁻¹)
      = (multivariateGaussian 0 (diagonal fun j : Fin n => (k ((j : ℕ) + 1))⁻¹)).map
          (fun x => toEuclideanCLM (𝕜 := ℝ) W μ + x) := by
    rw [multivariateGaussian_map_const_add, add_zero]
  have e2 : multivariateGaussian (toEuclideanCLM (𝕜 := ℝ) W μ) (1 : Matrix (Fin n) (Fin n) ℝ)
      = (multivariateGaussian 0 1).map (fun x => toEuclideanCLM (𝕜 := ℝ) W μ + x) := by
    rw [multivariateGaussian_map_const_add, add_zero]
  rw [e1, e2]
  exact (tv_map_le _ _ (measurable_const_add _)).trans (lemma2_diag hF7 hk0 hmono)

end Core27
