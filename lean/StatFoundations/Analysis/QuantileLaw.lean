module

public import StatFoundations.Analysis.TiltQuantile
public import Mathlib.MeasureTheory.Function.StronglyMeasurable.Basic
public import Mathlib.MeasureTheory.Constructions.BorelSpace.Order
public import Mathlib.Topology.MetricSpace.Lipschitz

/-!
# Inversion sampling for positive densities on `ℝ`

Let `f : ℝ → [0, ∞]` be measurable, positive everywhere and integrable, and
let `q = densQuantile f` be the lower quantile function of the normalized
density `f / ∫ f`. If `U` is uniform on `(0, 1)`, then `q(U)` has density
`f / ∫ f` (`map_densQuantile`):

`(Unif(0,1)).map q = (∫ f)⁻¹ · (f · Lebesgue)`.

On the way: `q(u) ≤ x ⟺ u ∫ f ≤ ∫_{(-∞,x]} f` for `0 < u < 1`
(`densQuantile_le_iff`; this uses right-continuity of the distribution
function), `q = 0` outside `(0, 1)`, and `q` is measurable
(`measurable_densQuantile`).

For the tilts `g_s ∝ e^{sw - U(w)}` of `TiltQuantile.lean`
(`U - κw²/2` convex, `κ > 0`):

* `map_tiltQuantile`: `w_U(s)` with `U ~ Unif(0,1)` has law `g_s`;
* `continuous_tiltQuantile`: `s ↦ w_u(s)` is continuous, indeed
  `1/κ`-Lipschitz (Lemma A.3);
* `measurable_tiltQuantile`: `(s, u) ↦ w_u(s)` is jointly measurable
  (continuous in `s`, measurable in `u`).

These are what the coupling of Core 29, Theorem 3.1(1) needs: it draws
`wᵢ = w_{Uᵢ}(sᵢ)` with a common uniform for both copies.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory Set Filter
open scoped ENNReal NNReal Topology

namespace StatFoundations

variable {f : ℝ → ℝ≥0∞}

/-! ### The distribution function -/

theorem lintegral_Ioi_ne_zero (hf : Measurable f) (hpos : ∀ x, f x ≠ 0) (x : ℝ) :
    ∫⁻ t in Ioi x, f t ≠ 0 := by
  rw [← pos_iff_ne_zero, lintegral_pos_iff_support hf]
  have hs : Function.support f = univ := eq_univ_of_forall fun w => hpos w
  rw [hs, Measure.restrict_apply MeasurableSet.univ, univ_inter, Real.volume_Ioi]
  exact ENNReal.zero_lt_top

theorem lintegral_ne_zero_of_pos (hf : Measurable f) (hpos : ∀ x, f x ≠ 0) :
    ∫⁻ t, f t ≠ 0 :=
  ne_of_gt (lt_of_lt_of_le (pos_iff_ne_zero.2 (lintegral_Ioi_ne_zero hf hpos 0))
    (setLIntegral_le_lintegral _ _))

/-- `∫_{(-∞,x]} f < ∫ f`: the right tail has positive mass. -/
theorem lintegral_Iic_lt (hf : Measurable f) (hpos : ∀ x, f x ≠ 0) (hT : ∫⁻ t, f t ≠ ⊤)
    (x : ℝ) : ∫⁻ t in Iic x, f t < ∫⁻ t, f t := by
  have e : ∫⁻ t, f t = (∫⁻ t in Iic x, f t) + ∫⁻ t in Ioi x, f t := by
    rw [← compl_Iic, lintegral_add_compl _ measurableSet_Iic]
  rw [e]
  exact ENNReal.lt_add_right (ne_top_of_le_ne_top hT (setLIntegral_le_lintegral _ _))
    (lintegral_Ioi_ne_zero hf hpos x)

/-- **Right-continuity** of `x ↦ ∫_{(-∞,x]} f`, along `q + 1/(n+1)`. -/
theorem lintegral_Iic_right (hT : ∫⁻ t, f t ≠ ⊤) (q : ℝ) :
    Tendsto (fun n : ℕ => ∫⁻ t in Iic (q + 1 / ((n : ℝ) + 1)), f t) atTop
      (𝓝 (∫⁻ t in Iic q, f t)) := by
  have hanti : Antitone fun n : ℕ => Iic (q + 1 / ((n : ℝ) + 1)) := fun m n hmn => by
    have : (m : ℝ) ≤ n := by exact_mod_cast hmn
    exact Iic_subset_Iic.2 (by gcongr)
  have hfin : volume.withDensity f univ ≠ ⊤ := by
    rw [withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]
    exact hT
  have h := tendsto_measure_iInter_atTop (μ := volume.withDensity f)
    (fun _ => measurableSet_Iic.nullMeasurableSet) hanti
    ⟨0, ne_top_of_le_ne_top hfin (measure_mono (subset_univ _))⟩
  have hI : Iic q = ⋂ n : ℕ, Iic (q + 1 / ((n : ℝ) + 1)) := by
    ext t
    simp only [mem_Iic, mem_iInter]
    constructor
    · intro ht n
      have : (0 : ℝ) < 1 / ((n : ℝ) + 1) := by positivity
      linarith
    · intro ht
      by_contra hlt
      obtain ⟨n, hn⟩ := exists_nat_one_div_lt (sub_pos.2 (not_le.1 hlt))
      linarith [ht n]
  rw [← withDensity_apply _ measurableSet_Iic, hI]
  exact h.congr fun n => withDensity_apply _ measurableSet_Iic

/-! ### The quantile function -/

theorem densQuantile_le_iff (hf : Measurable f) (hpos : ∀ x, f x ≠ 0) (hT : ∫⁻ t, f t ≠ ⊤)
    {u : ℝ} (hu0 : 0 < u) (hu1 : u < 1) (x : ℝ) :
    densQuantile f u ≤ x ↔ ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic x, f t := by
  have hT0 := lintegral_ne_zero_of_pos hf hpos
  have hu1' : ENNReal.ofReal u < 1 := ENNReal.ofReal_lt_one.2 hu1
  have hu0' : ENNReal.ofReal u ≠ 0 := (ENNReal.ofReal_pos.2 hu0).ne'
  have hne : {x | ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic x, f t}.Nonempty := by
    have hlt : ENNReal.ofReal u * ∫⁻ t, f t < ∫⁻ t, f t := by
      simpa using (ENNReal.mul_lt_mul_iff_left hT0 hT).2 hu1'
    obtain ⟨x, hx⟩ := ((tendsto_order.1 (lintegral_Iic_tendsto_atTop (f := f))).1 _ hlt).exists
    exact ⟨x, hx.le⟩
  have hbdd : BddBelow {x | ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic x, f t} := by
    have hp : 0 < ENNReal.ofReal u * ∫⁻ t, f t := ENNReal.mul_pos hu0' hT0
    obtain ⟨x0, hx0⟩ := ((tendsto_order.1 (lintegral_Iic_tendsto_atBot hT)).2 _ hp).exists
    refine ⟨x0, fun x (hx : ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic x, f t) => ?_⟩
    by_contra hlt
    have hmono : ∫⁻ t in Iic x, f t ≤ ∫⁻ t in Iic x0, f t :=
      lintegral_mono_set (Iic_subset_Iic.2 (not_le.1 hlt).le)
    exact absurd (hx.trans hmono) (not_le.2 hx0)
  constructor
  · intro hq
    -- the infimum belongs to the set, by right-continuity
    have hc : ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic (densQuantile f u), f t := by
      refine ge_of_tendsto (lintegral_Iic_right hT (densQuantile f u))
        (Eventually.of_forall fun n => ?_)
      have hlt : sInf {x | ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic x, f t}
          < densQuantile f u + 1 / ((n : ℝ) + 1) := by
        unfold densQuantile
        exact lt_add_of_pos_right _ (by positivity)
      obtain ⟨z, (hz : ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic z, f t), hzlt⟩ :=
        exists_lt_of_csInf_lt hne hlt
      exact le_trans hz (lintegral_mono_set (Iic_subset_Iic.2 hzlt.le))
    exact hc.trans (lintegral_mono_set (Iic_subset_Iic.2 hq))
  · intro hx
    unfold densQuantile
    exact csInf_le hbdd hx

theorem densQuantile_of_nonpos {u : ℝ} (hu : u ≤ 0) : densQuantile f u = 0 := by
  unfold densQuantile
  have h : {x | ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic x, f t} = univ :=
    eq_univ_of_forall fun x => by
      simp only [mem_ofPred_eq, ENNReal.ofReal_of_nonpos hu, zero_mul, zero_le]
  rw [h]
  exact Real.sInf_of_not_bddBelow not_bddBelow_univ

theorem densQuantile_of_one_le (hf : Measurable f) (hpos : ∀ x, f x ≠ 0)
    (hT : ∫⁻ t, f t ≠ ⊤) {u : ℝ} (hu : 1 ≤ u) : densQuantile f u = 0 := by
  unfold densQuantile
  have h : {x | ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic x, f t} = ∅ :=
    eq_empty_of_forall_notMem fun x (hx : ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic x, f t) => by
      have h1 : ∫⁻ t, f t ≤ ENNReal.ofReal u * ∫⁻ t, f t := by
        calc ∫⁻ t, f t = 1 * ∫⁻ t, f t := (one_mul _).symm
          _ ≤ _ := by
            gcongr
            exact ENNReal.one_le_ofReal.2 hu
      exact absurd (le_trans h1 hx) (not_le.2 (lintegral_Iic_lt hf hpos hT x))
  rw [h, Real.sInf_empty]

theorem densQuantile_eq_zero_of_not (hf : Measurable f) (hpos : ∀ x, f x ≠ 0)
    (hT : ∫⁻ t, f t ≠ ⊤) {u : ℝ} (hu : ¬(0 < u ∧ u < 1)) : densQuantile f u = 0 := by
  rcases not_and_or.1 hu with h | h
  · exact densQuantile_of_nonpos (not_lt.1 h)
  · exact densQuantile_of_one_le hf hpos hT (not_lt.1 h)

theorem measurable_densQuantile (hf : Measurable f) (hpos : ∀ x, f x ≠ 0)
    (hT : ∫⁻ t, f t ≠ ⊤) : Measurable (densQuantile f) := by
  refine measurable_of_Iic fun x => ?_
  have e : densQuantile f ⁻¹' Iic x
      = (Ioo 0 1 ∩ {u | ENNReal.ofReal u * ∫⁻ t, f t ≤ ∫⁻ t in Iic x, f t})
        ∪ ((Ioo 0 1)ᶜ ∩ {_u | 0 ≤ x}) := by
    ext u
    simp only [mem_preimage, mem_Iic, mem_union, mem_inter_iff, mem_ofPred_eq, mem_compl_iff,
      mem_Ioo]
    by_cases hu : 0 < u ∧ u < 1
    · rw [densQuantile_le_iff hf hpos hT hu.1 hu.2]
      tauto
    · rw [densQuantile_eq_zero_of_not hf hpos hT hu]
      tauto
  rw [e]
  exact (measurableSet_Ioo.inter
    (measurableSet_le (ENNReal.measurable_ofReal.mul_const _) measurable_const)).union
    (measurableSet_Ioo.compl.inter (MeasurableSet.const _))

/-- **Inversion sampling.** For `U` uniform on `(0, 1)`, `q(U)` has density
`f / ∫ f`. -/
theorem map_densQuantile (hf : Measurable f) (hpos : ∀ x, f x ≠ 0) (hT : ∫⁻ t, f t ≠ ⊤) :
    (volume.restrict (Ioo (0 : ℝ) 1)).map (densQuantile f)
      = (∫⁻ t, f t)⁻¹ • volume.withDensity f := by
  have hT0 := lintegral_ne_zero_of_pos hf hpos
  have hm := measurable_densQuantile hf hpos hT
  refine Measure.ext_of_Iic _ _ fun x => ?_
  have hG : ∫⁻ t in Iic x, f t ≠ ⊤ := ne_top_of_le_ne_top hT (setLIntegral_le_lintegral _ _)
  have hr : (∫⁻ t in Iic x, f t) / ∫⁻ t, f t ≠ ⊤ := ENNReal.div_ne_top hG hT0
  have hr1 : ((∫⁻ t in Iic x, f t) / ∫⁻ t, f t).toReal < 1 := by
    refine ENNReal.toReal_lt_of_lt_ofReal ?_
    rw [ENNReal.ofReal_one]
    exact ENNReal.div_lt_of_lt_mul (by rw [one_mul]; exact lintegral_Iic_lt hf hpos hT x)
  have hset : densQuantile f ⁻¹' Iic x ∩ Ioo 0 1
      = Ioc 0 ((∫⁻ t in Iic x, f t) / ∫⁻ t, f t).toReal := by
    ext u
    simp only [mem_inter_iff, mem_preimage, mem_Iic, mem_Ioo, mem_Ioc]
    constructor
    · rintro ⟨hq, hu0, hu1⟩
      refine ⟨hu0, ?_⟩
      rw [densQuantile_le_iff hf hpos hT hu0 hu1,
        ← ENNReal.le_div_iff_mul_le (Or.inl hT0) (Or.inl hT)] at hq
      exact (ENNReal.ofReal_le_iff_le_toReal hr).1 hq
    · rintro ⟨hu0, hur⟩
      have hu1 : u < 1 := hur.trans_lt hr1
      refine ⟨?_, hu0, hu1⟩
      rw [densQuantile_le_iff hf hpos hT hu0 hu1,
        ← ENNReal.le_div_iff_mul_le (Or.inl hT0) (Or.inl hT)]
      exact (ENNReal.ofReal_le_iff_le_toReal hr).2 hur
  rw [Measure.map_apply hm measurableSet_Iic, Measure.restrict_apply (hm measurableSet_Iic), hset,
    Real.volume_Ioc, sub_zero, ENNReal.ofReal_toReal hr, smul_apply, smul_eq_mul,
    withDensity_apply _ measurableSet_Iic, ENNReal.div_eq_inv_mul]

/-! ### The tilts -/

variable {U : ℝ → ℝ} {κ : ℝ}

theorem tiltDens_ne_zero (s w : ℝ) : tiltDens U s w ≠ 0 :=
  (ENNReal.ofReal_pos.2 (Real.exp_pos _)).ne'

/-- `w_u(s) = 0` for `u ∉ (0, 1)`. -/
theorem tiltQuantile_eq_zero (hκ : 0 < κ) (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2)
    {u : ℝ} (hu : ¬(0 < u ∧ u < 1)) (s : ℝ) : tiltQuantile U s u = 0 :=
  densQuantile_eq_zero_of_not (measurable_tiltDens (continuous_of_convexOn_sub_sq hU) s)
    (tiltDens_ne_zero s) (lintegral_tilt_lt_top hκ hU s).ne hu

/-- **Inversion sampling for the tilts.** For `U ~ Unif(0,1)`, `w_U(s)` has
density `g_s ∝ e^{sw - U(w)}`. -/
theorem map_tiltQuantile (hκ : 0 < κ) (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2)
    (s : ℝ) :
    (volume.restrict (Ioo (0 : ℝ) 1)).map (tiltQuantile U s)
      = (∫⁻ w, tiltDens U s w)⁻¹ • volume.withDensity (tiltDens U s) :=
  map_densQuantile (measurable_tiltDens (continuous_of_convexOn_sub_sq hU) s)
    (tiltDens_ne_zero s) (lintegral_tilt_lt_top hκ hU s).ne

/-- `s ↦ w_u(s)` is continuous (`1/κ`-Lipschitz for `0 < u < 1`, by
Lemma A.3, and `0` otherwise). -/
theorem continuous_tiltQuantile (hκ : 0 < κ)
    (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2) (u : ℝ) :
    Continuous fun s => tiltQuantile U s u := by
  by_cases hu : 0 < u ∧ u < 1
  · refine (LipschitzWith.of_dist_le_mul (K := Real.toNNReal (1 / κ)) fun s s' => ?_).continuous
    rw [Real.dist_eq, Real.dist_eq, Real.coe_toNNReal _ (by positivity)]
    rcases le_total s s' with h | h
    · obtain ⟨h1, h2⟩ := tiltQuantile_mono_lipschitz hκ hU hu.1 hu.2 h
      rw [abs_sub_comm, abs_of_nonneg (sub_nonneg.2 h1), abs_sub_comm,
        abs_of_nonneg (sub_nonneg.2 h)]
      have e : (s' - s) / κ = 1 / κ * (s' - s) := by ring
      linarith
    · obtain ⟨h1, h2⟩ := tiltQuantile_mono_lipschitz hκ hU hu.1 hu.2 h
      rw [abs_of_nonneg (sub_nonneg.2 h1), abs_of_nonneg (sub_nonneg.2 h)]
      have e : (s - s') / κ = 1 / κ * (s - s') := by ring
      linarith
  · have h : (fun s => tiltQuantile U s u) = fun _ => 0 :=
      funext fun s => tiltQuantile_eq_zero hκ hU hu s
    rw [h]
    exact continuous_const

/-- `(s, u) ↦ w_u(s)` is jointly measurable. -/
theorem measurable_tiltQuantile (hκ : 0 < κ)
    (hU : ConvexOn ℝ univ fun w => U w - κ / 2 * w ^ 2) :
    Measurable fun x : ℝ × ℝ => tiltQuantile U x.1 x.2 :=
  measurable_uncurry_of_continuous_of_measurable (u := fun s u => tiltQuantile U s u)
    (fun u => continuous_tiltQuantile hκ hU u)
    (fun s => measurable_densQuantile (measurable_tiltDens (continuous_of_convexOn_sub_sq hU) s)
      (tiltDens_ne_zero s) (lintegral_tilt_lt_top hκ hU s).ne)

end StatFoundations
