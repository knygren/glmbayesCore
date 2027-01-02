module

public import StatFoundations.Probability.Coupling
public import Mathlib.MeasureTheory.Measure.Prokhorov
public import Mathlib.MeasureTheory.Measure.Portmanteau
public import Mathlib.MeasureTheory.Measure.LevyProkhorovMetric
public import Mathlib.MeasureTheory.Measure.Tight
public import Mathlib.MeasureTheory.Integral.Layercake
public import Mathlib.Topology.MetricSpace.Polish
public import Mathlib.Topology.Semicontinuity.Basic

/-!
# Existence of optimal couplings (Villani 2009, Theorem 4.1)

**`exists_optimal_coupling`.** On a Polish space `X`, for a lower
semicontinuous cost `c : X → X → [0, ∞]` and probability measures `μ`, `ν`,
some coupling `π` of `μ` and `ν` attains `optCost c μ ν = inf_π ∫ c dπ`.
This is Villani (2009), Theorem 4.1 (Core 29's E3).

**Proof** (Villani's).

1. *Lower semicontinuity of the cost* (`lintegral_le_liminf_of_lsc`): if
   `πₙ → π` weakly, `∫ c dπ ≤ liminf ∫ c dπₙ`. For real `c ≥ 0` this is the
   layer-cake formula with the portmanteau bound on the open sets
   `{c > t}`; for `[0, ∞]`-valued `c`, truncate at `N` and let `N → ∞`.
2. *The couplings form a compact set* of probability measures on `X × X`:
   it is closed (the marginal maps are continuous) and tight (its marginals
   are the single measures `μ` and `ν`, which are tight on a Polish space),
   so compact by Prokhorov's theorem (Mathlib,
   `isCompact_closure_of_isTightMeasureSet`).
3. A minimizing sequence has a convergent subsequence; by step 1 its limit
   is optimal.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory Filter Topology Set
open scoped ENNReal

namespace StatFoundations

section LowerSemicontinuity

variable {Ω : Type*} [MeasurableSpace Ω] [TopologicalSpace Ω] [OpensMeasurableSpace Ω]

/-- **Portmanteau for lower semicontinuous real integrands.** -/
theorem lintegral_ofReal_le_liminf_of_lsc {μ : Measure Ω} {μs : ℕ → Measure Ω} {f : Ω → ℝ}
    (hf : LowerSemicontinuous f) (hf0 : 0 ≤ f)
    (h_opens : ∀ G, IsOpen G → μ G ≤ atTop.liminf (fun i ↦ μs i G)) :
    ∫⁻ x, ENNReal.ofReal (f x) ∂μ
      ≤ atTop.liminf (fun i ↦ ∫⁻ x, ENNReal.ofReal (f x) ∂(μs i)) := by
  have hfm : Measurable f := hf.measurable
  simp_rw [lintegral_eq_lintegral_meas_lt _ (Eventually.of_forall hf0) hfm.aemeasurable]
  calc ∫⁻ (t : ℝ) in Set.Ioi 0, μ {a | t < f a}
      ≤ ∫⁻ (t : ℝ) in Set.Ioi 0, atTop.liminf (fun i ↦ (μs i) {a | t < f a}) :=
        lintegral_mono fun t ↦ h_opens _ (hf.isOpen_preimage t)
    _ ≤ atTop.liminf (fun i ↦ ∫⁻ (t : ℝ) in Set.Ioi 0, (μs i) {a | t < f a}) :=
        lintegral_liminf_le (fun n ↦ Antitone.measurable (fun s t hst ↦
          measure_mono (fun ω hω ↦ lt_of_le_of_lt hst hω)))

/-- **Portmanteau for lower semicontinuous `[0, ∞]`-valued integrands.** -/
theorem lintegral_le_liminf_of_lsc {μ : Measure Ω} {μs : ℕ → Measure Ω} {f : Ω → ℝ≥0∞}
    (hf : LowerSemicontinuous f)
    (h_opens : ∀ G, IsOpen G → μ G ≤ atTop.liminf (fun i ↦ μs i G)) :
    ∫⁻ x, f x ∂μ ≤ atTop.liminf (fun i ↦ ∫⁻ x, f x ∂(μs i)) := by
  have hN : ∀ (N : ℕ) x, min (f x) N ≠ ⊤ := fun N x =>
    ne_top_of_le_ne_top (ENNReal.natCast_ne_top N) (min_le_right _ _)
  have htr : ∀ N : ℕ, LowerSemicontinuous fun x => (min (f x) N).toReal := by
    intro N x y hy
    rcases lt_or_ge y 0 with hy0 | hy0
    · exact Eventually.of_forall fun x' => hy0.trans_le ENNReal.toReal_nonneg
    · have hmin : LowerSemicontinuous fun x => f x ⊓ (N : ℝ≥0∞) :=
        hf.inf lowerSemicontinuous_const
      have h1 : ENNReal.ofReal y < f x ⊓ (N : ℝ≥0∞) := by
        rw [← ENNReal.ofReal_toReal (hN N x)]
        exact (ENNReal.ofReal_lt_ofReal_iff_of_nonneg hy0).2 hy
      filter_upwards [hmin x _ h1] with x' hx'
      rw [← ENNReal.ofReal_toReal (hN N x')] at hx'
      exact (ENNReal.ofReal_lt_ofReal_iff_of_nonneg hy0).1 hx'
  have hofr : ∀ (N : ℕ) x, ENNReal.ofReal (min (f x) N).toReal = min (f x) N := fun N x =>
    ENNReal.ofReal_toReal (hN N x)
  have hsup : ∀ x, f x = ⨆ N : ℕ, min (f x) N := by
    intro x
    refine le_antisymm ?_ (iSup_le fun N => min_le_left _ _)
    rcases eq_or_ne (f x) ⊤ with ht | ht
    · rw [ht]
      simp only [le_top, min_eq_right]
      exact ENNReal.iSup_natCast.ge
    · obtain ⟨N, hNx⟩ := ENNReal.exists_nat_gt ht
      exact le_iSup_of_le N (le_min le_rfl hNx.le)
  have hmono : Monotone fun (N : ℕ) x => min (f x) (N : ℝ≥0∞) := fun N M hNM x =>
    min_le_min le_rfl (Nat.cast_le.2 hNM)
  have hmeas : ∀ N : ℕ, Measurable fun x => min (f x) (N : ℝ≥0∞) := fun N =>
    hf.measurable.min measurable_const
  calc ∫⁻ x, f x ∂μ = ∫⁻ x, ⨆ N : ℕ, min (f x) N ∂μ := lintegral_congr fun x => hsup x
    _ = ⨆ N : ℕ, ∫⁻ x, min (f x) N ∂μ := lintegral_iSup hmeas hmono
    _ ≤ atTop.liminf (fun i ↦ ∫⁻ x, f x ∂(μs i)) := by
        refine iSup_le fun N => ?_
        have h := lintegral_ofReal_le_liminf_of_lsc (μ := μ) (μs := μs) (htr N)
          (fun x => ENNReal.toReal_nonneg) h_opens
        simp only [hofr] at h
        exact h.trans (liminf_le_liminf (Eventually.of_forall fun i =>
          lintegral_mono fun x => min_le_left _ _))

end LowerSemicontinuity

section Couplings

variable {X : Type*} [MeasurableSpace X]

theorem IsCoupling.isProbabilityMeasure {π : Measure (X × X)} {μ ν : Measure X}
    [IsProbabilityMeasure μ] (h : IsCoupling π μ ν) : IsProbabilityMeasure π := by
  constructor
  have h1 : (π.map Prod.fst) univ = μ univ := by rw [h.1]
  rw [Measure.map_apply measurable_fst MeasurableSet.univ, preimage_univ] at h1
  rw [h1, measure_univ]

theorem isCoupling_prod (μ ν : Measure X) [IsProbabilityMeasure μ] [IsProbabilityMeasure ν] :
    IsCoupling (μ.prod ν) μ ν :=
  ⟨by rw [Measure.map_fst_prod, measure_univ, one_smul],
    by rw [Measure.map_snd_prod, measure_univ, one_smul]⟩

end Couplings

section Villani41

variable {X : Type*} [TopologicalSpace X] [PolishSpace X] [MeasurableSpace X] [BorelSpace X]

/-- **Villani (2009), Theorem 4.1** (Core 29's E3): optimal couplings exist
for lower semicontinuous costs on Polish spaces. -/
theorem exists_optimal_coupling (c : X → X → ℝ≥0∞)
    (hc : LowerSemicontinuous fun z : X × X => c z.1 z.2) (μ ν : Measure X)
    [IsProbabilityMeasure μ] [IsProbabilityMeasure ν] :
    ∃ π : Measure (X × X), IsCoupling π μ ν ∧ ∫⁻ z, c z.1 z.2 ∂π = optCost c μ ν := by
  let := TopologicalSpace.upgradeIsCompletelyPseudoMetrizable X
  have hprod := isCoupling_prod μ ν
  rcases eq_or_ne (optCost c μ ν) ⊤ with htop | hfin
  · exact ⟨μ.prod ν, hprod, le_antisymm (by rw [htop]; exact le_top) (optCost_le hprod)⟩
  -- a minimizing sequence of couplings
  have hseq : ∀ n : ℕ, ∃ π : Measure (X × X), IsCoupling π μ ν ∧
      ∫⁻ z, c z.1 z.2 ∂π < optCost c μ ν + ((n : ℝ≥0∞) + 1)⁻¹ := by
    intro n
    have hlt : optCost c μ ν < optCost c μ ν + ((n : ℝ≥0∞) + 1)⁻¹ :=
      ENNReal.lt_add_right hfin (ENNReal.inv_ne_zero.2 (by simp))
    obtain ⟨π, hπ⟩ := iInf_lt_iff.1 (show (⨅ (π : Measure (X × X)) (_ : IsCoupling π μ ν),
      ∫⁻ z, c z.1 z.2 ∂π) < _ from hlt)
    obtain ⟨hcpl, h2⟩ := iInf_lt_iff.1 hπ
    exact ⟨π, hcpl, h2⟩
  choose πs hπs using hseq
  let P : ℕ → ProbabilityMeasure (X × X) := fun n =>
    ⟨πs n, (hπs n).1.isProbabilityMeasure⟩
  -- the set of couplings, as probability measures
  let μP : ProbabilityMeasure X := ⟨μ, inferInstance⟩
  let νP : ProbabilityMeasure X := ⟨ν, inferInstance⟩
  let C : Set (ProbabilityMeasure (X × X)) :=
    (fun Q : ProbabilityMeasure (X × X) => Q.map Prod.fst) ⁻¹' {μP} ∩
      (fun Q : ProbabilityMeasure (X × X) => Q.map Prod.snd) ⁻¹' {νP}
  have hmemC : ∀ Q : ProbabilityMeasure (X × X), Q ∈ C ↔ IsCoupling (Q : Measure (X × X)) μ ν := by
    intro Q
    simp only [C, mem_inter_iff, mem_preimage, mem_singleton_iff, IsCoupling]
    constructor
    · rintro ⟨h1, h2⟩
      exact ⟨by rw [← ProbabilityMeasure.toMeasure_map, h1]; rfl,
        by rw [← ProbabilityMeasure.toMeasure_map, h2]; rfl⟩
    · rintro ⟨h1, h2⟩
      exact ⟨ProbabilityMeasure.toMeasure_injective (by rw [ProbabilityMeasure.toMeasure_map, h1]; rfl),
        ProbabilityMeasure.toMeasure_injective (by rw [ProbabilityMeasure.toMeasure_map, h2]; rfl)⟩
  have hCclosed : IsClosed C :=
    ((isClosed_singleton.preimage (ProbabilityMeasure.continuous_map continuous_fst)).inter
      (isClosed_singleton.preimage (ProbabilityMeasure.continuous_map continuous_snd)))
  -- tightness and Prokhorov
  have htight : IsTightMeasureSet {((Q : ProbabilityMeasure (X × X)) : Measure (X × X)) | Q ∈ C} := by
    refine IsTightMeasureSet.prodMk ?_ ?_
    · refine (isTightMeasureSet_singleton (μ := μ)).subset ?_
      rintro _ ⟨_, ⟨Q, hQ, rfl⟩, rfl⟩
      exact ((hmemC Q).1 hQ).1
    · refine (isTightMeasureSet_singleton (μ := ν)).subset ?_
      rintro _ ⟨_, ⟨Q, hQ, rfl⟩, rfl⟩
      exact ((hmemC Q).1 hQ).2
  have hCcpt : IsCompact C := by
    have h := isCompact_closure_of_isTightMeasureSet htight
    rwa [hCclosed.closure_eq] at h
  obtain ⟨Q, hQC, φ, hφ, hlim⟩ :=
    hCcpt.tendsto_subseq (fun n => (hmemC (P n)).2 (hπs n).1)
  refine ⟨Q, (hmemC Q).1 hQC, le_antisymm ?_ (optCost_le ((hmemC Q).1 hQC))⟩
  -- lower semicontinuity along the subsequence
  have hopen : ∀ G, IsOpen G →
      (Q : Measure (X × X)) G ≤ atTop.liminf (fun i ↦ ((P (φ i) : Measure (X × X))) G) :=
    fun G hG => ProbabilityMeasure.le_liminf_measure_open_of_tendsto hlim hG
  have h1 := lintegral_le_liminf_of_lsc hc hopen
  refine h1.trans ?_
  have hbound : ∀ i, ∫⁻ z, c z.1 z.2 ∂(P (φ i) : Measure (X × X))
      ≤ optCost c μ ν + ((i : ℝ≥0∞) + 1)⁻¹ := by
    intro i
    refine (hπs (φ i)).2.le.trans (add_le_add le_rfl (ENNReal.inv_le_inv.2 ?_))
    exact add_le_add (Nat.cast_le.2 (hφ.id_le i)) le_rfl
  have hto : Tendsto (fun i : ℕ => optCost c μ ν + ((i : ℝ≥0∞) + 1)⁻¹) atTop
      (𝓝 (optCost c μ ν)) := by
    have h0 : Tendsto (fun i : ℕ => ((i : ℝ≥0∞) + 1)⁻¹) atTop (𝓝 0) := by
      have := ENNReal.tendsto_inv_nat_nhds_zero.comp (tendsto_add_atTop_nat 1)
      simpa [Function.comp_def, Nat.cast_add, Nat.cast_one] using this
    simpa using (tendsto_const_nhds (x := optCost c μ ν)).add h0
  calc atTop.liminf (fun i ↦ ∫⁻ z, c z.1 z.2 ∂(P (φ i) : Measure (X × X)))
      ≤ atTop.liminf (fun i : ℕ => optCost c μ ν + ((i : ℝ≥0∞) + 1)⁻¹) :=
        liminf_le_liminf (Eventually.of_forall hbound)
    _ = optCost c μ ν := hto.liminf_eq

end Villani41

end StatFoundations
