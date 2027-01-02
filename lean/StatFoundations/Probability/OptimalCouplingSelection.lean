module

public import StatFoundations.Probability.OptimalCoupling
public import StatFoundations.Probability.ProbabilityMeasureSeparable
public import StatFoundations.Probability.MeasurableSelection
public import Mathlib.Probability.Kernel.Defs
public import Mathlib.Topology.MetricSpace.HausdorffDistance
public import Mathlib.Topology.Metrizable.Basic

/-!
# Measurable selection of optimal couplings (Villani 2009, Corollary 5.22)

**`exists_measurable_optimal_coupling`.** On a Polish space `X`, for a lower
semicontinuous cost `c` and Markov kernels `κ₁, κ₂ : Ω → X`, there is a
kernel `η : Ω → X × X` such that `η ω` is an optimal coupling of `κ₁ ω` and
`κ₂ ω` for every `ω`. This is Villani (2009), Corollary 5.22 (Core 29's E4),
for lower semicontinuous (not only continuous) costs.

**Proof.** Work in the space `Z` of probability measures on `X × X` with the
weak topology: metrizable and separable (`secondCountableTopology_probabilityMeasure`),
and its Borel σ-algebra is the one kernels use (`borelSpace_probabilityMeasure'`).
Let `F ω ⊆ Z` be the set of optimal couplings of `κ₁ ω`, `κ₂ ω`.

1. *Compactness along converging marginals* (`exists_subseq_tendsto_coupling`):
   if the marginals converge, couplings of them have a subsequence converging to a
   coupling of the limits (tightness of convergent sequences and Prokhorov's theorem).
2. Each `F ω` is nonempty (Theorem 4.1) and compact (step 1 and lower
   semicontinuity of the cost).
3. For closed `K ⊆ Z`, the pairs of marginals with a coupling in `K` of cost
   at most `a` form a closed set (step 1), so the least cost `m_K` over couplings
   in `K` is measurable, and so is the optimal cost. The set of pairs with an
   optimal coupling in `K` is `{m_K ≤ optimal cost}` intersected with a
   closed set, hence measurable, so `{ω : F ω ∩ K ≠ ∅}` is measurable.
4. The measurable selection theorem (`exists_measurable_selection_of_isClosed`)
   gives a measurable choice `ω ↦ η ω ∈ F ω`, i.e. a kernel.

This avoids Villani's route through the stability of optimal plans, which
needs Kantorovich duality. Nothing is assumed.
-/

@[expose] public section

open MeasureTheory ProbabilityTheory Filter Topology Set TopologicalSpace
open scoped ENNReal

namespace StatFoundations

section ClosedHitting

variable {Ω Z : Type*} [MeasurableSpace Ω] [MetricSpace Z] [MeasurableSpace Z] [BorelSpace Z]

/-- **Measurable selection from closed-set hitting sets.** -/
theorem exists_measurable_selection_of_isClosed [SeparableSpace Z] [Nonempty Z]
    (F : Ω → Set Z) (hne : ∀ ω, (F ω).Nonempty) (hcpt : ∀ ω, IsCompact (F ω))
    (hmeas : ∀ K : Set Z, IsClosed K → MeasurableSet {ω | (F ω ∩ K).Nonempty}) :
    ∃ f : Ω → Z, Measurable f ∧ ∀ ω, f ω ∈ F ω := by
  refine exists_measurable_selection F hne hcpt fun U hU => ?_
  obtain ⟨K, hK, -, hKU, -⟩ := hU.exists_iUnion_isClosed
  have e : {ω | (F ω ∩ U).Nonempty} = ⋃ n, {ω | (F ω ∩ K n).Nonempty} := by
    ext ω
    simp only [Set.mem_ofPred_eq, mem_iUnion]
    rw [← hKU, inter_iUnion, nonempty_iUnion]
  rw [e]
  exact MeasurableSet.iUnion fun n => hmeas _ (hK n)

end ClosedHitting

section Couplings

variable {X : Type*} [TopologicalSpace X] [PolishSpace X] [MeasurableSpace X] [BorelSpace X]

/-- `π` is a coupling of the pair `p = (μ, ν)`. -/
def CouplingP (π : ProbabilityMeasure (X × X)) (p : ProbabilityMeasure X × ProbabilityMeasure X) :
    Prop :=
  π.map Prod.fst = p.1 ∧ π.map Prod.snd = p.2

omit [TopologicalSpace X] [PolishSpace X] [BorelSpace X] in
theorem couplingP_iff {π : ProbabilityMeasure (X × X)}
    {p : ProbabilityMeasure X × ProbabilityMeasure X} :
    CouplingP π p ↔ IsCoupling (π : Measure (X × X)) p.1 p.2 := by
  constructor
  · rintro ⟨h1, h2⟩
    exact ⟨by rw [← ProbabilityMeasure.toMeasure_map, h1], by rw [← ProbabilityMeasure.toMeasure_map, h2]⟩
  · rintro ⟨h1, h2⟩
    exact ⟨ProbabilityMeasure.toMeasure_injective (by rw [ProbabilityMeasure.toMeasure_map, h1]),
      ProbabilityMeasure.toMeasure_injective (by rw [ProbabilityMeasure.toMeasure_map, h2])⟩

/-- **Compactness along converging marginals.** -/
theorem exists_subseq_tendsto_coupling
    {p : ℕ → ProbabilityMeasure X × ProbabilityMeasure X}
    {p0 : ProbabilityMeasure X × ProbabilityMeasure X} (hp : Tendsto p atTop (𝓝 p0))
    {π : ℕ → ProbabilityMeasure (X × X)} (hπ : ∀ n, CouplingP (π n) (p n)) :
    ∃ π0 : ProbabilityMeasure (X × X), ∃ φ : ℕ → ℕ, StrictMono φ ∧
      Tendsto (π ∘ φ) atTop (𝓝 π0) ∧ CouplingP π0 p0 := by
  let := TopologicalSpace.upgradeIsCompletelyPseudoMetrizable X
  have hp1 : Tendsto (fun n => (p n).1) atTop (𝓝 p0.1) := (continuous_fst.tendsto p0).comp hp
  have hp2 : Tendsto (fun n => (p n).2) atTop (𝓝 p0.2) := (continuous_snd.tendsto p0).comp hp
  have hc1 := hp1.isCompact_insert_range
  have hc2 := hp2.isCompact_insert_range
  have ht1 := isTightMeasureSet_of_isCompact_closure (by rwa [hc1.isClosed.closure_eq])
  have ht2 := isTightMeasureSet_of_isCompact_closure (by rwa [hc2.isClosed.closure_eq])
  have htight : IsTightMeasureSet
      {((Q : ProbabilityMeasure (X × X)) : Measure (X × X)) | Q ∈ range π} := by
    refine IsTightMeasureSet.prodMk (ht1.subset ?_) (ht2.subset ?_)
    · rintro _ ⟨_, ⟨_, ⟨n, rfl⟩, rfl⟩, rfl⟩
      refine ⟨(p n).1, mem_insert_of_mem _ ⟨n, rfl⟩, ?_⟩
      have h := congrArg (fun Q : ProbabilityMeasure X => (Q : Measure X)) (hπ n).1
      simp only [ProbabilityMeasure.toMeasure_map] at h
      exact h.symm
    · rintro _ ⟨_, ⟨_, ⟨n, rfl⟩, rfl⟩, rfl⟩
      refine ⟨(p n).2, mem_insert_of_mem _ ⟨n, rfl⟩, ?_⟩
      have h := congrArg (fun Q : ProbabilityMeasure X => (Q : Measure X)) (hπ n).2
      simp only [ProbabilityMeasure.toMeasure_map] at h
      exact h.symm
  obtain ⟨π0, -, φ, hφ, hlim⟩ :=
    (isCompact_closure_of_isTightMeasureSet htight).tendsto_subseq
      (fun n => subset_closure (mem_range_self n))
  refine ⟨π0, φ, hφ, hlim, ?_⟩
  constructor
  · refine tendsto_nhds_unique
      ((ProbabilityMeasure.continuous_map continuous_fst).continuousAt.tendsto.comp hlim) ?_
    have : (fun n => ((π ∘ φ) n).map Prod.fst) = fun n => (p (φ n)).1 := funext fun n => (hπ (φ n)).1
    simp only [Function.comp_def] at this ⊢
    rw [this]
    exact hp1.comp hφ.tendsto_atTop
  · refine tendsto_nhds_unique
      ((ProbabilityMeasure.continuous_map continuous_snd).continuousAt.tendsto.comp hlim) ?_
    have : (fun n => ((π ∘ φ) n).map Prod.snd) = fun n => (p (φ n)).2 := funext fun n => (hπ (φ n)).2
    simp only [Function.comp_def] at this ⊢
    rw [this]
    exact hp2.comp hφ.tendsto_atTop

variable (c : X → X → ℝ≥0∞)

/-- The cost of a coupling. -/
noncomputable def costP (π : ProbabilityMeasure (X × X)) : ℝ≥0∞ :=
  ∫⁻ z, c z.1 z.2 ∂(π : Measure (X × X))

variable {c}

/-- The cost is lower semicontinuous along convergent sequences. -/
theorem costP_le_liminf (hc : LowerSemicontinuous fun z : X × X => c z.1 z.2)
    {π : ℕ → ProbabilityMeasure (X × X)} {π0 : ProbabilityMeasure (X × X)}
    (h : Tendsto π atTop (𝓝 π0)) : costP c π0 ≤ atTop.liminf fun n => costP c (π n) := by
  let := TopologicalSpace.upgradeIsCompletelyPseudoMetrizable X
  exact lintegral_le_liminf_of_lsc hc fun G hG =>
    ProbabilityMeasure.le_liminf_measure_open_of_tendsto h hG

/-- The least cost over couplings in `K`. -/
noncomputable def minCost (c : X → X → ℝ≥0∞) (K : Set (ProbabilityMeasure (X × X)))
    (p : ProbabilityMeasure X × ProbabilityMeasure X) : ℝ≥0∞ :=
  ⨅ π ∈ K, ⨅ (_ : CouplingP π p), costP c π

/-- **Pairs with a coupling in `K` of cost `≤ a` form a closed set.** -/
theorem isClosed_setOf_exists_coupling (hc : LowerSemicontinuous fun z : X × X => c z.1 z.2)
    {K : Set (ProbabilityMeasure (X × X))} (hK : IsClosed K) (a : ℝ≥0∞) :
    IsClosed {p : ProbabilityMeasure X × ProbabilityMeasure X |
      ∃ π ∈ K, CouplingP π p ∧ costP c π ≤ a} := by
  refine IsSeqClosed.isClosed fun p p0 hp hlim => ?_
  choose π hπK hπc hπa using hp
  obtain ⟨π0, φ, hφ, hπlim, hπ0⟩ := exists_subseq_tendsto_coupling hlim hπc
  refine ⟨π0, hK.mem_of_tendsto hπlim (Eventually.of_forall fun n => hπK (φ n)), hπ0, ?_⟩
  refine (costP_le_liminf hc hπlim).trans ?_
  exact liminf_le_of_frequently_le' (Eventually.of_forall fun n => hπa (φ n)).frequently

/-- **The least cost is attained** when some coupling lies in `K`. -/
theorem exists_minCost (hc : LowerSemicontinuous fun z : X × X => c z.1 z.2)
    {K : Set (ProbabilityMeasure (X × X))} (hK : IsClosed K)
    {p : ProbabilityMeasure X × ProbabilityMeasure X} (hex : ∃ π ∈ K, CouplingP π p) :
    ∃ π ∈ K, CouplingP π p ∧ costP c π = minCost c K p := by
  rcases eq_or_ne (minCost c K p) ⊤ with htop | hfin
  · obtain ⟨π, hπK, hπc⟩ := hex
    exact ⟨π, hπK, hπc, le_antisymm (by rw [htop]; exact le_top)
      (iInf₂_le_of_le π hπK (iInf_le _ hπc))⟩
  have hseq : ∀ n : ℕ, ∃ π ∈ K, CouplingP π p ∧
      costP c π < minCost c K p + ((n : ℝ≥0∞) + 1)⁻¹ := by
    intro n
    have hlt : minCost c K p < minCost c K p + ((n : ℝ≥0∞) + 1)⁻¹ :=
      ENNReal.lt_add_right hfin (ENNReal.inv_ne_zero.2 (by simp))
    obtain ⟨π, hπ⟩ := iInf_lt_iff.1 hlt
    obtain ⟨hπK, hπ⟩ := iInf_lt_iff.1 hπ
    obtain ⟨hπc, hπ⟩ := iInf_lt_iff.1 hπ
    exact ⟨π, hπK, hπc, hπ⟩
  choose π hπK hπc hπlt using hseq
  obtain ⟨π0, φ, hφ, hπlim, hπ0⟩ :=
    exists_subseq_tendsto_coupling (tendsto_const_nhds (x := p)) hπc
  refine ⟨π0, hK.mem_of_tendsto hπlim (Eventually.of_forall fun n => hπK (φ n)), hπ0,
    le_antisymm ?_ (iInf₂_le_of_le π0 (hK.mem_of_tendsto hπlim
      (Eventually.of_forall fun n => hπK (φ n))) (iInf_le _ hπ0))⟩
  refine (costP_le_liminf hc hπlim).trans ?_
  have hbound : ∀ i, costP c ((π ∘ φ) i) ≤ minCost c K p + ((i : ℝ≥0∞) + 1)⁻¹ := by
    intro i
    refine (hπlt (φ i)).le.trans (add_le_add le_rfl (ENNReal.inv_le_inv.2 ?_))
    exact add_le_add (Nat.cast_le.2 (hφ.id_le i)) le_rfl
  have hto : Tendsto (fun i : ℕ => minCost c K p + ((i : ℝ≥0∞) + 1)⁻¹) atTop
      (𝓝 (minCost c K p)) := by
    have h0 : Tendsto (fun i : ℕ => ((i : ℝ≥0∞) + 1)⁻¹) atTop (𝓝 0) := by
      have := ENNReal.tendsto_inv_nat_nhds_zero.comp (tendsto_add_atTop_nat 1)
      simpa [Function.comp_def, Nat.cast_add, Nat.cast_one] using this
    simpa using (tendsto_const_nhds (x := minCost c K p)).add h0
  calc atTop.liminf (fun i ↦ costP c ((π ∘ φ) i))
      ≤ atTop.liminf (fun i : ℕ => minCost c K p + ((i : ℝ≥0∞) + 1)⁻¹) :=
        liminf_le_liminf (Eventually.of_forall hbound)
    _ = minCost c K p := hto.liminf_eq

/-- **The least cost over a closed set is measurable**, for any measurable
structure on pairs of probability measures in which closed sets are measurable. -/
theorem measurable_minCost [MeasurableSpace (ProbabilityMeasure X × ProbabilityMeasure X)]
    [OpensMeasurableSpace (ProbabilityMeasure X × ProbabilityMeasure X)]
    (hc : LowerSemicontinuous fun z : X × X => c z.1 z.2)
    {K : Set (ProbabilityMeasure (X × X))} (hK : IsClosed K) : Measurable (minCost c K) := by
  refine measurable_of_Iic fun a => ?_
  rcases eq_or_ne a ⊤ with rfl | ha
  · simp only [Iic_top, preimage_univ, MeasurableSet.univ]
  have e : minCost c K ⁻¹' Iic a = {p | ∃ π ∈ K, CouplingP π p ∧ costP c π ≤ a} := by
    ext p
    simp only [mem_preimage, mem_Iic, Set.mem_ofPred_eq]
    constructor
    · intro hp
      have hex : ∃ π ∈ K, CouplingP π p := by
        by_contra hno
        push Not at hno
        have : minCost c K p = ⊤ := by
          simp only [minCost]
          exact iInf₂_eq_top.2 fun π hπ => iInf_eq_top.2 fun h => absurd h (hno π hπ)
        rw [this] at hp
        exact ha (top_le_iff.1 hp)
      obtain ⟨π, hπK, hπc, hπ⟩ := exists_minCost hc hK hex
      exact ⟨π, hπK, hπc, hπ ▸ hp⟩
    · rintro ⟨π, hπK, hπc, hπ⟩
      exact (iInf₂_le_of_le π hπK (iInf_le _ hπc)).trans hπ
  rw [e]
  exact (isClosed_setOf_exists_coupling hc hK a).measurableSet

omit [TopologicalSpace X] [PolishSpace X] [BorelSpace X] in
/-- The least cost over all couplings is the optimal transport cost. -/
theorem minCost_univ (p : ProbabilityMeasure X × ProbabilityMeasure X) :
    minCost c univ p = optCost c (p.1 : Measure X) (p.2 : Measure X) := by
  refine le_antisymm ?_ ?_
  · refine le_iInf₂ fun π hπ => ?_
    have := hπ.isProbabilityMeasure
    exact iInf₂_le_of_le ⟨π, this⟩ (mem_univ _)
      (iInf_le_of_le (couplingP_iff.2 hπ) le_rfl)
  · refine le_iInf₂ fun π _ => le_iInf fun hπc => ?_
    exact optCost_le (couplingP_iff.1 hπc)

/-- **Villani (2009), Corollary 5.22** (Core 29's E4), for lower
semicontinuous costs: optimal couplings can be chosen measurably. -/
theorem exists_measurable_optimal_coupling (c : X → X → ℝ≥0∞)
    (hc : LowerSemicontinuous fun z : X × X => c z.1 z.2) (Ω : Type*) [MeasurableSpace Ω]
    (κ₁ κ₂ : Kernel Ω X) [IsMarkovKernel κ₁] [IsMarkovKernel κ₂] :
    ∃ η : Kernel Ω (X × X), ∀ ω,
      IsCoupling (η ω) (κ₁ ω) (κ₂ ω) ∧ ∫⁻ z, c z.1 z.2 ∂η ω = optCost c (κ₁ ω) (κ₂ ω) := by
  let := TopologicalSpace.upgradeIsCompletelyPseudoMetrizable X
  rcases isEmpty_or_nonempty X with hX | hX
  · refine ⟨0, fun ω => ?_⟩
    have h := measure_univ (μ := κ₁ ω)
    rw [univ_eq_empty_iff.2 hX, measure_empty] at h
    exact absurd h zero_ne_one
  have : SecondCountableTopology (ProbabilityMeasure X) :=
    secondCountableTopology_probabilityMeasure
  have : SecondCountableTopology (ProbabilityMeasure (X × X)) :=
    secondCountableTopology_probabilityMeasure
  have : BorelSpace (ProbabilityMeasure X) := borelSpace_probabilityMeasure'
  have : BorelSpace (ProbabilityMeasure (X × X)) := borelSpace_probabilityMeasure'
  let Z := ProbabilityMeasure (X × X)
  let : MetricSpace Z := TopologicalSpace.metrizableSpaceMetric Z
  have : Nonempty Z := ⟨⟨Measure.dirac (Classical.arbitrary (X × X)), inferInstance⟩⟩
  -- the pair of marginals
  let Φ : Ω → ProbabilityMeasure X × ProbabilityMeasure X := fun ω =>
    (⟨κ₁ ω, inferInstance⟩, ⟨κ₂ ω, inferInstance⟩)
  have hΦ : Measurable Φ :=
    (κ₁.measurable.subtype_mk).prodMk (κ₂.measurable.subtype_mk)
  -- the optimal couplings
  let F : Ω → Set Z := fun ω => {π | CouplingP π (Φ ω) ∧ costP c π = minCost c univ (Φ ω)}
  have hne : ∀ ω, (F ω).Nonempty := fun ω => by
    obtain ⟨π, hπK, hπc, hπ⟩ := exists_minCost hc isClosed_univ
      (p := Φ ω) (by
        obtain ⟨π, hπ, -⟩ := exists_optimal_coupling c hc (κ₁ ω) (κ₂ ω)
        have := hπ.isProbabilityMeasure
        exact ⟨⟨π, this⟩, mem_univ _, couplingP_iff.2 hπ⟩)
    exact ⟨π, hπc, hπ⟩
  have hcpt : ∀ ω, IsCompact (F ω) := by
    intro ω
    refine IsSeqCompact.isCompact fun u hu => ?_
    obtain ⟨π0, φ, hφ, hlim, hπ0⟩ :=
      exists_subseq_tendsto_coupling (tendsto_const_nhds (x := Φ ω)) fun n => (hu n).1
    refine ⟨π0, ⟨hπ0, le_antisymm ?_ (iInf₂_le_of_le π0 (mem_univ _) (iInf_le _ hπ0))⟩,
      φ, hφ, hlim⟩
    refine (costP_le_liminf hc hlim).trans ?_
    exact liminf_le_of_frequently_le'
      (Eventually.of_forall fun n => (hu (φ n)).2.le).frequently
  have hmeas : ∀ K : Set Z, IsClosed K → MeasurableSet {ω | (F ω ∩ K).Nonempty} := by
    intro K hK
    have e : {ω | (F ω ∩ K).Nonempty} = Φ ⁻¹'
        ({p | ∃ π ∈ K, CouplingP π p ∧ costP c π ≤ ⊤} ∩ {p | minCost c K p ≤ minCost c univ p}) := by
      ext ω
      simp only [Set.mem_ofPred_eq, mem_preimage, mem_inter_iff, le_top, and_true]
      constructor
      · rintro ⟨π, ⟨hπc, hπ⟩, hπK⟩
        exact ⟨⟨π, hπK, hπc⟩, (iInf₂_le_of_le π hπK (iInf_le _ hπc)).trans hπ.le⟩
      · rintro ⟨hex, hle⟩
        obtain ⟨π, hπK, hπc, hπ⟩ := exists_minCost hc hK hex
        refine ⟨π, ⟨hπc, le_antisymm (hπ ▸ hle) ?_⟩, hπK⟩
        exact iInf₂_le_of_le π (mem_univ _) (iInf_le _ hπc)
    rw [e]
    exact hΦ ((isClosed_setOf_exists_coupling hc hK ⊤).measurableSet.inter
      (measurableSet_le (measurable_minCost hc hK) (measurable_minCost hc isClosed_univ)))
  obtain ⟨f, hf, hfF⟩ := exists_measurable_selection_of_isClosed F hne hcpt hmeas
  refine ⟨⟨fun ω => ((f ω : ProbabilityMeasure (X × X)) : Measure (X × X)),
    measurable_subtypeVal.comp hf⟩, fun ω => ?_⟩
  obtain ⟨hfc, hfo⟩ := hfF ω
  refine ⟨couplingP_iff.1 hfc, ?_⟩
  have h := hfo.trans (minCost_univ (Φ ω))
  exact h

end Couplings

end StatFoundations
