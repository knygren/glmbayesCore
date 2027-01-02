module

public import Mathlib.MeasureTheory.Constructions.BorelSpace.Metrizable
public import Mathlib.MeasureTheory.MeasurableSpace.Basic
public import Mathlib.Topology.MetricSpace.Basic
public import Mathlib.Topology.Sequences
public import Mathlib.Analysis.SpecificLimits.Basic

/-!
# Measurable selection for compact-valued correspondences

**`exists_measurable_selection`** (Kuratowski and Ryll-Nardzewski 1965, in
the compact-valued case). Let `Z` be a separable metric space with its Borel
σ-algebra and `F : Ω → Set Z` a correspondence with nonempty compact values
such that `{ω : F ω ∩ U ≠ ∅}` is measurable for every open `U`. Then some
measurable `f : Ω → Z` has `f ω ∈ F ω` for every `ω`.

**Proof.** Fix a dense sequence `xs`. Choose indices `gₙ(ω)` by recursion:
`g₀(ω)` is the first `k` with `F ω ∩ B(xs k, 1) ≠ ∅`, and `gₙ₊₁(ω)` the first
`k` with `F ω ∩ B(xs k, 2⁻⁽ⁿ⁺¹⁾) ∩ B(xs gₙ(ω), 2⁻ⁿ) ≠ ∅` (`selIdx`). Each
`gₙ` is measurable (a first index of measurable conditions), and
`zₙ = xs ∘ gₙ` is within `2⁻ⁿ` of `F ω` and moves by less than `2⁻ⁿ⁺¹`, so it
is Cauchy. Points of `F ω` near `zₙ` have a convergent subsequence, because
`F ω` is compact; so `zₙ` converges to a point of `F ω`, and the limit is
measurable. Completeness of `Z` is not needed.

`exists_measurable_selection_of_isClosed` takes the hypothesis for closed
sets instead: an open set is a countable union of closed sets.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory Set Metric Filter Topology TopologicalSpace
open scoped ENNReal

namespace StatFoundations

section Selection

variable {Ω Z : Type*} [MeasurableSpace Ω] [MetricSpace Z] [MeasurableSpace Z] [BorelSpace Z]

/-- The radii `2⁻ⁿ`. -/
noncomputable def selRad (n : ℕ) : ℝ := (1 / 2 : ℝ) ^ n

theorem selRad_pos (n : ℕ) : 0 < selRad n := by unfold selRad; positivity

open Classical in
/-- The recursively chosen indices. -/
noncomputable def selIdx (F : Ω → Set Z) (xs : ℕ → Z) : ℕ → Ω → ℕ
  | 0, ω => if h : ∃ k, (F ω ∩ ball (xs k) (selRad 0)).Nonempty then Nat.find h else 0
  | n + 1, ω =>
    if h : ∃ k, (F ω ∩ (ball (xs k) (selRad (n + 1)) ∩ ball (xs (selIdx F xs n ω)) (selRad n))).Nonempty
    then Nat.find h else 0

/-- A first-index function of measurable conditions is measurable. -/
theorem measurable_of_first_index {Q : ℕ → Ω → Prop} (hQ : ∀ k, MeasurableSet {ω | Q k ω})
    {g : Ω → ℕ} (hg : ∀ ω m, g ω = m ↔ Q m ω ∧ ∀ i < m, ¬ Q i ω) : Measurable g := by
  refine measurable_to_countable' fun m => ?_
  have e : g ⁻¹' {m} = {ω | Q m ω} ∩ ⋂ i : Fin m, {ω | Q i ω}ᶜ := by
    ext ω
    simp only [mem_preimage, mem_singleton_iff, hg ω m, mem_inter_iff, Set.mem_ofPred_eq, mem_iInter,
      mem_compl_iff]
    exact ⟨fun ⟨h1, h2⟩ => ⟨h1, fun i => h2 i i.2⟩, fun ⟨h1, h2⟩ => ⟨h1, fun i hi => h2 ⟨i, hi⟩⟩⟩
  rw [e]
  exact (hQ m).inter (MeasurableSet.iInter fun i => (hQ i).compl)

variable (F : Ω → Set Z) (xs : ℕ → Z)

omit [MeasurableSpace Ω] [MeasurableSpace Z] [BorelSpace Z] in
theorem selIdx_zero_eq {ω : Ω} (hex : ∃ k, (F ω ∩ ball (xs k) (selRad 0)).Nonempty) (m : ℕ) :
    selIdx F xs 0 ω = m ↔ (F ω ∩ ball (xs m) (selRad 0)).Nonempty ∧
      ∀ i < m, ¬ (F ω ∩ ball (xs i) (selRad 0)).Nonempty := by
  classical
  rw [selIdx]
  simp only [hex, ↓reduceDIte]
  exact Nat.find_eq_iff hex

omit [MeasurableSpace Ω] [MeasurableSpace Z] [BorelSpace Z] in
theorem selIdx_succ_eq {n : ℕ} {ω : Ω} (hex : ∃ k, (F ω ∩ (ball (xs k) (selRad (n + 1))
      ∩ ball (xs (selIdx F xs n ω)) (selRad n))).Nonempty) (m : ℕ) :
    selIdx F xs (n + 1) ω = m ↔ (F ω ∩ (ball (xs m) (selRad (n + 1))
      ∩ ball (xs (selIdx F xs n ω)) (selRad n))).Nonempty ∧
      ∀ i < m, ¬ (F ω ∩ (ball (xs i) (selRad (n + 1))
        ∩ ball (xs (selIdx F xs n ω)) (selRad n))).Nonempty := by
  classical
  rw [selIdx]
  simp only [hex, ↓reduceDIte]
  exact Nat.find_eq_iff hex

omit [MeasurableSpace Ω] [MeasurableSpace Z] [BorelSpace Z] in
theorem selIdx_spec (hxs : DenseRange xs) (hne : ∀ ω, (F ω).Nonempty) :
    ∀ n ω, (F ω ∩ ball (xs (selIdx F xs n ω)) (selRad n)).Nonempty ∧
      (∀ m, n = m + 1 → dist (xs (selIdx F xs n ω)) (xs (selIdx F xs m ω))
        < selRad n + selRad m) := by
  intro n
  induction n with
  | zero =>
    intro ω
    have hex : ∃ k, (F ω ∩ ball (xs k) (selRad 0)).Nonempty := by
      obtain ⟨z, hz⟩ := hne ω
      obtain ⟨k, hk⟩ := (Metric.denseRange_iff.1 hxs) z _ (selRad_pos 0)
      exact ⟨k, z, hz, mem_ball.2 hk⟩
    refine ⟨?_, fun m hm => absurd hm (Nat.succ_ne_zero m).symm⟩
    exact ((selIdx_zero_eq F xs hex _).1 rfl).1
  | succ n ih =>
    intro ω
    obtain ⟨z, hzF, hzb⟩ := (ih ω).1
    have hex : ∃ k, (F ω ∩ (ball (xs k) (selRad (n + 1))
        ∩ ball (xs (selIdx F xs n ω)) (selRad n))).Nonempty := by
      obtain ⟨k, hk⟩ := (Metric.denseRange_iff.1 hxs) z _ (selRad_pos (n + 1))
      exact ⟨k, z, hzF, mem_ball.2 hk, hzb⟩
    obtain ⟨y, hyF, hy1, hy2⟩ := ((selIdx_succ_eq F xs hex _).1 rfl).1
    refine ⟨⟨y, hyF, hy1⟩, fun m hm => ?_⟩
    have hmn : n = m := by omega
    subst hmn
    rw [mem_ball] at hy1 hy2
    calc dist (xs (selIdx F xs (n + 1) ω)) (xs (selIdx F xs n ω))
        ≤ dist (xs (selIdx F xs (n + 1) ω)) y + dist y (xs (selIdx F xs n ω)) :=
          dist_triangle _ _ _
      _ < selRad (n + 1) + selRad n := by
          rw [dist_comm] at hy1
          exact add_lt_add hy1 hy2

omit [MeasurableSpace Z] [BorelSpace Z] in
theorem measurable_selIdx (hxs : DenseRange xs) (hne : ∀ ω, (F ω).Nonempty)
    (hmeas : ∀ U : Set Z, IsOpen U → MeasurableSet {ω | (F ω ∩ U).Nonempty}) :
    ∀ n, Measurable (selIdx F xs n) := by
  intro n
  induction n with
  | zero =>
    refine measurable_of_first_index (Q := fun k ω => (F ω ∩ ball (xs k) (selRad 0)).Nonempty)
      (fun k => hmeas _ isOpen_ball) fun ω m => selIdx_zero_eq F xs ?_ m
    exact ⟨_, (selIdx_spec F xs hxs hne 0 ω).1⟩
  | succ n ih =>
    have hex : ∀ ω, ∃ k, (F ω ∩ (ball (xs k) (selRad (n + 1))
        ∩ ball (xs (selIdx F xs n ω)) (selRad n))).Nonempty := by
      intro ω
      obtain ⟨y, hyF, hyb⟩ := (selIdx_spec F xs hxs hne n ω).1
      obtain ⟨k, hk⟩ := (Metric.denseRange_iff.1 hxs) y _ (selRad_pos (n + 1))
      exact ⟨k, y, hyF, mem_ball.2 hk, hyb⟩
    refine measurable_of_first_index (Q := fun k ω => (F ω ∩ (ball (xs k) (selRad (n + 1))
        ∩ ball (xs (selIdx F xs n ω)) (selRad n))).Nonempty) (fun k => ?_)
      fun ω m => selIdx_succ_eq F xs (hex ω) m
    -- split according to the value of `gₙ`
    have hset : {ω | (F ω ∩ (ball (xs k) (selRad (n + 1))
        ∩ ball (xs (selIdx F xs n ω)) (selRad n))).Nonempty}
        = ⋃ j, (selIdx F xs n ⁻¹' {j}) ∩
          {ω | (F ω ∩ (ball (xs k) (selRad (n + 1)) ∩ ball (xs j) (selRad n))).Nonempty} := by
      ext ω
      simp only [Set.mem_ofPred_eq, mem_iUnion, mem_inter_iff, mem_preimage, mem_singleton_iff]
      exact ⟨fun h => ⟨_, rfl, h⟩, fun ⟨j, hj, h⟩ => hj ▸ h⟩
    rw [hset]
    exact MeasurableSet.iUnion fun j =>
      (ih (measurableSet_singleton j)).inter (hmeas _ (isOpen_ball.inter isOpen_ball))

/-- **Measurable selection (Kuratowski–Ryll-Nardzewski), compact values.** -/
theorem exists_measurable_selection [SeparableSpace Z] [Nonempty Z]
    (hne : ∀ ω, (F ω).Nonempty) (hcpt : ∀ ω, IsCompact (F ω))
    (hmeas : ∀ U : Set Z, IsOpen U → MeasurableSet {ω | (F ω ∩ U).Nonempty}) :
    ∃ f : Ω → Z, Measurable f ∧ ∀ ω, f ω ∈ F ω := by
  obtain ⟨xs, hxs⟩ := exists_dense_seq Z
  have hspec := selIdx_spec F xs hxs hne
  have hm := measurable_selIdx F xs hxs hne hmeas
  -- the approximating points
  set z : ℕ → Ω → Z := fun n ω => xs (selIdx F xs n ω) with hz
  have hzm : ∀ n, Measurable (z n) := fun n =>
    (measurable_from_nat (f := xs)).comp (hm n)
  -- each sequence converges to a point of `F ω`
  have hconv : ∀ ω, ∃ y ∈ F ω, Tendsto (fun n => z n ω) atTop (𝓝 y) := by
    intro ω
    have hcauchy : CauchySeq fun n => z n ω := by
      refine cauchySeq_of_le_geometric (1 / 2 : ℝ) 2 (by norm_num) fun n => ?_
      have h := (hspec (n + 1) ω).2 n rfl
      rw [dist_comm] at h
      refine h.le.trans ?_
      simp only [selRad, pow_succ]
      nlinarith [pow_pos (by norm_num : (0 : ℝ) < 1 / 2) n]
    choose y hyF hyb using fun n => (hspec n ω).1
    obtain ⟨a, haF, φ, hφ, hlim⟩ := (hcpt ω).tendsto_subseq hyF
    refine ⟨a, haF, tendsto_nhds_of_cauchySeq_of_subseq hcauchy hφ.tendsto_atTop ?_⟩
    have hrad : Tendsto (fun n => selRad (φ n)) atTop (𝓝 0) :=
      (tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num)).comp
        hφ.tendsto_atTop
    have hd : Tendsto (fun n => dist (y (φ n)) (z (φ n) ω)) atTop (𝓝 0) :=
      squeeze_zero (fun n => dist_nonneg) (fun n => (mem_ball.1 (hyb (φ n))).le) hrad
    exact hlim.congr_dist hd
  choose f hfF hflim using hconv
  exact ⟨f, measurable_of_tendsto_metrizable hzm (tendsto_pi_nhds.2 hflim), hfF⟩

end Selection

end StatFoundations
