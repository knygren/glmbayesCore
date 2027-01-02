module

public import StatFoundations.Probability.ProbabilityMeasureBorel
public import Mathlib.MeasureTheory.Measure.LevyProkhorovMetric
public import Mathlib.MeasureTheory.Measure.Dirac.Basic
public import Mathlib.Topology.MetricSpace.Thickening

/-!
# Probability measures on a separable space form a second-countable space

**`secondCountableTopology_probabilityMeasure`.** If `Y` is a separable
pseudometric space with its Borel σ-algebra, the topology of weak
convergence on `ProbabilityMeasure Y` is second countable. Hence
(`borelSpace_probabilityMeasure'`) the Giry σ-algebra is its Borel
σ-algebra.

**Proof.** The topology is that of the Lévy–Prokhorov metric (Mathlib,
`LevyProkhorov.probabilityMeasureHomeomorph`), so it suffices to find, for
each `ε > 0`, a countable `ε`-dense set. Take the mixtures
`Σₙ (kₙ/K) δ_{xs jₙ}` of Dirac masses at points of a dense sequence `xs`,
with integer weights (`diracMix`). Given `P` and `δ > 0`, partition `Y` into
measurable sets `Aₙ` of diameter `≤ δ`, keep the first `N` (the rest has
mass `< δ`), put `kₙ = ⌊M P(Aₙ)⌋` with `N/M ≤ δ`, and place the mass of
`Aₙ` at a point of the dense sequence within `2δ` of `Aₙ`. Then
`P(B) ≤ Q(B^{ε}) + ε` for every `ε > 2δ` (`exists_diracMix_near`), so the
Lévy–Prokhorov distance is at most `2δ`.

Nothing is assumed.
-/

@[expose] public section

open MeasureTheory Set Metric Filter Topology TopologicalSpace
open scoped ENNReal NNReal

namespace StatFoundations

section Separable

variable {Y : Type*} [PseudoMetricSpace Y] [MeasurableSpace Y] [BorelSpace Y]

/-- A finite mixture of Dirac masses with integer weights. -/
noncomputable def diracMix (xs : ℕ → Y) {N : ℕ} (w : Fin N → ℕ × ℕ) : Measure Y :=
  ∑ n, (((w n).2 : ℝ≥0∞) * ((∑ m, (w m).2 : ℕ) : ℝ≥0∞)⁻¹) • Measure.dirac (xs (w n).1)

omit [PseudoMetricSpace Y] [BorelSpace Y] in
theorem diracMix_apply (xs : ℕ → Y) {N : ℕ} (w : Fin N → ℕ × ℕ) (B : Set Y) :
    diracMix xs w B
      = ∑ n, ((w n).2 : ℝ≥0∞) * ((∑ m, (w m).2 : ℕ) : ℝ≥0∞)⁻¹ * Measure.dirac (xs (w n).1) B := by
  rw [diracMix, FunLike.coe_sum, Finset.sum_apply]
  refine Finset.sum_congr rfl fun n _ => ?_
  rw [smul_apply, smul_eq_mul]

omit [PseudoMetricSpace Y] [BorelSpace Y] in
theorem diracMix_univ (xs : ℕ → Y) {N : ℕ} (w : Fin N → ℕ × ℕ) (hK : ∑ m, (w m).2 ≠ 0) :
    diracMix xs w univ = 1 := by
  rw [diracMix_apply]
  simp only [measure_univ, mul_one]
  rw [← Finset.sum_mul, ← Nat.cast_sum]
  exact ENNReal.mul_inv_cancel (by exact_mod_cast hK) (ENNReal.natCast_ne_top _)

omit [PseudoMetricSpace Y] [BorelSpace Y] in
/-- The lower bound `Q(T) ≥ Σ_{n ∈ S} kₙ/K` when `T` contains the atoms of `S`. -/
theorem sum_le_diracMix_apply (xs : ℕ → Y) {N : ℕ} (w : Fin N → ℕ × ℕ) (S : Finset (Fin N))
    {T : Set Y} (hS : ∀ n ∈ S, xs (w n).1 ∈ T) :
    ∑ n ∈ S, ((w n).2 : ℝ≥0∞) * ((∑ m, (w m).2 : ℕ) : ℝ≥0∞)⁻¹ ≤ diracMix xs w T := by
  rw [diracMix_apply]
  calc ∑ n ∈ S, ((w n).2 : ℝ≥0∞) * ((∑ m, (w m).2 : ℕ) : ℝ≥0∞)⁻¹
      = ∑ n ∈ S, ((w n).2 : ℝ≥0∞) * ((∑ m, (w m).2 : ℕ) : ℝ≥0∞)⁻¹
          * Measure.dirac (xs (w n).1) T := by
        refine Finset.sum_congr rfl fun n hn => ?_
        rw [Measure.dirac_apply_of_mem (hS n hn), mul_one]
    _ ≤ _ := Finset.sum_le_sum_of_subset (Finset.subset_univ S)

variable [SeparableSpace Y]

/-- **Approximation by Dirac mixtures.** -/
theorem exists_diracMix_near (xs : ℕ → Y) (hxs : DenseRange xs) (P : ProbabilityMeasure Y)
    {δ : ℝ} (hδ : 0 < δ) (hδ1 : 2 * δ < 1) :
    ∃ (N : ℕ) (w : Fin N → ℕ × ℕ), ∑ m, (w m).2 ≠ 0 ∧
      ∀ ε B, 2 * δ < ε → MeasurableSet B →
        (P : Measure Y) B ≤ diracMix xs w (thickening ε B) + ENNReal.ofReal ε := by
  classical
  obtain ⟨As, As_mble, As_bdd, As_diam, As_cover, As_disj⟩ :=
    SeparableSpace.exists_measurable_partition_diam_le Y hδ
  have hδ' : 0 < ENNReal.ofReal δ := ENNReal.ofReal_pos.2 hδ
  -- a finite part carrying all but `δ` of the mass
  obtain ⟨N, hN⟩ : ∃ N, (P : Measure Y) (⋃ j ∈ Iio N, As j)ᶜ < ENNReal.ofReal δ := by
    have exhaust := @tendsto_measure_biUnion_Ici_zero_of_pairwise_disjoint Y _ (P : Measure Y) _
      As (fun n ↦ (As_mble n).nullMeasurableSet) As_disj
    simp only [tendsto_atTop_nhds, Function.comp_apply] at exhaust
    obtain ⟨N, hN⟩ := exhaust (Iio (ENNReal.ofReal δ)) hδ' isOpen_Iio
    refine ⟨N, ?_⟩
    have rewr : ⋃ i, ⋃ (_ : N ≤ i), As i = (⋃ i, ⋃ (_ : i < N), As i)ᶜ := by
      simpa only [mem_Iio, compl_Iio, mem_Ici] using
        (biUnion_compl_eq_of_pairwise_disjoint_of_iUnion_eq_univ As_cover As_disj (Iio N)).symm
    simpa only [mem_Iio, ← rewr, gt_iff_lt] using hN N le_rfl
  -- a point of the dense sequence near each cell
  have hrep : ∀ n, ∃ j, ∀ a ∈ As n, dist (xs j) a < 2 * δ := by
    intro n
    rcases (As n).eq_empty_or_nonempty with he | ⟨a0, ha0⟩
    · exact ⟨0, fun a ha => by rw [he] at ha; exact absurd ha (notMem_empty a)⟩
    · obtain ⟨j, hj⟩ := (Metric.denseRange_iff.1 hxs) a0 δ hδ
      refine ⟨j, fun a ha => ?_⟩
      calc dist (xs j) a ≤ dist (xs j) a0 + dist a0 a := dist_triangle _ _ _
        _ < δ + δ := add_lt_add_of_lt_of_le (by rwa [dist_comm])
            ((dist_le_diam_of_mem (As_bdd n) ha0 ha).trans (As_diam n))
        _ = 2 * δ := by ring
  choose jn hjn using hrep
  -- integer weights
  obtain ⟨M, hMpos, hM⟩ : ∃ M : ℕ, 0 < M ∧ (N : ℝ) ≤ δ * M := by
    refine ⟨⌈(N : ℝ) / δ⌉₊ + 1, Nat.succ_pos _, ?_⟩
    have h1 := Nat.le_ceil ((N : ℝ) / δ)
    rw [div_le_iff₀ hδ] at h1
    push_cast
    nlinarith
  have hM0 : (0 : ℝ) < M := by exact_mod_cast hMpos
  set p : ℕ → ℝ := fun n => ((P : Measure Y) (As n)).toReal with hp
  set kn : ℕ → ℕ := fun n => ⌊(M : ℝ) * p n⌋₊ with hkn
  have hp0 : ∀ n, 0 ≤ p n := fun n => ENNReal.toReal_nonneg
  have hkle : ∀ n, (kn n : ℝ) ≤ M * p n := fun n => Nat.floor_le (by positivity)
  have hklt : ∀ n, M * p n < kn n + 1 := fun n => Nat.lt_floor_add_one _
  let w : Fin N → ℕ × ℕ := fun n => (jn n, kn n)
  -- the measure of the first `N` cells
  have hsum1 : ∑ n : Fin N, p n ≤ 1 := by
    have h := measure_biUnion_finset (μ := (P : Measure Y)) (s := (Finset.univ : Finset (Fin N)))
      (f := fun n : Fin N => As n) (fun a _ b _ hab => As_disj (Fin.val_injective.ne hab))
      (fun n _ => As_mble n)
    have h2 : ∑ n : Fin N, (P : Measure Y) (As n) ≤ 1 := by rw [← h]; exact prob_le_one
    have h3 := ENNReal.toReal_mono ENNReal.one_ne_top h2
    rwa [ENNReal.toReal_sum (fun n _ => measure_ne_top _ _), ENNReal.toReal_one] at h3
  -- the key bound, in real numbers
  have hkey : ∀ B, ((P : Measure Y) B).toReal
      ≤ (∑ n ∈ Finset.univ.filter (fun n : Fin N => (As n ∩ B).Nonempty), (kn n : ℝ)) / M
        + 2 * δ := by
    intro B
    set S := Finset.univ.filter (fun n : Fin N => (As n ∩ B).Nonempty)
    have hsub : B ⊆ (⋃ n ∈ S, As n) ∪ (⋃ j ∈ Iio N, As j)ᶜ := by
      intro x hx
      by_cases hin : x ∈ ⋃ j ∈ Iio N, As j
      · simp only [mem_iUnion, mem_Iio] at hin
        obtain ⟨j, hj, hxj⟩ := hin
        left
        simp only [mem_iUnion]
        exact ⟨⟨j, hj⟩, by simp [S]; exact ⟨x, hxj, hx⟩, hxj⟩
      · exact Or.inr hin
    have h1 : (P : Measure Y) B ≤ ∑ n ∈ S, (P : Measure Y) (As n)
        + (P : Measure Y) (⋃ j ∈ Iio N, As j)ᶜ :=
      (measure_mono hsub).trans ((measure_union_le _ _).trans
        (add_le_add_left (measure_biUnion_finset_le S _) _))
    have h2 := ENNReal.toReal_mono (by
      exact ENNReal.add_ne_top.2 ⟨ENNReal.sum_ne_top.2 fun n _ => measure_ne_top _ _,
        measure_ne_top _ _⟩) h1
    rw [ENNReal.toReal_add (ENNReal.sum_ne_top.2 fun n _ => measure_ne_top _ _)
      (measure_ne_top _ _), ENNReal.toReal_sum (fun n _ => measure_ne_top _ _)] at h2
    have htail : ((P : Measure Y) (⋃ j ∈ Iio N, As j)ᶜ).toReal < δ :=
      (ENNReal.toReal_lt_toReal (measure_ne_top _ _) ENNReal.ofReal_ne_top).2 hN |>.trans_eq
        (ENNReal.toReal_ofReal hδ.le)
    have hcell : ∀ n ∈ S, p n ≤ ((kn n : ℝ) + 1) / M := fun n _ => by
      rw [le_div_iff₀ hM0]; nlinarith [hklt n]
    have hcard : ((S.card : ℕ) : ℝ) ≤ N := by
      exact_mod_cast (Finset.card_le_univ S).trans (Fintype.card_fin N).le
    calc ((P : Measure Y) B).toReal
        ≤ ∑ n ∈ S, p n + ((P : Measure Y) (⋃ j ∈ Iio N, As j)ᶜ).toReal := h2
      _ ≤ ∑ n ∈ S, ((kn n : ℝ) + 1) / M + δ := add_le_add (Finset.sum_le_sum hcell) htail.le
      _ = (∑ n ∈ S, (kn n : ℝ)) / M + (S.card : ℝ) / M + δ := by
          rw [← Finset.sum_div, Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul, mul_one,
            add_div]
      _ ≤ (∑ n ∈ S, (kn n : ℝ)) / M + 2 * δ := by
          have : (S.card : ℝ) / M ≤ δ := by
            rw [div_le_iff₀ hM0]; linarith
          linarith
  -- `K > 0` and `K ≤ M`
  have hKM : ((∑ m, (w m).2 : ℕ) : ℝ) ≤ M := by
    push_cast
    calc ∑ m : Fin N, (kn m : ℝ) ≤ ∑ m : Fin N, (M : ℝ) * p m := Finset.sum_le_sum fun m _ => hkle m
      _ = M * ∑ m : Fin N, p m := by rw [Finset.mul_sum]
      _ ≤ M * 1 := mul_le_mul_of_nonneg_left hsum1 hM0.le
      _ = M := mul_one _
  have hK : ∑ m, (w m).2 ≠ 0 := by
    intro h0
    have h := hkey univ
    rw [measure_univ, ENNReal.toReal_one] at h
    have hS0 : ∑ n ∈ Finset.univ.filter (fun n : Fin N => (As n ∩ univ).Nonempty), (kn n : ℝ)
        ≤ ((∑ m, (w m).2 : ℕ) : ℝ) := by
      push_cast
      exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _)
        (fun _ _ _ => Nat.cast_nonneg _)
    rw [h0, Nat.cast_zero] at hS0
    have : (∑ n ∈ Finset.univ.filter (fun n : Fin N => (As n ∩ univ).Nonempty), (kn n : ℝ)) / M
        ≤ 0 := div_nonpos_of_nonpos_of_nonneg hS0 hM0.le
    linarith
  refine ⟨N, w, hK, fun ε B hε hB => ?_⟩
  obtain ⟨S, hS⟩ : ∃ S, S = Finset.univ.filter (fun n : Fin N => (As n ∩ B).Nonempty) :=
    ⟨_, rfl⟩
  have hK0 : (0 : ℝ) < ((∑ m, (w m).2 : ℕ) : ℝ) := by exact_mod_cast Nat.pos_of_ne_zero hK
  -- the atoms of `S` lie in the `ε`-thickening of `B`
  have hatoms : ∀ n ∈ S, xs (w n).1 ∈ thickening ε B := by
    intro n hn
    simp only [hS, Finset.mem_filter, Finset.mem_univ, true_and] at hn
    obtain ⟨b, hbA, hbB⟩ := hn
    exact mem_thickening_iff.2 ⟨b, hbB, (hjn n b hbA).trans hε⟩
  have hQ := sum_le_diracMix_apply xs w S hatoms
  -- convert to real numbers
  have hQfin : diracMix xs w (thickening ε B) ≠ ⊤ := by
    refine ne_top_of_le_ne_top (b := diracMix xs w univ) ?_ (measure_mono (subset_univ _))
    rw [diracMix_univ xs w hK]; exact ENNReal.one_ne_top
  have hQr := ENNReal.toReal_mono hQfin hQ
  rw [ENNReal.toReal_sum (fun n _ => ENNReal.mul_ne_top (ENNReal.natCast_ne_top _)
    (ENNReal.inv_ne_top.2 (by exact_mod_cast hK)))] at hQr
  simp only [ENNReal.toReal_mul, ENNReal.toReal_natCast, ENNReal.toReal_inv] at hQr
  rw [← Finset.sum_mul] at hQr
  have hSK : (∑ n ∈ S, (kn n : ℝ)) / M ≤ (∑ n ∈ S, ((w n).2 : ℝ)) * ((∑ m, (w m).2 : ℕ) : ℝ)⁻¹ := by
    rw [← div_eq_mul_inv]
    exact div_le_div_of_nonneg_left (Finset.sum_nonneg fun _ _ => Nat.cast_nonneg _) hK0 hKM
  have hreal : ((P : Measure Y) B).toReal ≤ (diracMix xs w (thickening ε B)).toReal + ε := by
    have := hkey B
    rw [← hS] at this
    linarith
  calc (P : Measure Y) B = ENNReal.ofReal ((P : Measure Y) B).toReal :=
        (ENNReal.ofReal_toReal (measure_ne_top _ _)).symm
    _ ≤ ENNReal.ofReal ((diracMix xs w (thickening ε B)).toReal + ε) :=
        ENNReal.ofReal_le_ofReal hreal
    _ = diracMix xs w (thickening ε B) + ENNReal.ofReal ε := by
        rw [ENNReal.ofReal_add ENNReal.toReal_nonneg (by linarith), ENNReal.ofReal_toReal hQfin]

/-- **Probability measures on a separable space form a second-countable space.** -/
theorem secondCountableTopology_probabilityMeasure :
    SecondCountableTopology (ProbabilityMeasure Y) := by
  rcases isEmpty_or_nonempty Y with hY | hY
  · have : IsEmpty (ProbabilityMeasure Y) := ⟨fun P => by
      have h := measure_univ (μ := (P : Measure Y))
      rw [univ_eq_empty_iff.2 hY, measure_empty] at h
      exact zero_ne_one h⟩
    infer_instance
  obtain ⟨xs, hxs⟩ := exists_dense_seq Y
  let f : (Σ N : ℕ, Fin N → ℕ × ℕ) → LevyProkhorov (ProbabilityMeasure Y) := fun q =>
    if h : ∑ m, (q.2 m).2 ≠ 0 then
      LevyProkhorov.ofMeasure ⟨diracMix xs q.2, ⟨diracMix_univ xs q.2 h⟩⟩
    else LevyProkhorov.ofMeasure ⟨Measure.dirac (xs 0), inferInstance⟩
  have hLP : SecondCountableTopology (LevyProkhorov (ProbabilityMeasure Y)) := by
    refine Metric.secondCountable_of_almost_dense_set fun ε hε => ⟨range f, countable_range f, ?_⟩
    intro P
    set δ := min ε 1 / 4 with hδdef
    have hδ : 0 < δ := by positivity
    have hδ1 : 2 * δ < 1 := by
      have : min ε 1 ≤ 1 := min_le_right _ _
      rw [hδdef]; linarith
    obtain ⟨N, w, hK, hnear⟩ := exists_diracMix_near xs hxs P.toMeasure hδ hδ1
    refine ⟨f ⟨N, w⟩, mem_range_self _, ?_⟩
    have hf : f ⟨N, w⟩ = LevyProkhorov.ofMeasure ⟨diracMix xs w, ⟨diracMix_univ xs w hK⟩⟩ := by
      simp only [f, ne_eq, hK, not_false_eq_true, dite_true]
    rw [hf, LevyProkhorov.dist_probabilityMeasure_def]
    have : IsProbabilityMeasure (diracMix xs w) := ⟨diracMix_univ xs w hK⟩
    refine (levyProkhorovDist_le_of_forall_le _ _ (by positivity : (0 : ℝ) ≤ 2 * δ)
      fun ε' B hε' hB => hnear ε' B hε' hB).trans ?_
    have : min ε 1 ≤ ε := min_le_left _ _
    rw [hδdef]; linarith
  exact (LevyProkhorov.probabilityMeasureHomeomorph (Ω := Y)).isInducing.secondCountableTopology

/-- **The Giry σ-algebra on probability measures on a separable Borel space
is the Borel σ-algebra of weak convergence.** -/
theorem borelSpace_probabilityMeasure' : BorelSpace (ProbabilityMeasure Y) :=
  have := secondCountableTopology_probabilityMeasure (Y := Y)
  borelSpace_probabilityMeasure

end Separable

end StatFoundations
