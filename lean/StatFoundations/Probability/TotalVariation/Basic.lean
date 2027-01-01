module

public import Mathlib

/-!
# Total variation distance

Moved from `Core27/TV.lean` (31 Dec 2026). Core 27 calls `tv` its
Definition 2.

Bridge lemmas between `tv` (Core 27's Definition 2, a supremum over
measurable sets with values in `[0, 1]`) and Mathlib's `tvDist` (values in
`[0, 2]`). All results are for probability measures.

* `tv_eq_of_isHahn`: if `s` is a Hahn set for `(P, Q)` (`P ≤ Q` on `s`,
  `Q ≤ P` on `sᶜ`), then `tv P Q = Q(s) - P(s)`.
* `tv_eq_half_tvDist`: `tv P Q = tvDist P Q / 2`.
* **F1**: `tv_nonneg`, `tv_le_one`, `tv_self`, `tv_comm`, `tv_triangle`.
* **G1** (data processing): `tv_map_le`.
* **F3** (invariance under measurable bijections): `tv_map_equiv`.
* **F4** (common factor): `tv_prod_right`, `tv_prod_left`.
* **F2** (Scheffé, set form): `tv_withDensity_of_le_on`, `scheffe`,
  `scheffe'`.
* `tv_telescope` (triangle inequality along a chain) and
  `tv_conv_left_le` (a common convolution factor cannot increase TV).
  Moved from `Core27/Lemma2.lean` and `Core27/Lemma1.lean` (round 2c).

Nothing here is assumed: every result is proved from Mathlib.
-/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace StatFoundations

/-- **Total variation distance** (Core 27's Definition 2): the supremum over
measurable `A` of `|P(A) - Q(A)|`. Intended for probability measures, where
all values are in `[0, 1]`; `tv_eq_half_tvDist` relates it to Mathlib's
`tvDist`. -/
noncomputable def tv {Ω : Type*} [MeasurableSpace Ω] (P Q : Measure Ω) : ℝ :=
  ⨆ A : {A : Set Ω // MeasurableSet A}, |(P A.1).toReal - (Q A.1).toReal|

variable {Ω Ω' β : Type*} [MeasurableSpace Ω] [MeasurableSpace Ω'] [MeasurableSpace β]

/-! ### Definition 2 and the Hahn set -/

/-- Definition 2 written with `Measure.real`. -/
lemma tv_eq_iSup_real (P Q : Measure Ω) :
    tv P Q = ⨆ A : {A : Set Ω // MeasurableSet A}, |P.real A.1 - Q.real A.1| := rfl

/-- Splitting a finite measure along a measurable set. -/
lemma real_split (μ : Measure Ω) [IsFiniteMeasure μ] {s : Set Ω} (hs : MeasurableSet s)
    (A : Set Ω) : μ.real A = μ.real (A ∩ s) + μ.real (A ∩ sᶜ) := by
  have h : A \ s = A ∩ sᶜ := by ext x; simp
  rw [← h, measureReal_inter_add_sdiff hs]

lemma hahn_real_le {P Q : Measure Ω} [IsFiniteMeasure Q] {s : Set Ω}
    (h : IsHahnDecomposition P Q s) {t : Set Ω} (ht : MeasurableSet t) :
    P.real (t ∩ s) ≤ Q.real (t ∩ s) := by
  have := Measure.le_iff.1 h.le_on t ht
  rw [Measure.restrict_apply ht, Measure.restrict_apply ht] at this
  simp only [Measure.real]
  exact ENNReal.toReal_mono (measure_ne_top _ _) this

lemma hahn_real_ge {P Q : Measure Ω} [IsFiniteMeasure P] {s : Set Ω}
    (h : IsHahnDecomposition P Q s) {t : Set Ω} (ht : MeasurableSet t) :
    Q.real (t ∩ sᶜ) ≤ P.real (t ∩ sᶜ) := by
  have := Measure.le_iff.1 h.ge_on_compl t ht
  rw [Measure.restrict_apply ht, Measure.restrict_apply ht] at this
  simp only [Measure.real]
  exact ENNReal.toReal_mono (measure_ne_top _ _) this

/-- With a Hahn set `s` for `(P, Q)`, every term of Definition 2 is at most
`Q(s) - P(s)`. -/
lemma abs_sub_le_of_isHahn {P Q : Measure Ω} [IsProbabilityMeasure P]
    [IsProbabilityMeasure Q] {s : Set Ω} (h : IsHahnDecomposition P Q s) {A : Set Ω}
    (hA : MeasurableSet A) : |P.real A - Q.real A| ≤ Q.real s - P.real s := by
  have hs := h.measurableSet
  have h1 := hahn_real_le h hA
  have h2 := hahn_real_le h hA.compl
  have h3 := hahn_real_ge h hA
  have h4 := hahn_real_ge h hA.compl
  have eP := real_split P hs A
  have eQ := real_split Q hs A
  have fP : P.real s = P.real (A ∩ s) + P.real (Aᶜ ∩ s) := by
    rw [inter_comm A, inter_comm Aᶜ]; exact real_split P hA s
  have fQ : Q.real s = Q.real (A ∩ s) + Q.real (Aᶜ ∩ s) := by
    rw [inter_comm A, inter_comm Aᶜ]; exact real_split Q hA s
  have gP : P.real sᶜ = P.real (A ∩ sᶜ) + P.real (Aᶜ ∩ sᶜ) := by
    rw [inter_comm A, inter_comm Aᶜ]; exact real_split P hA sᶜ
  have gQ : Q.real sᶜ = Q.real (A ∩ sᶜ) + Q.real (Aᶜ ∩ sᶜ) := by
    rw [inter_comm A, inter_comm Aᶜ]; exact real_split Q hA sᶜ
  have cP := probReal_compl_eq_one_sub (μ := P) hs
  have cQ := probReal_compl_eq_one_sub (μ := Q) hs
  rw [abs_le]
  constructor <;> linarith

/-- **Definition 2 at a Hahn set.** If `P ≤ Q` on `s` and `Q ≤ P` on `sᶜ`,
then `tv P Q = Q(s) - P(s)` (equivalently `P(sᶜ) - Q(sᶜ)`). -/
theorem tv_eq_of_isHahn {P Q : Measure Ω} [IsProbabilityMeasure P]
    [IsProbabilityMeasure Q] {s : Set Ω} (h : IsHahnDecomposition P Q s) :
    tv P Q = Q.real s - P.real s := by
  have hs := h.measurableSet
  have : Nonempty {A : Set Ω // MeasurableSet A} := ⟨⟨∅, MeasurableSet.empty⟩⟩
  rw [tv_eq_iSup_real]
  apply le_antisymm
  · exact ciSup_le fun A => abs_sub_le_of_isHahn h A.2
  · have hb : BddAbove (range fun A : {A : Set Ω // MeasurableSet A} =>
        |P.real A.1 - Q.real A.1|) := by
      refine ⟨Q.real s - P.real s, ?_⟩
      rintro _ ⟨A, rfl⟩
      exact abs_sub_le_of_isHahn h A.2
    refine le_ciSup_of_le hb ⟨s, hs⟩ ?_
    show Q.real s - P.real s ≤ |P.real s - Q.real s|
    rw [abs_sub_comm]
    exact le_abs_self _

/-- **Definition 2 is half of Mathlib's `tvDist`** for probability measures. -/
theorem tv_eq_half_tvDist (P Q : Measure Ω) [IsProbabilityMeasure P]
    [IsProbabilityMeasure Q] : tv P Q = tvDist P Q / 2 := by
  obtain ⟨s, h⟩ := exists_isHahnDecomposition P Q
  rw [tv_eq_of_isHahn h, h.tvDist_eq, probReal_compl_eq_one_sub h.measurableSet,
    probReal_compl_eq_one_sub h.measurableSet]
  ring

/-- Every term of Definition 2 is at most `tv P Q`. -/
lemma abs_sub_le_tv (P Q : Measure Ω) [IsProbabilityMeasure P] [IsProbabilityMeasure Q]
    {A : Set Ω} (hA : MeasurableSet A) : |P.real A - Q.real A| ≤ tv P Q := by
  obtain ⟨s, h⟩ := exists_isHahnDecomposition P Q
  rw [tv_eq_of_isHahn h]
  exact abs_sub_le_of_isHahn h hA

/-- A bound on every term of Definition 2 bounds `tv`. -/
lemma tv_le_of_forall {P Q : Measure Ω} {c : ℝ}
    (h : ∀ A : Set Ω, MeasurableSet A → |P.real A - Q.real A| ≤ c) : tv P Q ≤ c := by
  have : Nonempty {A : Set Ω // MeasurableSet A} := ⟨⟨∅, MeasurableSet.empty⟩⟩
  rw [tv_eq_iSup_real]
  exact ciSup_le fun A => h A.1 A.2

/-! ### F1: TV is a metric with values in `[0, 1]` -/

section F1

variable (P Q R : Measure Ω) [IsProbabilityMeasure P] [IsProbabilityMeasure Q]
  [IsProbabilityMeasure R]

theorem tv_nonneg : 0 ≤ tv P Q := by
  rw [tv_eq_half_tvDist]; have := tvDist_nonneg (μ := P) (ν := Q); linarith

theorem tv_le_one : tv P Q ≤ 1 := by
  rw [tv_eq_half_tvDist]
  have := tvDist_le_add (μ := P) (ν := Q)
  simp only [probReal_univ] at this
  linarith

theorem tv_self : tv P P = 0 := by
  rw [tv_eq_half_tvDist, tvDist_self]; simp

theorem tv_comm : tv P Q = tv Q P := by
  rw [tv_eq_half_tvDist, tv_eq_half_tvDist, tvDist_comm]

theorem tv_triangle : tv P R ≤ tv P Q + tv Q R := by
  rw [tv_eq_half_tvDist, tv_eq_half_tvDist, tv_eq_half_tvDist]
  have := tvDist_triangle P Q R
  linarith

end F1

/-! ### G1 and F3: measurable maps and bijections -/

/-- **Data processing (G1).** Pushing both laws forward along a measurable
map cannot increase TV. -/
theorem tv_map_le (P Q : Measure Ω) [IsProbabilityMeasure P] [IsProbabilityMeasure Q]
    {f : Ω → Ω'} (hf : Measurable f) : tv (P.map f) (Q.map f) ≤ tv P Q := by
  refine tv_le_of_forall fun A hA => ?_
  have := abs_sub_le_tv P Q (hf hA)
  simp only [Measure.real] at this ⊢
  rwa [Measure.map_apply hf hA, Measure.map_apply hf hA]

/-- **F3.** TV is invariant under a measurable bijection with measurable
inverse. -/
theorem tv_map_equiv (P Q : Measure Ω) [IsProbabilityMeasure P] [IsProbabilityMeasure Q]
    (e : Ω ≃ᵐ Ω') : tv (P.map e) (Q.map e) = tv P Q := by
  apply le_antisymm (tv_map_le P Q e.measurable)
  have := tv_map_le (P.map e) (Q.map e) e.symm.measurable
  rwa [MeasurableEquiv.map_symm_map, MeasurableEquiv.map_symm_map] at this

/-! ### F4: a common independent factor -/

lemma prod_restrict_le {P Q : Measure Ω} {R : Measure β} [SFinite P] [SFinite Q]
    [SFinite R] {t : Set Ω} (h : P.restrict t ≤ Q.restrict t) :
    (P.prod R).restrict (t ×ˢ univ) ≤ (Q.prod R).restrict (t ×ˢ univ) := by
  rw [← Measure.prod_restrict, ← Measure.prod_restrict, Measure.restrict_univ]
  refine Measure.le_iff.2 fun C hC => ?_
  rw [Measure.prod_apply hC, Measure.prod_apply hC]
  exact lintegral_mono' h le_rfl

/-- **F4.** A common independent factor on the right does not change TV:
`TV(P ⊗ R, Q ⊗ R) = TV(P, Q)`. -/
theorem tv_prod_right (P Q : Measure Ω) (R : Measure β) [IsProbabilityMeasure P]
    [IsProbabilityMeasure Q] [IsProbabilityMeasure R] :
    tv (P.prod R) (Q.prod R) = tv P Q := by
  obtain ⟨s, h⟩ := exists_isHahnDecomposition P Q
  have hs := h.measurableSet
  have hc : (s ×ˢ (univ : Set β))ᶜ = sᶜ ×ˢ univ := by ext ⟨x, y⟩; simp
  have hH : IsHahnDecomposition (P.prod R) (Q.prod R) (s ×ˢ univ) :=
    { measurableSet := hs.prod MeasurableSet.univ
      le_on := prod_restrict_le h.le_on
      ge_on_compl := by rw [hc]; exact prod_restrict_le h.ge_on_compl }
  rw [tv_eq_of_isHahn hH, tv_eq_of_isHahn h, measureReal_prod_prod, measureReal_prod_prod,
    probReal_univ, mul_one, mul_one]

/-- **F4**, with the common factor on the left. -/
theorem tv_prod_left (P Q : Measure Ω) (R : Measure β) [IsProbabilityMeasure P]
    [IsProbabilityMeasure Q] [IsProbabilityMeasure R] :
    tv (R.prod P) (R.prod Q) = tv P Q := by
  rw [← tv_prod_right P Q R]
  apply le_antisymm
  · have := tv_map_le (P.prod R) (Q.prod R) measurable_swap
    rwa [Measure.prod_swap, Measure.prod_swap] at this
  · have := tv_map_le (R.prod P) (R.prod Q) measurable_swap
    rwa [Measure.prod_swap, Measure.prod_swap] at this

/-! ### F2: Scheffé's identity (set form) -/

/-- If `f ≤ g` on `s` and `g ≤ f` on `sᶜ`, then for `P = f·ρ`, `Q = g·ρ`,
`TV(P, Q) = P(sᶜ) - Q(sᶜ)`. No σ-finiteness of `ρ` is needed. -/
theorem tv_withDensity_of_le_on (ρ : Measure Ω) {f g : Ω → ℝ≥0∞} (hf : Measurable f)
    (hg : Measurable g) [IsProbabilityMeasure (ρ.withDensity f)]
    [IsProbabilityMeasure (ρ.withDensity g)] {s : Set Ω} (hs : MeasurableSet s)
    (hle : ∀ x ∈ s, f x ≤ g x) (hge : ∀ x ∈ sᶜ, g x ≤ f x) :
    tv (ρ.withDensity f) (ρ.withDensity g)
      = (ρ.withDensity f).real sᶜ - (ρ.withDensity g).real sᶜ := by
  have hH : IsHahnDecomposition (ρ.withDensity f) (ρ.withDensity g) s :=
    { measurableSet := hs
      le_on := Measure.le_iff.2 fun t ht => by
        rw [Measure.restrict_apply ht, Measure.restrict_apply ht,
          withDensity_apply _ (ht.inter hs), withDensity_apply _ (ht.inter hs)]
        exact setLIntegral_mono hg fun x hx => hle x hx.2
      ge_on_compl := Measure.le_iff.2 fun t ht => by
        rw [Measure.restrict_apply ht, Measure.restrict_apply ht,
          withDensity_apply _ (ht.inter hs.compl), withDensity_apply _ (ht.inter hs.compl)]
        exact setLIntegral_mono hf fun x hx => hge x hx.2 }
  rw [tv_eq_of_isHahn hH, probReal_compl_eq_one_sub hs, probReal_compl_eq_one_sub hs]
  ring

/-- **F2 (Scheffé), as Core 27 uses it.** For `P = f·ρ` and `Q = g·ρ`,
`TV(P, Q) = P{f > g} - Q{f > g}`. -/
theorem scheffe (ρ : Measure Ω) {f g : Ω → ℝ≥0∞} (hf : Measurable f) (hg : Measurable g)
    [IsProbabilityMeasure (ρ.withDensity f)] [IsProbabilityMeasure (ρ.withDensity g)] :
    tv (ρ.withDensity f) (ρ.withDensity g)
      = (ρ.withDensity f).real {x | g x < f x} - (ρ.withDensity g).real {x | g x < f x} := by
  have hc : {x | f x ≤ g x}ᶜ = {x | g x < f x} := by ext x; simp
  have := tv_withDensity_of_le_on ρ hf hg (measurableSet_le hf hg) (fun x (hx : f x ≤ g x) => hx)
    (fun x hx => by
      simp only [mem_compl_iff, mem_ofPred_eq, not_le] at hx
      exact hx.le)
  rwa [hc] at this

/-- **F2 (Scheffé)** with `≥`: `TV(P, Q) = P{f ≥ g} - Q{f ≥ g}`. -/
theorem scheffe' (ρ : Measure Ω) {f g : Ω → ℝ≥0∞} (hf : Measurable f) (hg : Measurable g)
    [IsProbabilityMeasure (ρ.withDensity f)] [IsProbabilityMeasure (ρ.withDensity g)] :
    tv (ρ.withDensity f) (ρ.withDensity g)
      = (ρ.withDensity f).real {x | g x ≤ f x} - (ρ.withDensity g).real {x | g x ≤ f x} := by
  have hc : {x | f x < g x}ᶜ = {x | g x ≤ f x} := by ext x; simp
  have := tv_withDensity_of_le_on ρ hf hg (measurableSet_lt hf hg) (fun x (hx : f x < g x) => hx.le)
    (fun x hx => by
      simp only [mem_compl_iff, mem_ofPred_eq, not_lt] at hx
      exact hx)
  rwa [hc] at this

/-! ### Chains and convolution -/

/-- **Telescoping.** `TV(Pₙ, P₀) ≤ Σ_{i<n} TV(P_{i+1}, Pᵢ)`. -/
theorem tv_telescope (P : ℕ → Measure Ω) [∀ i, IsProbabilityMeasure (P i)] (n : ℕ) :
    tv (P n) (P 0) ≤ ∑ i ∈ Finset.range n, tv (P (i + 1)) (P i) := by
  induction n with
  | zero => simp [tv_self]
  | succ n ih =>
    rw [Finset.sum_range_succ]
    have := tv_triangle (P (n + 1)) (P n) (P 0)
    linarith

/-- A common convolution factor cannot increase TV:
`TV(R ∗ P, R ∗ Q) ≤ TV(P, Q)` (F4 and data processing). -/
theorem tv_conv_left_le {ι : Type*} [Fintype ι] (R P Q : Measure (EuclideanSpace ℝ ι))
    [IsProbabilityMeasure R] [IsProbabilityMeasure P] [IsProbabilityMeasure Q] :
    tv (R ∗ P) (R ∗ Q) ≤ tv P Q := by
  unfold Measure.conv
  calc tv ((R.prod P).map fun x => x.1 + x.2) ((R.prod Q).map fun x => x.1 + x.2)
      ≤ tv (R.prod P) (R.prod Q) := tv_map_le _ _ (measurable_fst.add measurable_snd)
    _ = tv P Q := tv_prod_left P Q R

end StatFoundations
