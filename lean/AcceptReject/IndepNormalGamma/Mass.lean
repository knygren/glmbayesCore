module

public import AcceptReject.IndepNormalGamma.GammaPieces
public import AcceptReject.IndepNormalGamma.Tightness
public import Mathlib.MeasureTheory.Integral.Bochner.Set

/-!
# Core 05, Sections 3.3–3.6: the envelope as a density, its mass, and
# the guaranteed acceptance (Corollary 1)

For anchors `a : Fin (K+1) → ℝ` the **envelope density** on the ψ scale is
the sum of its segments, each on a half-open interval:

    q̃(ψ) = 1{ψ < a₀} e^{U_left(ψ)} + Σⱼ 1{aⱼ ≤ ψ < aⱼ₊₁} e^{U_cell j(ψ)}
           + 1{ψ ≥ a_K} e^{U_right(ψ)}            (`envDensity`).

* `exp_ell_le_envDensity`: `e^ℓ ≤ q̃` everywhere, for any anchors
  (Propositions 3–4 in density form).
* Lemma 3 on each segment: under Assumption A every segment has finite
  mass (`integrable_leftFun`, `integrable_cellFun`, `integrable_rightFun`),
  so `Z_U = ∫ q̃ < ∞` (`integrable_envDensity`) and
  `Z_U = M_left + Σⱼ M̄ⱼ + M_right` (`ZU_eq`); `Z_ℓ = ∫ e^ℓ` is finite and
  positive with `Z_ℓ ≤ Z_U` (`Zell_pos`, `Zell_le_ZU`).
* `cellMass_split`: the mass of a cell is the sum of the masses of its two
  gamma pieces, split at the crossing point, so the proposal is a finite
  mixture of truncated gamma distributions (Section 3.3).
* **Corollary 1** (`corollary1`): for strictly increasing anchors,
  `Σⱼ e^{-Δⱼ} M̄ⱼ ≤ Z_ℓ`, so the acceptance probability `Z_ℓ/Z_U` is at
  least `Σⱼ e^{-Δⱼ} M̄ⱼ / Z_U` (`corollary1_ratio`).
* **N1, integrated** (`acceptance_ge_mesh`): if every cell has width at most
  `h`, then with `C = r/32 + T₂ e^{2a_K}`,
  `e^{-C h²} (Z_U - M_left - M_right) ≤ Z_ℓ`; i.e. the acceptance
  probability is at least `(1 - η) e^{-C h²}`, `η` the tails' share of
  `Z_U`. It tends to 1 as the mesh and the tails' share go to 0.

Nothing is assumed.
-/

@[expose] public section

open Real MeasureTheory Set

namespace AcceptReject.IndepNormalGamma

/-- The cell `[aⱼ, aⱼ₊₁)` of the grid. -/
def cellSet {K : ℕ} (a : Fin (K + 1) → ℝ) (j : Fin K) : Set ℝ := Ico (a j.castSucc) (a j.succ)

theorem measurableSet_cellSet {K : ℕ} (a : Fin (K + 1) → ℝ) (j : Fin K) :
    MeasurableSet (cellSet a j) := measurableSet_Ico

open Classical in
/-- Every `ψ` with `a₀ ≤ ψ < a_K` lies in some cell `[aⱼ, aⱼ₊₁)`. -/
theorem exists_cell {K : ℕ} (a : Fin (K + 1) → ℝ) {ψ : ℝ} (h0 : a 0 ≤ ψ)
    (hK : ψ < a (Fin.last K)) : ∃ j : Fin K, a j.castSucc ≤ ψ ∧ ψ < a j.succ := by
  let b : ℕ → ℝ := fun i => if h : i < K + 1 then a ⟨i, h⟩ else a (Fin.last K)
  have hb : ∀ i (h : i < K + 1), b i = a ⟨i, h⟩ := by
    intro i h
    show (if h : i < K + 1 then a ⟨i, h⟩ else a (Fin.last K)) = _
    simp [h]
  have hbK : ψ < b K := by
    rw [hb K (Nat.lt_succ_self K)]
    exact hK
  have hex : ∃ i, ψ < b i := ⟨K, hbK⟩
  have hmK : Nat.find hex ≤ K := Nat.find_min' hex hbK
  have hm0 : Nat.find hex ≠ 0 := by
    intro h
    have hs := Nat.find_spec hex
    rw [h, hb 0 (Nat.succ_pos K)] at hs
    exact absurd hs (not_lt.2 h0)
  obtain ⟨j, hj⟩ : ∃ j, Nat.find hex = j + 1 := ⟨Nat.find hex - 1, by omega⟩
  have hjK : j < K := by omega
  have hlow : b j ≤ ψ := not_lt.1 (Nat.find_min hex (by omega))
  have hup : ψ < b (j + 1) := by
    rw [← hj]
    exact Nat.find_spec hex
  rw [hb j (by omega)] at hlow
  rw [hb (j + 1) (by omega)] at hup
  exact ⟨⟨j, hjK⟩, hlow, hup⟩

namespace Data

variable (d : Data)

/-! ### The two gamma pieces of a cell -/

/-- The left piece of the cell `[u, v]` (tangent at `u`). -/
noncomputable def pieceL (u v ψ : ℝ) : ℝ :=
  piece (d.V u - d.dV u * u + d.DtCell u v) (d.dV u) (d.c + d.sCell v / 2) ψ

/-- The right piece of the cell `[u, v]` (tangent at `v`). -/
noncomputable def pieceR (u v ψ : ℝ) : ℝ :=
  piece (d.V v - d.dV v * v + d.DtCell u v) (d.dV v) (d.c + d.sCell v / 2) ψ

theorem cellEnv_eq_pieces (u v ψ : ℝ) :
    d.cellEnv u v ψ = min (d.pieceL u v ψ) (d.pieceR u v ψ) := d.cellEnv_eq_min_piece u v ψ

theorem pieceL_sub_pieceR (u v ψ : ℝ) :
    d.pieceL u v ψ - d.pieceR u v ψ = d.T u ψ - d.T v ψ := by
  simp only [pieceL, pieceR, piece, T]
  ring

theorem continuous_cellEnv (u v : ℝ) : Continuous (d.cellEnv u v) := by
  have e : d.cellEnv u v = fun ψ => min (d.pieceL u v ψ) (d.pieceR u v ψ) :=
    funext (d.cellEnv_eq_pieces u v)
  rw [e]
  exact (continuous_piece _ _ _).min (continuous_piece _ _ _)

theorem integrable_exp_cellEnv (hA : d.AssumptionA) (u v : ℝ) :
    Integrable (fun ψ => exp (d.cellEnv u v ψ)) := by
  have hL : Integrable (fun ψ => exp (d.pieceL u v ψ)) :=
    integrable_exp_piece (d.dV_pos hA u) (d.cell_rho_pos v)
  refine hL.mono' (d.continuous_cellEnv u v).rexp.aestronglyMeasurable (ae_of_all _ fun ψ => ?_)
  rw [Real.norm_eq_abs, abs_of_pos (exp_pos _), d.cellEnv_eq_pieces]
  exact exp_le_exp.2 (min_le_left _ _)

/-- **Lemma 3 on a cell**: the mass of the cell `[u, v)` is the sum of the
masses of its two gamma pieces, split at the crossing point `ψ*`. -/
theorem cellMass_split (hA : d.AssumptionA) {u v : ℝ} (huv : u ≤ v) :
    ∃ ψs ∈ Icc u v, ∫ ψ in Ico u v, exp (d.cellEnv u v ψ)
      = (∫ ψ in Ico u ψs, exp (d.pieceL u v ψ)) + ∫ ψ in Ico ψs v, exp (d.pieceR u v ψ) := by
  obtain ⟨ψs, ⟨h1, h2⟩, hleft, hright⟩ := d.cell_crossing huv
  refine ⟨ψs, ⟨h1, h2⟩, ?_⟩
  have hI := d.integrable_exp_cellEnv hA u v
  rw [← Set.Ico_union_Ico_eq_Ico h1 h2,
    setIntegral_union Set.Ico_disjoint_Ico_same measurableSet_Ico hI.integrableOn hI.integrableOn]
  congr 1
  · refine setIntegral_congr_fun measurableSet_Ico (fun ψ hψ => ?_)
    show exp (d.cellEnv u v ψ) = exp (d.pieceL u v ψ)
    have hle : d.pieceL u v ψ ≤ d.pieceR u v ψ := by
      have := hleft ψ hψ.2.le
      have e := d.pieceL_sub_pieceR u v ψ
      linarith
    rw [d.cellEnv_eq_pieces, min_eq_left hle]
  · refine setIntegral_congr_fun measurableSet_Ico (fun ψ hψ => ?_)
    show exp (d.cellEnv u v ψ) = exp (d.pieceR u v ψ)
    have hle : d.pieceR u v ψ ≤ d.pieceL u v ψ := by
      have := hright ψ hψ.1
      have e := d.pieceL_sub_pieceR u v ψ
      linarith
    rw [d.cellEnv_eq_pieces, min_eq_right hle]

/-! ### The envelope density on a grid -/

variable {K : ℕ} (a : Fin (K + 1) → ℝ)

/-- The left tail's envelope, `e^{U}` on `ψ < a₀`. -/
noncomputable def leftFun (ψ : ℝ) : ℝ := exp (d.leftEnv (a 0) ψ)

/-- Cell `j`'s envelope. -/
noncomputable def cellFun (j : Fin K) (ψ : ℝ) : ℝ := exp (d.cellEnv (a j.castSucc) (a j.succ) ψ)

/-- The right tail's envelope, `e^{U}` on `ψ ≥ a_K`. -/
noncomputable def rightFun (ψ : ℝ) : ℝ := exp (d.rightEnv (a (Fin.last K)) ψ)

/-- The envelope density `q̃ = e^U` on the whole line. -/
noncomputable def envDensity (ψ : ℝ) : ℝ :=
  (Iio (a 0)).indicator (d.leftFun a) ψ + ∑ j, (cellSet a j).indicator (d.cellFun a j) ψ
    + (Ici (a (Fin.last K))).indicator (d.rightFun a) ψ

/-- `Z_ℓ = ∫ e^ℓ`, the normalizing constant of the target (up to the
constant of Section 3.1). -/
noncomputable def Zell : ℝ := ∫ ψ, exp (d.ell ψ)

/-- `Z_U = ∫ q̃`, the total envelope mass. -/
noncomputable def ZU : ℝ := ∫ ψ, d.envDensity a ψ

noncomputable def massLeft : ℝ := ∫ ψ in Iio (a 0), d.leftFun a ψ

/-- `M̄ⱼ`, the envelope mass of cell `j`. -/
noncomputable def massCell (j : Fin K) : ℝ := ∫ ψ in cellSet a j, d.cellFun a j ψ

noncomputable def massRight : ℝ := ∫ ψ in Ici (a (Fin.last K)), d.rightFun a ψ

/-- **Propositions 3–4, density form**: `e^ℓ ≤ q̃` everywhere, for any
anchors. -/
theorem exp_ell_le_envDensity (ψ : ℝ) : exp (d.ell ψ) ≤ d.envDensity a ψ := by
  have hL : 0 ≤ (Iio (a 0)).indicator (d.leftFun a) ψ :=
    Set.indicator_nonneg (fun _ _ => (exp_pos _).le) ψ
  have hC : ∀ j : Fin K, 0 ≤ (cellSet a j).indicator (d.cellFun a j) ψ :=
    fun j => Set.indicator_nonneg (fun _ _ => (exp_pos _).le) ψ
  have hS : 0 ≤ ∑ j, (cellSet a j).indicator (d.cellFun a j) ψ :=
    Finset.sum_nonneg fun j _ => hC j
  have hR : 0 ≤ (Ici (a (Fin.last K))).indicator (d.rightFun a) ψ :=
    Set.indicator_nonneg (fun _ _ => (exp_pos _).le) ψ
  unfold envDensity
  by_cases h0 : ψ < a 0
  · have e : (Iio (a 0)).indicator (d.leftFun a) ψ = d.leftFun a ψ := Set.indicator_of_mem h0 _
    have h1 : exp (d.ell ψ) ≤ d.leftFun a ψ := exp_le_exp.2 (d.ell_le_leftEnv h0.le)
    linarith
  by_cases hK : a (Fin.last K) ≤ ψ
  · have e : (Ici (a (Fin.last K))).indicator (d.rightFun a) ψ = d.rightFun a ψ :=
      Set.indicator_of_mem hK _
    have h1 : exp (d.ell ψ) ≤ d.rightFun a ψ := exp_le_exp.2 (d.ell_le_rightEnv hK)
    linarith
  obtain ⟨j, hj1, hj2⟩ := exists_cell a (not_lt.1 h0) (not_le.1 hK)
  have hmem : ψ ∈ cellSet a j := show ψ ∈ Ico _ _ from ⟨hj1, hj2⟩
  have e : (cellSet a j).indicator (d.cellFun a j) ψ = d.cellFun a j ψ :=
    Set.indicator_of_mem hmem _
  have h1 : exp (d.ell ψ) ≤ d.cellFun a j ψ := exp_le_exp.2 (d.ell_le_cellEnv hj1 hj2.le)
  have hsum := Finset.single_le_sum (f := fun j => (cellSet a j).indicator (d.cellFun a j) ψ)
    (fun i _ => hC i) (Finset.mem_univ j)
  linarith

/-! ### Continuity and finite masses (Lemma 3) -/

theorem continuous_V : Continuous d.V :=
  continuous_iff_continuousAt.2 fun ψ => (d.hasDerivAt_V ψ).continuousAt

theorem continuous_D : Continuous d.D := by
  rw [continuous_iff_continuousAt]
  intro ψ
  have h1 : ContinuousAt d.Splus (exp ψ) := (d.hasDerivAt_Splus (exp_pos ψ).le).continuousAt
  have h2 : ContinuousAt (fun x => d.Splus (exp x)) ψ := h1.comp Real.continuous_exp.continuousAt
  exact continuousAt_const.mul h2

theorem continuous_ell : Continuous d.ell :=
  (d.continuous_V.sub (continuous_const.mul Real.continuous_exp)).add d.continuous_D

theorem integrable_leftFun (hA : d.AssumptionA) : Integrable (d.leftFun a) := by
  have e : d.leftFun a = fun ψ =>
      exp (piece (d.V (a 0) - d.dV (a 0) * a 0) (d.dV (a 0)) (d.c + d.sL (a 0) / 2) ψ) :=
    funext fun ψ => by simp only [leftFun, leftEnv_eq_piece]
  rw [e]
  exact integrable_exp_piece (d.dV_pos hA _) (d.left_rho_pos _)

theorem integrable_rightFun (hA : d.AssumptionA) : Integrable (d.rightFun a) := by
  have e : d.rightFun a = fun ψ =>
      exp (piece (d.V (a (Fin.last K)) - d.dV (a (Fin.last K)) * a (Fin.last K)
        + d.D (a (Fin.last K))) (d.dV (a (Fin.last K))) d.c ψ) :=
    funext fun ψ => by simp only [rightFun, rightEnv_eq_piece]
  rw [e]
  exact integrable_exp_piece (d.dV_pos hA _) d.c_pos

theorem integrable_cellFun (hA : d.AssumptionA) (j : Fin K) : Integrable (d.cellFun a j) :=
  d.integrable_exp_cellEnv hA _ _

/-- **`Z_U < ∞`**: under Assumption A the envelope density is integrable. -/
theorem integrable_envDensity (hA : d.AssumptionA) : Integrable (d.envDensity a) := by
  have hL : Integrable (fun ψ => (Iio (a 0)).indicator (d.leftFun a) ψ) :=
    (d.integrable_leftFun a hA).indicator measurableSet_Iio
  have hC : Integrable (fun ψ => ∑ j, (cellSet a j).indicator (d.cellFun a j) ψ) :=
    integrable_finsetSum Finset.univ fun j _ =>
      (d.integrable_cellFun a hA j).indicator (measurableSet_cellSet a j)
  have hR : Integrable (fun ψ => (Ici (a (Fin.last K))).indicator (d.rightFun a) ψ) :=
    (d.integrable_rightFun a hA).indicator measurableSet_Ici
  exact (hL.add hC).add hR

/-- The target `e^ℓ` is integrable (dominated by the envelope). -/
theorem integrable_exp_ell (hA : d.AssumptionA) : Integrable (fun ψ => exp (d.ell ψ)) := by
  let a0 : Fin 1 → ℝ := fun _ => 0
  refine (d.integrable_envDensity a0 hA).mono' d.continuous_ell.rexp.aestronglyMeasurable
    (ae_of_all _ fun ψ => ?_)
  rw [Real.norm_eq_abs, abs_of_pos (exp_pos _)]
  exact d.exp_ell_le_envDensity a0 ψ

/-- `Z_U` is the sum of the segment masses. -/
theorem ZU_eq (hA : d.AssumptionA) :
    d.ZU a = d.massLeft a + ∑ j, d.massCell a j + d.massRight a := by
  have hL : Integrable (fun ψ => (Iio (a 0)).indicator (d.leftFun a) ψ) :=
    (d.integrable_leftFun a hA).indicator measurableSet_Iio
  have hC : Integrable (fun ψ => ∑ j, (cellSet a j).indicator (d.cellFun a j) ψ) :=
    integrable_finsetSum Finset.univ fun j _ =>
      (d.integrable_cellFun a hA j).indicator (measurableSet_cellSet a j)
  have hR : Integrable (fun ψ => (Ici (a (Fin.last K))).indicator (d.rightFun a) ψ) :=
    (d.integrable_rightFun a hA).indicator measurableSet_Ici
  have hLC : Integrable (fun ψ => (Iio (a 0)).indicator (d.leftFun a) ψ
      + ∑ j, (cellSet a j).indicator (d.cellFun a j) ψ) := hL.add hC
  unfold ZU envDensity massLeft massCell massRight
  rw [integral_add hLC hR, integral_add hL hC,
    integral_finsetSum _ fun j _ =>
      (d.integrable_cellFun a hA j).indicator (measurableSet_cellSet a j),
    integral_indicator measurableSet_Iio, integral_indicator measurableSet_Ici]
  refine congrArg₂ (· + ·) (congrArg₂ (· + ·) rfl ?_) rfl
  exact Finset.sum_congr rfl fun j _ => integral_indicator (measurableSet_cellSet a j)

theorem Zell_le_ZU (hA : d.AssumptionA) : d.Zell ≤ d.ZU a :=
  integral_mono (d.integrable_exp_ell hA) (d.integrable_envDensity a hA)
    fun ψ => d.exp_ell_le_envDensity a ψ

theorem Zell_pos (hA : d.AssumptionA) : 0 < d.Zell := by
  have : NeZero (volume : Measure ℝ) :=
    ⟨fun h => by simpa [h] using (Real.volume_Icc (a := 0) (b := 1))⟩
  exact integral_exp_pos (d.integrable_exp_ell hA)

theorem ZU_pos (hA : d.AssumptionA) : 0 < d.ZU a :=
  (d.Zell_pos hA).trans_le (d.Zell_le_ZU a hA)

/-! ### Corollary 1 -/

theorem massCell_nonneg (j : Fin K) : 0 ≤ d.massCell a j :=
  setIntegral_nonneg (measurableSet_cellSet a j) fun _ _ => (exp_pos _).le

/-- **Corollary 1 (guaranteed acceptance).** For strictly increasing
anchors, `Σⱼ e^{-Δⱼ} M̄ⱼ ≤ Z_ℓ`. -/
theorem corollary1 (hA : d.AssumptionA) (ha : StrictMono a) :
    ∑ j, exp (-(d.cellLoss (a j.castSucc) (a j.succ))) * d.massCell a j ≤ d.Zell := by
  have hI := d.integrable_exp_ell hA
  have hcell : ∀ j : Fin K, exp (-(d.cellLoss (a j.castSucc) (a j.succ))) * d.massCell a j
      ≤ ∫ ψ in cellSet a j, exp (d.ell ψ) := by
    intro j
    unfold massCell
    rw [← integral_const_mul]
    have hf := ((d.integrable_cellFun a hA j).const_mul
      (exp (-(d.cellLoss (a j.castSucc) (a j.succ))))).integrableOn (s := cellSet a j)
    refine setIntegral_mono_on hf hI.integrableOn (measurableSet_cellSet a j) (fun ψ hψ => ?_)
    have hψ' : ψ ∈ Ico (a j.castSucc) (a j.succ) := hψ
    have h7 := d.lemma7 hψ'.1 hψ'.2.le
    simp only [cellFun]
    rw [← Real.exp_add]
    exact exp_le_exp.2 (by linarith)
  have hdisj : Pairwise (Function.onFun Disjoint (cellSet a)) := by
    intro i j hij
    show Disjoint (cellSet a i) (cellSet a j)
    rcases lt_or_gt_of_ne hij with h | h
    · have hle : a i.succ ≤ a j.castSucc := ha.monotone (Fin.succ_le_castSucc_iff.2 h)
      refine Set.disjoint_left.2 fun x hx hy => ?_
      simp only [cellSet, Set.mem_Ico] at hx hy
      exact (lt_irrefl x (lt_of_lt_of_le hx.2 (hle.trans hy.1))).elim
    · have hle : a j.succ ≤ a i.castSucc := ha.monotone (Fin.succ_le_castSucc_iff.2 h)
      refine Set.disjoint_left.2 fun x hx hy => ?_
      simp only [cellSet, Set.mem_Ico] at hx hy
      exact (lt_irrefl x (lt_of_lt_of_le hy.2 (hle.trans hx.1))).elim
  have hU : ∫ ψ in ⋃ j, cellSet a j, exp (d.ell ψ) = ∑ j, ∫ ψ in cellSet a j, exp (d.ell ψ) :=
    integral_iUnion_fintype (measurableSet_cellSet a) hdisj (fun _ => hI.integrableOn)
  have hle : ∫ ψ in ⋃ j, cellSet a j, exp (d.ell ψ) ≤ d.Zell :=
    setIntegral_le_integral hI (ae_of_all _ fun ψ => (exp_pos _).le)
  calc ∑ j, exp (-(d.cellLoss (a j.castSucc) (a j.succ))) * d.massCell a j
      ≤ ∑ j, ∫ ψ in cellSet a j, exp (d.ell ψ) := Finset.sum_le_sum fun j _ => hcell j
    _ = ∫ ψ in ⋃ j, cellSet a j, exp (d.ell ψ) := hU.symm
    _ ≤ d.Zell := hle

/-- **Corollary 1**, as a bound on the acceptance probability `Z_ℓ/Z_U`. -/
theorem corollary1_ratio (hA : d.AssumptionA) (ha : StrictMono a) :
    (∑ j, exp (-(d.cellLoss (a j.castSucc) (a j.succ))) * d.massCell a j) / d.ZU a
      ≤ d.Zell / d.ZU a :=
  div_le_div_of_nonneg_right (d.corollary1 a hA ha) (d.ZU_pos a hA).le

/-! ### N1, integrated: the acceptance tends to 1 under refinement -/

/-- **N1.** If every cell has width at most `h`, then with
`C = r/32 + T₂ e^{2a_K}`, `e^{-C h²} (Z_U - M_left - M_right) ≤ Z_ℓ`: the
acceptance probability is at least `(1 - η) e^{-C h²}`, where `η` is the
tails' share of `Z_U`. -/
theorem acceptance_ge_mesh (hA : d.AssumptionA) (ha : StrictMono a) {h : ℝ}
    (hh : ∀ j : Fin K, a j.succ - a j.castSucc ≤ h) :
    exp (-((d.r / 32 + d.tsq * exp (a (Fin.last K)) ^ 2) * h ^ 2))
        * (d.ZU a - d.massLeft a - d.massRight a) ≤ d.Zell := by
  have hC0 : 0 ≤ d.r / 32 + d.tsq * exp (a (Fin.last K)) ^ 2 :=
    add_nonneg (by positivity) (mul_nonneg d.tsq_nonneg (sq_nonneg _))
  have hsum : exp (-((d.r / 32 + d.tsq * exp (a (Fin.last K)) ^ 2) * h ^ 2)) * ∑ j, d.massCell a j
      ≤ ∑ j, exp (-(d.cellLoss (a j.castSucc) (a j.succ))) * d.massCell a j := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro j _
    have huv : a j.castSucc ≤ a j.succ := ha.monotone (Fin.castSucc_lt_succ_iff.2 le_rfl).le
    have hv : a j.succ ≤ a (Fin.last K) := ha.monotone (Fin.le_last _)
    have hΔ := d.cellLoss_le_sq huv hv
    have hw : (a j.succ - a j.castSucc) ^ 2 ≤ h ^ 2 := pow_le_pow_left₀ (sub_nonneg.2 huv) (hh j) 2
    have hΔ' : d.cellLoss (a j.castSucc) (a j.succ)
        ≤ (d.r / 32 + d.tsq * exp (a (Fin.last K)) ^ 2) * h ^ 2 :=
      hΔ.trans (mul_le_mul_of_nonneg_left hw hC0)
    exact mul_le_mul_of_nonneg_right (exp_le_exp.2 (by linarith)) (d.massCell_nonneg a j)
  have hZ := d.ZU_eq a hA
  have h1 := d.corollary1 a hA ha
  rw [show d.ZU a - d.massLeft a - d.massRight a = ∑ j, d.massCell a j by linarith]
  linarith

end Data

end AcceptReject.IndepNormalGamma
