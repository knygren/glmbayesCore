module

public import TwoBlockGibbs.LogConcaveGroups.CoupledKernel
public import TwoBlockGibbs.LogConcaveGroups.Transport
public import Literature.Villani2009

/-!
# Theorem 3.1(1) for general `Aᵢ`

The Markovian coupling of Core 29's Theorem 3.1(1), for any design.

* **Block 1.** Given `(γ, γ̃)`, couple `β ~ block1 γ` and `β̃ ~ block1 γ̃`
  optimally for the separable cost `Σᵢ ‖βᵢ - β̃ᵢ‖²_{K_i^lo}`, measurably in
  `(γ, γ̃)` (E4). Its expected cost is at most
  `Σᵢ W_{2,K_i^lo}(fᵢ(·|γ), fᵢ(·|γ̃))² ≤ Σᵢ ‖Aᵢ(γ - γ̃)‖²_{(K_i^lo)⁻¹}
  = ‖γ - γ̃‖²_{M(C_min)}`: the product of optimal group couplings (E3) and
  Lemma A.4(ii) for each group (`optCost_block1_le`).
* **Block 2.** Common noise: `γ' - γ̃' = P₀⁻¹ Σᵢ Aᵢᵀ(βᵢ - β̃ᵢ)`, and
  `‖γ' - γ̃'‖²_{P₀} ≤ ρ_hi Σᵢ ‖βᵢ - β̃ᵢ‖²_{K_i^lo}` pathwise
  (`general_contraction`: Cauchy–Schwarz in each `K_i^lo` and
  `M(C_min) ⪯ ρ_hi P₀`).

Together (`theorem3_1_1`): `E‖γ' - γ̃'‖²_{P₀} ≤ ρ_hi² ‖γ - γ̃‖²_{P₀}`, the
mean-square form of Theorem 3.1(1).

Uses E1, E2, E3, E4 as hypotheses.
-/

@[expose] public section

open Matrix MeasureTheory ProbabilityTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

section General

variable {ι : Type*} [Fintype ι]

theorem continuous_costK (K : Matrix ι ι ℝ) :
    Continuous fun z : (ι → ℝ) × (ι → ℝ) => costK K z.1 z.2 := by
  show Continuous fun z : (ι → ℝ) × (ι → ℝ) =>
    ENNReal.ofReal ((z.1 - z.2) ⬝ᵥ (K *ᵥ (z.1 - z.2)))
  exact ENNReal.continuous_ofReal.comp ((continuous_fst.sub continuous_snd).dotProduct
    (continuous_const.matrix_mulVec (continuous_fst.sub continuous_snd)))

/-- **Cauchy–Schwarz in the `K`-norm**, as `2aᵀd ≤ t⁻¹‖a‖²_{K⁻¹} + t‖d‖²_K`. -/
theorem two_dot_le [DecidableEq ι] {K : Matrix ι ι ℝ} (hK : K.PosDef) {t : ℝ} (ht : 0 < t)
    (a d : ι → ℝ) :
    2 * (a ⬝ᵥ d) ≤ t⁻¹ * (a ⬝ᵥ (K⁻¹ *ᵥ a)) + t * (d ⬝ᵥ (K *ᵥ d)) := by
  have hsym : Kᵀ = K := by
    simpa [conjTranspose_eq_transpose_of_trivial] using hK.isHermitian.eq
  have hdet : IsUnit K.det := (Matrix.isUnit_iff_isUnit_det _).1 hK.isUnit
  have h0 : 0 ≤ (K⁻¹ *ᵥ a - t • d) ⬝ᵥ (K *ᵥ (K⁻¹ *ᵥ a - t • d)) := by
    simpa using hK.posSemidef.dotProduct_mulVec_nonneg (K⁻¹ *ᵥ a - t • d)
  have hKw : K *ᵥ (K⁻¹ *ᵥ a - t • d) = a - t • (K *ᵥ d) := by
    rw [mulVec_sub, mulVec_smul, mulVec_mulVec, mul_nonsing_inv _ hdet, one_mulVec]
  have hsd : (K⁻¹ *ᵥ a) ⬝ᵥ (K *ᵥ d) = a ⬝ᵥ d := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hsym, mulVec_mulVec, mul_nonsing_inv _ hdet,
      one_mulVec]
  have hc1 : (K⁻¹ *ᵥ a) ⬝ᵥ a = a ⬝ᵥ (K⁻¹ *ᵥ a) := dotProduct_comm _ _
  have hc2 : d ⬝ᵥ a = a ⬝ᵥ d := dotProduct_comm _ _
  rw [hKw] at h0
  simp only [sub_dotProduct, dotProduct_sub, smul_dotProduct, dotProduct_smul, smul_eq_mul,
    hsd, hc1, hc2] at h0
  have key := mul_nonneg (inv_nonneg.2 ht.le) h0
  have hu : t⁻¹ * t = 1 := inv_mul_cancel₀ ht.ne'
  have e : t⁻¹ * (a ⬝ᵥ (K⁻¹ *ᵥ a) - t * (a ⬝ᵥ d) - (t * (a ⬝ᵥ d) - t * (t * (d ⬝ᵥ (K *ᵥ d)))))
      = t⁻¹ * (a ⬝ᵥ (K⁻¹ *ᵥ a)) - 2 * (a ⬝ᵥ d) + t * (d ⬝ᵥ (K *ᵥ d)) := by
    linear_combination (-2 * (a ⬝ᵥ d) + t * (d ⬝ᵥ (K *ᵥ d))) * hu
  linarith

/-- **Product of couplings.** Couplings `πₖ` of `μₖ, νₖ` give a coupling of
`Πμₖ, Πνₖ` whose separable cost is `Σₖ ∫cₖ dπₖ`. -/
theorem optCost_pi_le {κ α : Type*} [Fintype κ] [MeasurableSpace α]
    {c : κ → α → α → ℝ≥0∞} (hc : ∀ k, Measurable fun z : α × α => c k z.1 z.2)
    {μ ν : κ → Measure α} {π : κ → Measure (α × α)} (hπ : ∀ k, IsCoupling (π k) (μ k) (ν k))
    [∀ k, IsProbabilityMeasure (μ k)] :
    optCost (fun β β' => ∑ k, c k (β k) (β' k)) (Measure.pi μ) (Measure.pi ν)
      ≤ ∑ k, ∫⁻ z, c k z.1 z.2 ∂π k := by
  have hprob : ∀ k, IsProbabilityMeasure (π k) := fun k => ⟨by
    have h := congrArg (fun m : Measure α => m univ) (hπ k).1
    simp only [Measure.map_apply measurable_fst MeasurableSet.univ, preimage_univ] at h
    rw [h]
    exact measure_univ⟩
  have hsf1 : ∀ k, SigmaFinite ((π k).map Prod.fst) := fun k => by
    rw [(hπ k).1]
    infer_instance
  have hsf2 : ∀ k, SigmaFinite ((π k).map Prod.snd) := fun k => by
    have := hprob k
    infer_instance
  have hT1 : Measurable fun z : κ → α × α => fun k => (z k).1 :=
    Measurable.of_eval fun k => (measurable_pi_apply k).fst
  have hT2 : Measurable fun z : κ → α × α => fun k => (z k).2 :=
    Measurable.of_eval fun k => (measurable_pi_apply k).snd
  have hT := hT1.prodMk hT2
  refine (optCost_le (π := (Measure.pi π).map fun z => (fun k => (z k).1, fun k => (z k).2))
    ⟨?_, ?_⟩).trans (le_of_eq ?_)
  · rw [Measure.map_map measurable_fst hT]
    have h := Measure.pi_map_pi (μ := π) (f := fun _ => Prod.fst)
      (fun _ => measurable_fst.aemeasurable)
    refine h.trans ?_
    congr 1
    funext k
    exact (hπ k).1
  · rw [Measure.map_map measurable_snd hT]
    have h := Measure.pi_map_pi (μ := π) (f := fun _ => Prod.snd)
      (fun _ => measurable_snd.aemeasurable)
    refine h.trans ?_
    congr 1
    funext k
    exact (hπ k).2
  · have hk : ∀ k, Measurable fun z : (κ → α) × (κ → α) => c k (z.1 k) (z.2 k) := fun k => by
      have h1 : Measurable fun z : (κ → α) × (κ → α) => z.1 k :=
        (measurable_pi_apply k).comp measurable_fst
      have h2 : Measurable fun z : (κ → α) × (κ → α) => z.2 k :=
        (measurable_pi_apply k).comp measurable_snd
      have h := (hc k).comp (h1.prodMk h2)
      exact h
    have hk' : ∀ k, Measurable fun a : κ → α × α => c k (a k).1 (a k).2 := fun k => by
      have h : Measurable fun a : κ → α × α => a k := measurable_pi_apply k
      exact (hc k).comp h
    rw [lintegral_map (Finset.measurable_sum _ fun k _ => hk k) hT]
    show ∫⁻ a, ∑ k, c k (a k).1 (a k).2 ∂Measure.pi π = _
    rw [lintegral_finsetSum _ fun k _ => hk' k]
    refine Finset.sum_congr rfl fun k _ => ?_
    exact (measurePreserving_eval π k).lintegral_comp (hc k)

end General

namespace Model

variable {J p q : ℕ} (M : Model J p q)

/-! ### The deterministic step -/

lemma quad_Mmat (C : Fin J → Matrix (Fin q) (Fin q) ℝ) (z : Fin p → ℝ) :
    z ⬝ᵥ (M.Mmat C *ᵥ z)
      = ∑ i, (M.A i *ᵥ z) ⬝ᵥ ((C i + (M.Psi i)⁻¹)⁻¹ *ᵥ (M.A i *ᵥ z)) := by
  rw [Mmat, sum_mulVec, dotProduct_sum]
  exact Finset.sum_congr rfl fun i _ => (StatFoundations.quad_rect _ _ _).symm

/-- `zᵀM(C)z ≤ ρ^G(C) zᵀP₀z`: the infimum defining `ρ^G(C)` is a bound. -/
theorem quad_Mmat_le {C : Fin J → Matrix (Fin q) (Fin q) ℝ} (hC : ∀ i, (C i).PosSemidef)
    (z : Fin p → ℝ) : z ⬝ᵥ (M.Mmat C *ᵥ z) ≤ M.rhoG C * (z ⬝ᵥ (M.P0 *ᵥ z)) := by
  have hMP : ∀ ρ : ℝ, (ρ • M.P0 - M.Mmat C).PosSemidef →
      z ⬝ᵥ (M.Mmat C *ᵥ z) ≤ ρ * (z ⬝ᵥ (M.P0 *ᵥ z)) := by
    intro ρ hρ
    have h := hρ.dotProduct_mulVec_nonneg z
    simp only [star_trivial, sub_mulVec, smul_mulVec, dotProduct_sub, dotProduct_smul,
      smul_eq_mul] at h
    linarith
  have hX0 : 0 ≤ z ⬝ᵥ (M.P0 *ᵥ z) := by
    simpa using M.P0_posSemidef.dotProduct_mulVec_nonneg z
  rcases hX0.eq_or_lt with hX | hX
  · have h := hMP 1 (M.one_mem hC)
    rw [← hX] at h ⊢
    simpa using h
  · have h : z ⬝ᵥ (M.Mmat C *ᵥ z) / (z ⬝ᵥ (M.P0 *ᵥ z)) ≤ M.rhoG C := by
      unfold rhoG
      exact le_csInf ⟨1, zero_le_one, M.one_mem hC⟩ fun ρ hρ =>
        (div_le_iff₀ hX).2 (hMP ρ hρ.2)
    rwa [div_le_iff₀ hX] at h

/-- **The block-2 contraction, general `Aᵢ`.** If `P₀y = Σᵢ Aᵢᵀdᵢ` then
`‖y‖²_{P₀} ≤ ρ_hi Σᵢ ‖dᵢ‖²_{K_i^lo}`. -/
theorem general_contraction {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin)
    {y : Fin p → ℝ} {d : Fin J → Fin q → ℝ} (hPy : M.P0 *ᵥ y = ∑ i, (M.A i)ᵀ *ᵥ d i) :
    y ⬝ᵥ (M.P0 *ᵥ y) ≤ M.rhoHi Cmin * ∑ i, d i ⬝ᵥ (M.Klo Cmin i *ᵥ d i) := by
  have hC : ∀ i, (Cmin i).PosSemidef := fun i => (hLB i).1
  have hQ : y ⬝ᵥ (M.P0 *ᵥ y) = ∑ i, (M.A i *ᵥ y) ⬝ᵥ d i := by
    rw [hPy, dotProduct_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [dotProduct_mulVec, vecMul_transpose]
  have hm : y ⬝ᵥ (M.Mmat Cmin *ᵥ y)
      = ∑ i, (M.A i *ᵥ y) ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ (M.A i *ᵥ y)) := M.quad_Mmat Cmin y
  have hMle := M.quad_Mmat_le hC y
  have hQ0 : 0 ≤ y ⬝ᵥ (M.P0 *ᵥ y) := by
    simpa using M.P0_posSemidef.dotProduct_mulVec_nonneg y
  have hS0 : 0 ≤ ∑ i, d i ⬝ᵥ (M.Klo Cmin i *ᵥ d i) := Finset.sum_nonneg fun i _ => by
    simpa using (M.Klo_posDef hLB i).posSemidef.dotProduct_mulVec_nonneg (d i)
  have hρ0 : 0 ≤ M.rhoHi Cmin := M.rhoG_nonneg Cmin
  have key : ∀ ε : ℝ, 0 < ε →
      y ⬝ᵥ (M.P0 *ᵥ y) ≤ (M.rhoHi Cmin + ε) * ∑ i, d i ⬝ᵥ (M.Klo Cmin i *ᵥ d i) := by
    intro ε hε
    have ht : 0 < M.rhoHi Cmin + ε := by linarith
    have h2 : 2 * (y ⬝ᵥ (M.P0 *ᵥ y))
        ≤ (M.rhoHi Cmin + ε)⁻¹ * (y ⬝ᵥ (M.Mmat Cmin *ᵥ y))
          + (M.rhoHi Cmin + ε) * ∑ i, d i ⬝ᵥ (M.Klo Cmin i *ᵥ d i) := by
      rw [hQ, hm, Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
      exact Finset.sum_le_sum fun i _ => two_dot_le (M.Klo_posDef hLB i) ht _ _
    have h3 : (M.rhoHi Cmin + ε)⁻¹ * (y ⬝ᵥ (M.Mmat Cmin *ᵥ y)) ≤ y ⬝ᵥ (M.P0 *ᵥ y) := by
      rw [inv_mul_le_iff₀ ht]
      refine hMle.trans (mul_le_mul_of_nonneg_right ?_ hQ0)
      unfold rhoHi
      linarith
    linarith
  rcases hS0.eq_or_lt with h | h
  · have h1 := key 1 one_pos
    rw [← h] at h1 ⊢
    simpa using h1
  · refine le_of_forall_pos_le_add fun δ hδ => ?_
    have h1 := key (δ / ∑ i, d i ⬝ᵥ (M.Klo Cmin i *ᵥ d i)) (div_pos hδ h)
    rwa [add_mul, div_mul_cancel₀ δ h.ne'] at h1

/-! ### Block 1: tilts and optimal couplings -/

/-- The block-1 density through the tilt: `e^{ℓᵢ}φ(·; Hᵢγ, Ψᵢ) = c(γ) e^{-Vᵢ,θ}`, `θ = Aᵢγ`. -/
theorem condDensU_eq_tilt (i : Fin J) (γ : Fin p → ℝ) (b : Fin q → ℝ) :
    M.condDensU i γ b
      = ENNReal.ofReal (Real.exp (-(1 / 2) * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))))
        * ENNReal.ofReal (Real.exp (-tiltPot (M.Vpot i) (M.A i *ᵥ γ) b)) := by
  have e : -tiltPot (M.Vpot i) (M.A i *ᵥ γ) b = (M.A i *ᵥ γ) ⬝ᵥ b - M.Vpot i b := by
    unfold tiltPot
    ring
  rw [e]
  exact M.lemma_A5 i γ b

theorem condNorm_eq_tilt (hLC : M.LC) (i : Fin J) (γ : Fin p → ℝ) :
    M.condNorm i γ
      = ENNReal.ofReal (Real.exp (-(1 / 2) * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))))
        * gibbsNorm (tiltPot (M.Vpot i) (M.A i *ᵥ γ)) := by
  have hm := measurable_exp_neg (measurable_tiltPot (M.Vpot_strongConvex_Psi hLC i) (M.A i *ᵥ γ))
  have h := lintegral_const_mul (μ := volume)
    (ENNReal.ofReal (Real.exp (-(1 / 2) * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))))) hm
  unfold condNorm gibbsNorm
  rw [← h]
  exact lintegral_congr fun b => M.condDensU_eq_tilt i γ b

theorem condDens_eq_gibbsDens (hLC : M.LC) (i : Fin J) (γ : Fin p → ℝ) :
    (fun b => M.condDensU i γ b / M.condNorm i γ)
      = gibbsDens (tiltPot (M.Vpot i) (M.A i *ᵥ γ)) := by
  funext b
  rw [M.condDensU_eq_tilt i γ b, M.condNorm_eq_tilt hLC i γ, gibbsDens]
  exact ENNReal.mul_div_mul_left _ _ (ENNReal.ofReal_pos.2 (Real.exp_pos _)).ne'
    ENNReal.ofReal_ne_top

/-- **Lemma A.5 as a Gibbs law**: `fᵢ(· | γ) = μ_θ` for `Vᵢ` with `θ = Aᵢγ`. -/
theorem condLaw_eq_gibbs (hLC : M.LC) (i : Fin J) (γ : Fin p → ℝ) :
    M.condLaw i γ = gibbs (tiltPot (M.Vpot i) (M.A i *ᵥ γ)) := by
  have h := congrArg (fun f : (Fin q → ℝ) → ℝ≥0∞ => volume.withDensity f)
    (M.condDens_eq_gibbsDens hLC i γ)
  exact h

/-- **Lemma A.4(ii) for one group**:
`W_{2,K_i^lo}(fᵢ(·|γ), fᵢ(·|γ̃))² ≤ ‖Aᵢ(γ - γ̃)‖²_{(K_i^lo)⁻¹}`. -/
theorem optCost_condLaw_le (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hLC : M.LC)
    {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin) (i : Fin J) (x y : Fin p → ℝ) :
    optCost (costK (M.Klo Cmin i)) (M.condLaw i x) (M.condLaw i y)
      ≤ ENNReal.ofReal ((M.A i *ᵥ (x - y)) ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ (M.A i *ᵥ (x - y)))) := by
  rw [M.condLaw_eq_gibbs hLC i x, M.condLaw_eq_gibbs hLC i y, mulVec_sub]
  exact lemma_A4_ii hE1 hE2 (M.Klo_posDef hLB i) (M.Vpot_strongConvex hLC hLB i) _ _

/-- The separable cost `Σᵢ ‖βᵢ - β̃ᵢ‖²_{K_i^lo}`. -/
noncomputable def sepCost (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ)
    (β β' : Fin J → Fin q → ℝ) : ℝ≥0∞ :=
  ∑ i, costK (M.Klo Cmin i) (β i) (β' i)

theorem continuous_sepCost (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) :
    Continuous fun z : (Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ) => M.sepCost Cmin z.1 z.2 :=
  continuous_finsetSum _ fun i _ => by
    have h1 : Continuous fun z : (Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ) => z.1 i :=
      (continuous_apply i).comp continuous_fst
    have h2 : Continuous fun z : (Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ) => z.2 i :=
      (continuous_apply i).comp continuous_snd
    have h := (continuous_costK (M.Klo Cmin i)).comp (h1.prodMk h2)
    exact h

/-- **Block 1's optimal cost**: `W_{sep}(block1 γ, block1 γ̃) ≤ ‖γ - γ̃‖²_{M(C_min)}`. -/
theorem optCost_block1_le (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin)
    (x y : Fin p → ℝ) :
    optCost (M.sepCost Cmin) (M.block1 x) (M.block1 y)
      ≤ ENNReal.ofReal ((x - y) ⬝ᵥ (M.Mmat Cmin *ᵥ (x - y))) := by
  have hprob : ∀ i γ, IsProbabilityMeasure (M.condLaw i γ) := M.condLaw_isProb hLC hLB
  choose π hπ hopt using fun i => hE3 (Fin q → ℝ) (costK (M.Klo Cmin i))
    (continuous_costK _).lowerSemicontinuous (M.condLaw i x) (M.condLaw i y)
  rw [M.block1_eq_pi hLC hLB x, M.block1_eq_pi hLC hLB y]
  refine (optCost_pi_le (c := fun i => costK (M.Klo Cmin i))
    (fun i => (continuous_costK _).measurable) hπ).trans ?_
  have hq0 : ∀ i, 0 ≤ (M.A i *ᵥ (x - y)) ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ (M.A i *ᵥ (x - y))) :=
    fun i => by simpa using
      (M.Klo_posDef hLB i).inv.posSemidef.dotProduct_mulVec_nonneg (M.A i *ᵥ (x - y))
  have hqm : (x - y) ⬝ᵥ (M.Mmat Cmin *ᵥ (x - y))
      = ∑ i, (M.A i *ᵥ (x - y)) ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ (M.A i *ᵥ (x - y))) :=
    M.quad_Mmat Cmin (x - y)
  rw [hqm, ENNReal.ofReal_sum_of_nonneg fun i _ => hq0 i]
  refine Finset.sum_le_sum fun i _ => ?_
  rw [hopt i]
  exact M.optCost_condLaw_le hE1 hE2 hLC hLB i x y

/-! ### The block-1 coupling -/

/-- **The block-1 coupling.** A Markov kernel `η` from pairs `(γ, γ̃)` to pairs
`(β, β̃)` with marginals `block1 γ` and `block1 γ̃` under which
`E‖mean₂β - mean₂β̃‖²_{P₀} ≤ ρ_hi²‖γ - γ̃‖²_{P₀}`: an optimal coupling for the
separable cost, chosen measurably (E4), with `optCost_block1_le` and
`general_contraction`. -/
theorem exists_block1_coupling (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC)
    {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) :
    ∃ η : Kernel ((Fin p → ℝ) × (Fin p → ℝ)) ((Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ)),
      IsMarkovKernel η ∧ (∀ x y, (η (x, y)).map Prod.fst = M.block1 x) ∧
      (∀ x y, (η (x, y)).map Prod.snd = M.block1 y) ∧
      ∀ x y, ∫⁻ w, ENNReal.ofReal ((M.mean2 w.1 - M.mean2 w.2)
          ⬝ᵥ (M.P0 *ᵥ (M.mean2 w.1 - M.mean2 w.2))) ∂η (x, y)
        ≤ ENNReal.ofReal (M.rhoHi Cmin ^ 2 * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y)))) := by
  have hprob : ∀ i γ, IsProbabilityMeasure (M.condLaw i γ) := M.condLaw_isProb hLC hLB
  have hB : IsMarkovKernel M.block1 := ⟨fun γ => by
    rw [M.block1_eq_pi hLC hLB γ]
    infer_instance⟩
  obtain ⟨η, hη⟩ := hE4 (Fin J → Fin q → ℝ) (M.sepCost Cmin) (M.continuous_sepCost Cmin)
    (fun _ _ => ENNReal.sum_ne_top.2 fun _ _ => ENNReal.ofReal_ne_top)
    ((Fin p → ℝ) × (Fin p → ℝ)) (M.block1.comap Prod.fst measurable_fst)
    (M.block1.comap Prod.snd measurable_snd)
  have hfst : ∀ x y, (η (x, y)).map Prod.fst = M.block1 x := fun x y => by
    rw [(hη (x, y)).1.1, Kernel.comap_apply]
  have hsnd : ∀ x y, (η (x, y)).map Prod.snd = M.block1 y := fun x y => by
    rw [(hη (x, y)).1.2, Kernel.comap_apply]
  have hη1 : IsMarkovKernel η := ⟨fun ω => ⟨by
    have h := congrArg (fun m : Measure _ => m univ) (hfst ω.1 ω.2)
    simp only [Measure.map_apply measurable_fst MeasurableSet.univ, preimage_univ] at h
    rw [h]
    exact measure_univ⟩⟩
  refine ⟨η, hη1, hfst, hsnd, fun x y => ?_⟩
  have hdet : IsUnit M.P0.det := (Matrix.isUnit_iff_isUnit_det _).1 hP0.isUnit
  have hq : Continuous fun z : (Fin p → ℝ) × (Fin p → ℝ) =>
      (z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2)) :=
    (continuous_fst.sub continuous_snd).dotProduct
      (continuous_const.matrix_mulVec (continuous_fst.sub continuous_snd))
  have hφ : Measurable fun w : (Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ) =>
      ENNReal.ofReal ((M.mean2 w.1 - M.mean2 w.2) ⬝ᵥ (M.P0 *ᵥ (M.mean2 w.1 - M.mean2 w.2))) := by
    have h := ENNReal.measurable_ofReal.comp (hq.measurable.comp
      ((M.measurable_mean2.comp measurable_fst).prodMk (M.measurable_mean2.comp measurable_snd)))
    exact h
  have hsep : Measurable fun w : (Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ) =>
      M.sepCost Cmin w.1 w.2 := (M.continuous_sepCost Cmin).measurable
  have hpath : ∀ w : (Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ),
      ENNReal.ofReal ((M.mean2 w.1 - M.mean2 w.2) ⬝ᵥ (M.P0 *ᵥ (M.mean2 w.1 - M.mean2 w.2)))
        ≤ ENNReal.ofReal (M.rhoHi Cmin) * M.sepCost Cmin w.1 w.2 := by
    intro w
    have hPy : M.P0 *ᵥ (M.mean2 w.1 - M.mean2 w.2) = ∑ i, (M.A i)ᵀ *ᵥ (w.1 i - w.2 i) := by
      rw [mean2, mean2, ← mulVec_sub, mulVec_mulVec, mul_nonsing_inv _ hdet, one_mulVec,
        add_sub_add_left_eq_sub, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun i _ => (mulVec_sub _ _ _).symm
    have hc := M.general_contraction hLB hPy
    have hd0 : ∀ i, 0 ≤ (w.1 i - w.2 i) ⬝ᵥ (M.Klo Cmin i *ᵥ (w.1 i - w.2 i)) := fun i => by
      simpa using (M.Klo_posDef hLB i).posSemidef.dotProduct_mulVec_nonneg (w.1 i - w.2 i)
    calc ENNReal.ofReal ((M.mean2 w.1 - M.mean2 w.2) ⬝ᵥ (M.P0 *ᵥ (M.mean2 w.1 - M.mean2 w.2)))
        ≤ ENNReal.ofReal (M.rhoHi Cmin
            * ∑ i, (w.1 i - w.2 i) ⬝ᵥ (M.Klo Cmin i *ᵥ (w.1 i - w.2 i))) :=
          ENNReal.ofReal_le_ofReal hc
      _ = ENNReal.ofReal (M.rhoHi Cmin) * M.sepCost Cmin w.1 w.2 := by
          have hρ : 0 ≤ M.rhoHi Cmin := M.rhoG_nonneg Cmin
          rw [ENNReal.ofReal_mul hρ, ENNReal.ofReal_sum_of_nonneg
            fun i _ => hd0 i]
          rfl
  have hX0 : 0 ≤ (x - y) ⬝ᵥ (M.P0 *ᵥ (x - y)) := by
    simpa using M.P0_posSemidef.dotProduct_mulVec_nonneg (x - y)
  have hρ0 : 0 ≤ M.rhoHi Cmin := M.rhoG_nonneg Cmin
  calc ∫⁻ w, ENNReal.ofReal ((M.mean2 w.1 - M.mean2 w.2)
          ⬝ᵥ (M.P0 *ᵥ (M.mean2 w.1 - M.mean2 w.2))) ∂η (x, y)
      ≤ ∫⁻ w, ENNReal.ofReal (M.rhoHi Cmin) * M.sepCost Cmin w.1 w.2 ∂η (x, y) :=
        lintegral_mono hpath
    _ = ENNReal.ofReal (M.rhoHi Cmin) * optCost (M.sepCost Cmin) (M.block1 x) (M.block1 y) := by
        rw [lintegral_const_mul _ hsep, (hη (x, y)).2, Kernel.comap_apply, Kernel.comap_apply]
    _ ≤ ENNReal.ofReal (M.rhoHi Cmin) * ENNReal.ofReal ((x - y) ⬝ᵥ (M.Mmat Cmin *ᵥ (x - y))) := by
        gcongr
        exact M.optCost_block1_le hE1 hE2 hE3 hLC hLB x y
    _ ≤ ENNReal.ofReal (M.rhoHi Cmin)
          * ENNReal.ofReal (M.rhoHi Cmin * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y)))) := by
        gcongr
        exact M.quad_Mmat_le (fun i => (hLB i).1) (x - y)
    _ = ENNReal.ofReal (M.rhoHi Cmin ^ 2 * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y)))) := by
        rw [← ENNReal.ofReal_mul hρ0]
        congr 1
        ring

/-! ### The coupled kernel -/

/-- Common block-2 noise: `((β, β̃), Z) ↦ (mean₂β + Z, mean₂β̃ + Z)`. -/
noncomputable def pairMap (z : ((Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ)) × (Fin p → ℝ)) :
    (Fin p → ℝ) × (Fin p → ℝ) :=
  (M.mean2 z.1.1 + z.2, M.mean2 z.1.2 + z.2)

theorem measurable_pairMap : Measurable M.pairMap :=
  ((M.measurable_mean2.comp (measurable_fst.comp measurable_fst)).add measurable_snd).prodMk
    ((M.measurable_mean2.comp (measurable_snd.comp measurable_fst)).add measurable_snd)

/-- **The coupled γ-kernel** of a block-1 coupling `η`: couple block 1 by
`η`, then use common block-2 noise. -/
noncomputable def pairKernel
    (η : Kernel ((Fin p → ℝ) × (Fin p → ℝ)) ((Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ))) :
    Kernel ((Fin p → ℝ) × (Fin p → ℝ)) ((Fin p → ℝ) × (Fin p → ℝ)) :=
  (η ×ₖ Kernel.const _ M.noise2).map M.pairMap

variable (η : Kernel ((Fin p → ℝ) × (Fin p → ℝ)) ((Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ)))
  [IsMarkovKernel η]

theorem pairKernel_apply (ω : (Fin p → ℝ) × (Fin p → ℝ)) :
    M.pairKernel η ω = ((η ω).prod M.noise2).map M.pairMap := by
  rw [pairKernel, Kernel.map_apply _ M.measurable_pairMap, Kernel.prod_apply, Kernel.const_apply]

theorem isMarkovKernel_pairKernel : IsMarkovKernel (M.pairKernel η) :=
  ⟨fun ω => ⟨by
    rw [M.pairKernel_apply η, Measure.map_apply M.measurable_pairMap MeasurableSet.univ,
      preimage_univ]
    exact measure_univ⟩⟩

omit [IsMarkovKernel η] in
lemma map_prod_noise (ω : (Fin p → ℝ) × (Fin p → ℝ))
    {f : (Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ) → Fin J → Fin q → ℝ} (hf : Measurable f) :
    (((η ω).map f).prod M.noise2).map (fun z => M.mean2 z.1 + z.2)
      = ((η ω).prod M.noise2).map (fun z => M.mean2 (f z.1) + z.2) := by
  have hg : Measurable fun z : (Fin J → Fin q → ℝ) × (Fin p → ℝ) => M.mean2 z.1 + z.2 :=
    (M.measurable_mean2.comp measurable_fst).add measurable_snd
  have hpm := Measure.map_prod_map (η ω) M.noise2 hf measurable_id
  rw [Measure.map_id] at hpm
  rw [hpm, Measure.map_map hg (hf.prodMap measurable_id)]
  rfl

/-- If `η` couples `block1 γ` and `block1 γ̃`, the first marginal of the
coupled γ-kernel is `K(γ, ·)`. -/
theorem pairKernel_fst {x y : Fin p → ℝ} (h : (η (x, y)).map Prod.fst = M.block1 x) :
    (M.pairKernel η (x, y)).map Prod.fst = M.gammaKernel x := by
  rw [M.pairKernel_apply η, Measure.map_map measurable_fst M.measurable_pairMap,
    M.gammaKernel_apply x, ← h, M.map_prod_noise η _ measurable_fst]
  rfl

theorem pairKernel_snd {x y : Fin p → ℝ} (h : (η (x, y)).map Prod.snd = M.block1 y) :
    (M.pairKernel η (x, y)).map Prod.snd = M.gammaKernel y := by
  rw [M.pairKernel_apply η, Measure.map_map measurable_snd M.measurable_pairMap,
    M.gammaKernel_apply y, ← h, M.map_prod_noise η _ measurable_snd]
  rfl

/-- With common noise, `γ' - γ̃' = mean₂β - mean₂β̃`. -/
theorem lintegral_pairKernel (ω : (Fin p → ℝ) × (Fin p → ℝ)) :
    ∫⁻ z, ENNReal.ofReal ((z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2))) ∂M.pairKernel η ω
      = ∫⁻ w, ENNReal.ofReal ((M.mean2 w.1 - M.mean2 w.2)
          ⬝ᵥ (M.P0 *ᵥ (M.mean2 w.1 - M.mean2 w.2))) ∂η ω := by
  have hq : Continuous fun z : (Fin p → ℝ) × (Fin p → ℝ) =>
      (z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2)) :=
    (continuous_fst.sub continuous_snd).dotProduct
      (continuous_const.matrix_mulVec (continuous_fst.sub continuous_snd))
  have hqm : Measurable fun z : (Fin p → ℝ) × (Fin p → ℝ) =>
      ENNReal.ofReal ((z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2))) :=
    ENNReal.measurable_ofReal.comp hq.measurable
  have hφ : Measurable fun w : (Fin J → Fin q → ℝ) × (Fin J → Fin q → ℝ) =>
      ENNReal.ofReal ((M.mean2 w.1 - M.mean2 w.2) ⬝ᵥ (M.P0 *ᵥ (M.mean2 w.1 - M.mean2 w.2))) := by
    have h := ENNReal.measurable_ofReal.comp (hq.measurable.comp
      ((M.measurable_mean2.comp measurable_fst).prodMk (M.measurable_mean2.comp measurable_snd)))
    exact h
  rw [M.pairKernel_apply η, lintegral_map hqm M.measurable_pairMap]
  have e1 : ∫⁻ z, ENNReal.ofReal (((M.pairMap z).1 - (M.pairMap z).2)
        ⬝ᵥ (M.P0 *ᵥ ((M.pairMap z).1 - (M.pairMap z).2))) ∂(η ω).prod M.noise2
      = ∫⁻ z, ENNReal.ofReal ((M.mean2 z.1.1 - M.mean2 z.1.2)
          ⬝ᵥ (M.P0 *ᵥ (M.mean2 z.1.1 - M.mean2 z.1.2))) ∂(η ω).prod M.noise2 :=
    lintegral_congr fun z => by simp only [pairMap, add_sub_add_right_eq_sub]
  rw [e1, ← lintegral_map hφ measurable_fst, Measure.map_fst_prod, measure_univ, one_smul]

/-- **Core 29, Theorem 3.1(1)** (mean-square form, general `Aᵢ`). Under LC,
LB and `P₀ ≻ 0`, with E1–E4, there is a Markovian coupling of the γ-chain —
a kernel on pairs with marginals `K(γ, ·)` and `K(γ̃, ·)` — with
`E‖γ' - γ̃'‖²_{P₀} ≤ ρ_hi² ‖γ - γ̃‖²_{P₀}`. -/
theorem theorem3_1_1 (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC)
    {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) :
    ∃ K2 : Kernel ((Fin p → ℝ) × (Fin p → ℝ)) ((Fin p → ℝ) × (Fin p → ℝ)),
      (∀ x y, (K2 (x, y)).map Prod.fst = M.gammaKernel x) ∧
      (∀ x y, (K2 (x, y)).map Prod.snd = M.gammaKernel y) ∧
      ∀ x y, ∫⁻ z, ENNReal.ofReal ((z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2))) ∂K2 (x, y)
        ≤ ENNReal.ofReal (M.rhoHi Cmin ^ 2 * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y)))) := by
  obtain ⟨η, hη1, hfst, hsnd, hbd⟩ := M.exists_block1_coupling hE1 hE2 hE3 hE4 hLC hLB hP0
  exact ⟨M.pairKernel η, fun x y => M.pairKernel_fst η (hfst x y),
    fun x y => M.pairKernel_snd η (hsnd x y),
    fun x y => (M.lintegral_pairKernel η (x, y)).trans_le (hbd x y)⟩

end Model

end TwoBlockGibbs.LogConcaveGroups
