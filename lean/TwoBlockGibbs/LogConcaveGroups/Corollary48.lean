module

public import TwoBlockGibbs.LogConcaveGroups.PropositionF3

/-!
# Core 29, Corollaries 4.7 (general offsets) and 4.8

**Corollary 4.7 with general offsets** (`corollary4_7_offsets`). Under LC, LB,
`P₀ ≻ 0` and Condition R, with E1–E4: at any `γ̂`, with `β̂ᵢ` the mode of
`fᵢ(· | γ̂)` and any `bᵢ ≥ ‖δᵢ‖_{K_i^lo}` (`δᵢ = E[βᵢ | γ̂] - β̂ᵢ`),
`‖L(γ^{(k)}) - π_γ‖_TV ≤ 2Φ(½ρ_hi^k D) - 1` with `D` built from
`Ḡ = (‖r‖_{P₀⁻¹} + (ρ_hi Σᵢ bᵢ²)^{1/2})/√(1 - ρ_hi)`.
`bᵢ = √q` (Proposition F.2, step 2; `offset_le`) is always admissible, which
gives the earlier `corollary4_7`.

**Corollary 4.8** (`corollary4_8`). If in addition UB holds, then
`bᵢ = ϑᵢ√(cᵢq)` from Proposition F.3(a) is also admissible, where
`½(K_i^hi - K_i^lo) ⪯ ϑᵢ M̄ᵢ`, `M̄ᵢ ⪯ cᵢ K_i^lo`, `M̄ᵢ = ½(K_i^lo + K_i^hi)`;
so each `bᵢ` may be the smaller of the two (`offset_min`). The bound in
`K_i^lo`-norm follows from the bound in `M̄ᵢ`-norm because `K_i^lo ⪯ M̄ᵢ`.

Both branches of `ḡ` are formalized (`corollary4_7_min`), and the sharper
conversion `ϑᵢ√(cᵢq/c_{i,min})` of F.3(a) (`corollary4_8_sharp`). The third choice of Core 29,
`bᵢ = Lᵢq/2` from Proposition F.3(b), needs Assumption TD (three continuous
derivatives) and is not formalized.
-/

@[expose] public section

open Matrix MeasureTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

namespace Model

variable {J p q : ℕ} (M : Model J p q) {Cmin Cmax : Fin J → Matrix (Fin q) (Fin q) ℝ}

/-! ### Corollary 4.7 with general offsets -/

/-- `Ḡ(b) = (‖r‖_{P₀⁻¹} + √(ρ_hi Σᵢ bᵢ²))/√(1 - ρ_hi)`. -/
noncomputable def GbarOff (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) (γh : Fin p → ℝ)
    (βh : Fin J → Fin q → ℝ) (b : Fin J → ℝ) : ℝ :=
  (√(M.residual γh βh ⬝ᵥ (M.P0⁻¹ *ᵥ M.residual γh βh)) + √(M.rhoHi Cmin * ∑ i, b i ^ 2))
    / √(1 - M.rhoHi Cmin)

theorem Gcert_le_GbarOff (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin)
    {γh : Fin p → ℝ} {βh : Fin J → Fin q → ℝ} {b : Fin J → ℝ}
    (hb : ∀ i, (M.condMean i γh - βh i) ⬝ᵥ (M.Klo Cmin i *ᵥ (M.condMean i γh - βh i))
      ≤ b i ^ 2) :
    M.Gcert Cmin γh ≤ M.GbarOff Cmin γh βh b := by
  have hR' : M.rhoHi Cmin < 1 := hR
  have hρ1 : 0 < 1 - M.rhoHi Cmin := by linarith
  rw [Gcert, GbarOff, Real.sqrt_div' _ hρ1.le]
  refine div_le_div_of_nonneg_right ?_ (Real.sqrt_nonneg _)
  have h := sqrt_quad_sub_le hP0.inv (M.residual γh βh)
    (-(∑ i, (M.A i)ᵀ *ᵥ (M.condMean i γh - βh i)))
  rw [sub_neg_eq_add, mulVec_neg, neg_dotProduct, dotProduct_neg, neg_neg,
    ← M.gradLogPi_eq_residual γh βh] at h
  refine h.trans (add_le_add le_rfl (Real.sqrt_le_sqrt ?_))
  exact (M.quad_sum_le hLB hP0 _).trans
    (mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun i _ => hb i) (M.rhoG_nonneg Cmin))

/-- **Core 29, Corollary 4.7, with any admissible offsets `bᵢ`.** -/
theorem corollary4_7_offsets (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) {γh : Fin p → ℝ} {βh : Fin J → Fin q → ℝ}
    {b : Fin J → ℝ}
    (hb : ∀ i, (M.condMean i γh - βh i) ⬝ᵥ (M.Klo Cmin i *ᵥ (M.condMean i γh - βh i))
      ≤ b i ^ 2)
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γh) k) M.piGamma
      ≤ tvShape (M.rhoHi Cmin ^ k * (tfun p (M.GbarOff Cmin γh βh b) / √(1 - M.rhoHi Cmin))) := by
  refine (M.corollary4_6 hE1 hE2 hE3 hE4 hLC hLB hP0 hR γh hk).trans (tvShape_mono ?_)
  refine mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right ?_ (Real.sqrt_nonneg _))
    (pow_nonneg (M.rhoG_nonneg Cmin) k)
  exact tfun_mono (Real.sqrt_nonneg _) (M.Gcert_le_GbarOff hLB hP0 hR hb)

/-! ### The offsets of Proposition F.3(a) -/

theorem condMean_eq_integral (hLC : M.LC) (i : Fin J) (γ : Fin p → ℝ) :
    M.condMean i γ = ∫ x, x ∂gibbs (tiltPot (M.Vpot i) (M.A i *ᵥ γ)) := by
  have hid : Integrable (fun x : Fin q → ℝ => x) (gibbs (tiltPot (M.Vpot i) (M.A i *ᵥ γ))) :=
    integrable_pi_iff.2 fun k => (integrable_dot (M.Psi_posDef i).inv
      (M.Vpot_strongConvex_Psi hLC i) (M.A i *ᵥ γ) (Pi.single k 1)).congr
      (ae_of_all _ fun x => by simp only [single_dotProduct, one_mul])
  funext k
  show ∫ b, b k ∂M.condLaw i γ = _
  rw [M.condLaw_eq_gibbs hLC i γ]
  exact (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin q => ℝ) k).integral_comp_comm hid

/-- Under UB, `½xᵀK_i^hi x - (Vᵢ(x) - θᵀx)` is convex. -/
theorem tilt_ceiling (hUB : M.UB Cmin Cmax) (i : Fin J) (θ : Fin q → ℝ) :
    ConvexOn ℝ univ fun x => 1 / 2 * (x ⬝ᵥ (M.Khi Cmax i *ᵥ x)) - tiltPot (M.Vpot i) θ x := by
  have hlin : ConvexOn ℝ univ fun x : Fin q → ℝ => θ ⬝ᵥ x :=
    ⟨convex_univ, fun x _ y _ a b _ _ _ => by simp [dotProduct_add, dotProduct_smul]⟩
  refine ((M.Vpot_ceiling hUB i).neg.add hlin).congr fun x _ => ?_
  simp only [Pi.add_apply, Pi.neg_apply, tiltPot]
  ring

/-- **Proposition F.3(a) for group `i`**, in the `K_i^lo`-norm. -/
theorem offset_F3a (hLC : M.LC) (hLB : M.LB Cmin) (hUB : M.UB Cmin Cmax) (i : Fin J)
    (γ : Fin p → ℝ) {bh : Fin q → ℝ}
    (hmode : ∀ b, tiltPot (M.Vpot i) (M.A i *ᵥ γ) bh ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γ) b)
    {ϑ c : ℝ} (hϑ0 : 0 ≤ ϑ) (hc0 : 0 ≤ c)
    (hϑ : ∀ d, d ⬝ᵥ ((M.Khi Cmax i - M.Klo Cmin i) *ᵥ d)
      ≤ ϑ * (d ⬝ᵥ ((M.Klo Cmin i + M.Khi Cmax i) *ᵥ d)))
    (hc : ∀ d, d ⬝ᵥ ((M.Klo Cmin i + M.Khi Cmax i) *ᵥ d) ≤ 2 * c * (d ⬝ᵥ (M.Klo Cmin i *ᵥ d))) :
    (M.condMean i γ - bh) ⬝ᵥ (M.Klo Cmin i *ᵥ (M.condMean i γ - bh)) ≤ (ϑ * √(c * q)) ^ 2 := by
  have h := propositionF3a (M.Klo_posDef hLB i) (M.Khi_posDef hUB i) (M.Vpot_strongConvex hLC hLB i)
    (M.A i *ᵥ γ) (M.tilt_ceiling hUB i _) hϑ0 hc0 hϑ hc hmode
  rw [← M.condMean_eq_integral hLC i γ, Fintype.card_fin] at h
  set δ := M.condMean i γ - bh
  have hKK : 0 ≤ δ ⬝ᵥ ((M.Khi Cmax i - M.Klo Cmin i) *ᵥ δ) := by
    have e : M.Khi Cmax i - M.Klo Cmin i = Cmax i - Cmin i := by
      simp only [Khi, Klo]; abel
    rw [e]
    simpa using (hUB i).2.dotProduct_mulVec_nonneg δ
  simp only [smul_mulVec, add_mulVec, sub_mulVec, dotProduct_smul, dotProduct_add,
    dotProduct_sub, smul_eq_mul] at h hKK
  rw [mul_pow, Real.sq_sqrt (mul_nonneg hc0 (Nat.cast_nonneg q))]
  linarith

/-- Two admissible offsets give their minimum. -/
theorem offset_min {x a b : ℝ} (h1 : x ≤ a ^ 2) (h2 : x ≤ b ^ 2) :
    x ≤ min a b ^ 2 := by
  rcases le_total a b with h | h
  · rw [min_eq_left h]; exact h1
  · rw [min_eq_right h]; exact h2

/-- **Core 29, Corollary 4.8.** Under the hypotheses of Corollary 4.7, if in
addition UB holds, each offset may be taken as `bᵢ = min(√q, ϑᵢ√(cᵢq))`. -/
theorem corollary4_8 (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) {γh : Fin p → ℝ} {βh : Fin J → Fin q → ℝ}
    (hmode : ∀ i b, tiltPot (M.Vpot i) (M.A i *ᵥ γh) (βh i) ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γh) b)
    (hUB : M.UB Cmin Cmax) {ϑ c : Fin J → ℝ} (hϑ0 : ∀ i, 0 ≤ ϑ i) (hc0 : ∀ i, 0 ≤ c i)
    (hϑ : ∀ i d, d ⬝ᵥ ((M.Khi Cmax i - M.Klo Cmin i) *ᵥ d)
      ≤ ϑ i * (d ⬝ᵥ ((M.Klo Cmin i + M.Khi Cmax i) *ᵥ d)))
    (hc : ∀ i d, d ⬝ᵥ ((M.Klo Cmin i + M.Khi Cmax i) *ᵥ d)
      ≤ 2 * c i * (d ⬝ᵥ (M.Klo Cmin i *ᵥ d)))
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γh) k) M.piGamma
      ≤ tvShape (M.rhoHi Cmin ^ k * (tfun p (M.GbarOff Cmin γh βh
          (fun i => min (√(q : ℝ)) (ϑ i * √(c i * q)))) / √(1 - M.rhoHi Cmin))) := by
  refine M.corollary4_7_offsets hE1 hE2 hE3 hE4 hLC hLB hP0 hR (fun i => ?_) hk
  refine offset_min ?_ (M.offset_F3a hLC hLB hUB i γh (hmode i) (hϑ0 i) (hc0 i) (hϑ i) (hc i))
  rw [Real.sq_sqrt (Nat.cast_nonneg q)]
  exact M.offset_le hLC hLB i γh (hmode i)

/-! ### The sharper conversion of F.3(a) and the spectral-norm branch of `ḡ` -/

/-- **Proposition F.3(a) for group `i`, with the sharper conversion** used by
the sampler: if also `c_{i,min} K_i^lo ⪯ M̄ᵢ` with `c_{i,min} > 0`, then
`‖δᵢ‖_{K_i^lo} ≤ ϑᵢ√(cᵢq/c_{i,min})`. (`c_{i,min} = 1` is always valid, since
`K_i^lo ⪯ M̄ᵢ`, and recovers `offset_F3a`.) -/
theorem offset_F3a_sharp (hLC : M.LC) (hLB : M.LB Cmin) (hUB : M.UB Cmin Cmax) (i : Fin J)
    (γ : Fin p → ℝ) {bh : Fin q → ℝ}
    (hmode : ∀ b, tiltPot (M.Vpot i) (M.A i *ᵥ γ) bh ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γ) b)
    {ϑ c cmin : ℝ} (hϑ0 : 0 ≤ ϑ) (hc0 : 0 ≤ c) (hcmin0 : 0 < cmin)
    (hϑ : ∀ d, d ⬝ᵥ ((M.Khi Cmax i - M.Klo Cmin i) *ᵥ d)
      ≤ ϑ * (d ⬝ᵥ ((M.Klo Cmin i + M.Khi Cmax i) *ᵥ d)))
    (hc : ∀ d, d ⬝ᵥ ((M.Klo Cmin i + M.Khi Cmax i) *ᵥ d) ≤ 2 * c * (d ⬝ᵥ (M.Klo Cmin i *ᵥ d)))
    (hcmin : ∀ d, 2 * cmin * (d ⬝ᵥ (M.Klo Cmin i *ᵥ d))
      ≤ d ⬝ᵥ ((M.Klo Cmin i + M.Khi Cmax i) *ᵥ d)) :
    (M.condMean i γ - bh) ⬝ᵥ (M.Klo Cmin i *ᵥ (M.condMean i γ - bh))
      ≤ (ϑ * √(c * q / cmin)) ^ 2 := by
  have h := propositionF3a (M.Klo_posDef hLB i) (M.Khi_posDef hUB i) (M.Vpot_strongConvex hLC hLB i)
    (M.A i *ᵥ γ) (M.tilt_ceiling hUB i _) hϑ0 hc0 hϑ hc hmode
  rw [← M.condMean_eq_integral hLC i γ, Fintype.card_fin] at h
  set δ := M.condMean i γ - bh
  have hm := hcmin δ
  simp only [smul_mulVec, add_mulVec, dotProduct_smul, dotProduct_add, smul_eq_mul] at h hm
  have h1 : cmin * (δ ⬝ᵥ (M.Klo Cmin i *ᵥ δ)) ≤ ϑ ^ 2 * (c * q) := by linarith
  rw [mul_pow, Real.sq_sqrt (div_nonneg (mul_nonneg hc0 (Nat.cast_nonneg q)) hcmin0.le)]
  calc δ ⬝ᵥ (M.Klo Cmin i *ᵥ δ) = cmin * (δ ⬝ᵥ (M.Klo Cmin i *ᵥ δ)) / cmin :=
        (mul_div_cancel_left₀ _ hcmin0.ne').symm
    _ ≤ ϑ ^ 2 * (c * q) / cmin := div_le_div_of_nonneg_right h1 hcmin0.le
    _ = ϑ ^ 2 * (c * q / cmin) := by ring

theorem sqrt_quad_add_le {ι : Type*} [Fintype ι] [DecidableEq ι] {P : Matrix ι ι ℝ}
    (hP : P.PosDef) (u v : ι → ℝ) :
    √((u + v) ⬝ᵥ (P *ᵥ (u + v))) ≤ √(u ⬝ᵥ (P *ᵥ u)) + √(v ⬝ᵥ (P *ᵥ v)) := by
  have h := sqrt_quad_sub_le hP u (-v)
  rwa [sub_neg_eq_add, mulVec_neg, neg_dotProduct, dotProduct_neg, neg_neg] at h

/-- **The triangle inequality for `‖·‖_P` over a finite sum.** -/
theorem sqrt_quad_sum_le {ι κ : Type*} [Fintype ι] [DecidableEq ι] {P : Matrix ι ι ℝ}
    (hP : P.PosDef) (s : Finset κ) (f : κ → ι → ℝ) :
    √((∑ k ∈ s, f k) ⬝ᵥ (P *ᵥ ∑ k ∈ s, f k)) ≤ ∑ k ∈ s, √(f k ⬝ᵥ (P *ᵥ f k)) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | insert k s hk ih =>
    rw [Finset.sum_insert hk, Finset.sum_insert hk]
    exact (sqrt_quad_add_le hP _ _).trans (add_le_add le_rfl ih)

/-- **The two branches of `ḡ`.** With `‖δᵢ‖_{K_i^lo} ≤ bᵢ` and
`‖Aᵢᵀv‖_{P₀⁻¹} ≤ nᵢ‖v‖_{K_i^lo}` (so `nᵢ ≥ ‖P₀^{-1/2}Aᵢᵀ(K_i^lo)^{-1/2}‖`),
`‖Σᵢ Aᵢᵀδᵢ‖_{P₀⁻¹} ≤ min((ρ_hi Σᵢ bᵢ²)^{1/2}, Σᵢ nᵢbᵢ)`. -/
theorem sqrt_drift_le (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) {δ : Fin J → Fin q → ℝ}
    {b n : Fin J → ℝ} (hb0 : ∀ i, 0 ≤ b i)
    (hb : ∀ i, δ i ⬝ᵥ (M.Klo Cmin i *ᵥ δ i) ≤ b i ^ 2) (hn0 : ∀ i, 0 ≤ n i)
    (hn : ∀ i (v : Fin q → ℝ), ((M.A i)ᵀ *ᵥ v) ⬝ᵥ (M.P0⁻¹ *ᵥ ((M.A i)ᵀ *ᵥ v))
      ≤ n i ^ 2 * (v ⬝ᵥ (M.Klo Cmin i *ᵥ v))) :
    √((∑ i, (M.A i)ᵀ *ᵥ δ i) ⬝ᵥ (M.P0⁻¹ *ᵥ ∑ i, (M.A i)ᵀ *ᵥ δ i))
      ≤ min (√(M.rhoHi Cmin * ∑ i, b i ^ 2)) (∑ i, n i * b i) := by
  refine le_min (Real.sqrt_le_sqrt ((M.quad_sum_le hLB hP0 δ).trans
    (mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun i _ => hb i) (M.rhoG_nonneg Cmin)))) ?_
  refine (sqrt_quad_sum_le hP0.inv Finset.univ _).trans (Finset.sum_le_sum fun i _ => ?_)
  calc √(((M.A i)ᵀ *ᵥ δ i) ⬝ᵥ (M.P0⁻¹ *ᵥ ((M.A i)ᵀ *ᵥ δ i)))
      ≤ √((n i * b i) ^ 2) := by
        refine Real.sqrt_le_sqrt ((hn i (δ i)).trans ?_)
        rw [mul_pow]
        exact mul_le_mul_of_nonneg_left (hb i) (sq_nonneg _)
    _ = n i * b i := Real.sqrt_sq (mul_nonneg (hn0 i) (hb0 i))

/-- `Ḡ = (‖r‖_{P₀⁻¹} + ḡ)/√(1 - ρ_hi)` with
`ḡ = min((ρ_hi Σᵢ bᵢ²)^{1/2}, Σᵢ nᵢbᵢ)`, as in Corollary 4.7. -/
noncomputable def GbarMin (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) (γh : Fin p → ℝ)
    (βh : Fin J → Fin q → ℝ) (b n : Fin J → ℝ) : ℝ :=
  (√(M.residual γh βh ⬝ᵥ (M.P0⁻¹ *ᵥ M.residual γh βh))
      + min (√(M.rhoHi Cmin * ∑ i, b i ^ 2)) (∑ i, n i * b i)) / √(1 - M.rhoHi Cmin)

theorem Gcert_le_GbarMin (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin)
    {γh : Fin p → ℝ} {βh : Fin J → Fin q → ℝ} {b n : Fin J → ℝ} (hb0 : ∀ i, 0 ≤ b i)
    (hb : ∀ i, (M.condMean i γh - βh i) ⬝ᵥ (M.Klo Cmin i *ᵥ (M.condMean i γh - βh i))
      ≤ b i ^ 2) (hn0 : ∀ i, 0 ≤ n i)
    (hn : ∀ i (v : Fin q → ℝ), ((M.A i)ᵀ *ᵥ v) ⬝ᵥ (M.P0⁻¹ *ᵥ ((M.A i)ᵀ *ᵥ v))
      ≤ n i ^ 2 * (v ⬝ᵥ (M.Klo Cmin i *ᵥ v))) :
    M.Gcert Cmin γh ≤ M.GbarMin Cmin γh βh b n := by
  have hR' : M.rhoHi Cmin < 1 := hR
  have hρ1 : 0 < 1 - M.rhoHi Cmin := by linarith
  rw [Gcert, GbarMin, Real.sqrt_div' _ hρ1.le]
  refine div_le_div_of_nonneg_right ?_ (Real.sqrt_nonneg _)
  have h := sqrt_quad_sub_le hP0.inv (M.residual γh βh)
    (-(∑ i, (M.A i)ᵀ *ᵥ (M.condMean i γh - βh i)))
  rw [sub_neg_eq_add, mulVec_neg, neg_dotProduct, dotProduct_neg, neg_neg,
    ← M.gradLogPi_eq_residual γh βh] at h
  exact h.trans (add_le_add le_rfl (M.sqrt_drift_le hLB hP0 hb0 hb hn0 hn))

/-- **Core 29, Corollary 4.7, with both branches of `ḡ`.** -/
theorem corollary4_7_min (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) {γh : Fin p → ℝ} {βh : Fin J → Fin q → ℝ}
    {b n : Fin J → ℝ} (hb0 : ∀ i, 0 ≤ b i)
    (hb : ∀ i, (M.condMean i γh - βh i) ⬝ᵥ (M.Klo Cmin i *ᵥ (M.condMean i γh - βh i))
      ≤ b i ^ 2) (hn0 : ∀ i, 0 ≤ n i)
    (hn : ∀ i (v : Fin q → ℝ), ((M.A i)ᵀ *ᵥ v) ⬝ᵥ (M.P0⁻¹ *ᵥ ((M.A i)ᵀ *ᵥ v))
      ≤ n i ^ 2 * (v ⬝ᵥ (M.Klo Cmin i *ᵥ v)))
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γh) k) M.piGamma
      ≤ tvShape (M.rhoHi Cmin ^ k
          * (tfun p (M.GbarMin Cmin γh βh b n) / √(1 - M.rhoHi Cmin))) := by
  refine (M.corollary4_6 hE1 hE2 hE3 hE4 hLC hLB hP0 hR γh hk).trans (tvShape_mono ?_)
  refine mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right ?_ (Real.sqrt_nonneg _))
    (pow_nonneg (M.rhoG_nonneg Cmin) k)
  exact tfun_mono (Real.sqrt_nonneg _) (M.Gcert_le_GbarMin hLB hP0 hR hb0 hb hn0 hn)

/-- **Core 29, Corollary 4.8, as computed by the GLMM sampler** (without the
TD offset of Proposition F.3(b)): offsets `bᵢ = min(√q, ϑᵢ√(cᵢq/c_{i,min}))`
and `ḡ = min((ρ_hi Σᵢ bᵢ²)^{1/2}, Σᵢ nᵢbᵢ)`. -/
theorem corollary4_8_sharp (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) {γh : Fin p → ℝ} {βh : Fin J → Fin q → ℝ}
    (hmode : ∀ i b, tiltPot (M.Vpot i) (M.A i *ᵥ γh) (βh i) ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γh) b)
    (hUB : M.UB Cmin Cmax) {ϑ c cmin n : Fin J → ℝ} (hϑ0 : ∀ i, 0 ≤ ϑ i) (hc0 : ∀ i, 0 ≤ c i)
    (hcmin0 : ∀ i, 0 < cmin i)
    (hϑ : ∀ i d, d ⬝ᵥ ((M.Khi Cmax i - M.Klo Cmin i) *ᵥ d)
      ≤ ϑ i * (d ⬝ᵥ ((M.Klo Cmin i + M.Khi Cmax i) *ᵥ d)))
    (hc : ∀ i d, d ⬝ᵥ ((M.Klo Cmin i + M.Khi Cmax i) *ᵥ d)
      ≤ 2 * c i * (d ⬝ᵥ (M.Klo Cmin i *ᵥ d)))
    (hcmin : ∀ i d, 2 * cmin i * (d ⬝ᵥ (M.Klo Cmin i *ᵥ d))
      ≤ d ⬝ᵥ ((M.Klo Cmin i + M.Khi Cmax i) *ᵥ d))
    (hn0 : ∀ i, 0 ≤ n i)
    (hn : ∀ i (v : Fin q → ℝ), ((M.A i)ᵀ *ᵥ v) ⬝ᵥ (M.P0⁻¹ *ᵥ ((M.A i)ᵀ *ᵥ v))
      ≤ n i ^ 2 * (v ⬝ᵥ (M.Klo Cmin i *ᵥ v)))
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γh) k) M.piGamma
      ≤ tvShape (M.rhoHi Cmin ^ k * (tfun p (M.GbarMin Cmin γh βh
          (fun i => min (√(q : ℝ)) (ϑ i * √(c i * q / cmin i))) n) / √(1 - M.rhoHi Cmin))) := by
  refine M.corollary4_7_min hE1 hE2 hE3 hE4 hLC hLB hP0 hR
    (fun i => le_min (Real.sqrt_nonneg _) (mul_nonneg (hϑ0 i) (Real.sqrt_nonneg _)))
    (fun i => ?_) hn0 hn hk
  refine offset_min ?_ (M.offset_F3a_sharp hLC hLB hUB i γh (hmode i) (hϑ0 i) (hc0 i)
    (hcmin0 i) (hϑ i) (hc i) (hcmin i))
  rw [Real.sq_sqrt (Nat.cast_nonneg q)]
  exact M.offset_le hLC hLB i γh (hmode i)

end Model

end TwoBlockGibbs.LogConcaveGroups
