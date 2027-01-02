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

Only the Cauchy–Schwarz branch `(ρ_hi Σᵢ bᵢ²)^{1/2}` of `ḡ` is formalized;
the spectral-norm branch is not. The third choice of Core 29,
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

end Model

end TwoBlockGibbs.LogConcaveGroups
