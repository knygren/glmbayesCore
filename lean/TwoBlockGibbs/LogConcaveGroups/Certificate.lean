module

public import TwoBlockGibbs.LogConcaveGroups.Corollary41
public import StatFoundations.Analysis.LogPartition

/-!
# Starting values without the marginal mode (Core 29, §4.3 and Appendix A.7)

* **Lemma A.7(1), the gradient** (`hasFDerivAt_W`). `-log π_γ` is, up to a
  constant, `Wexp(γ) = ½‖γ - μ_γ‖²_Λ + Σᵢ (½‖Hᵢγ‖²_{Ψᵢ⁻¹} - log Zᵢ(Aᵢγ))`
  (`margDens_eq_exp`), with `Zᵢ` the partition function of group `i`'s tilted
  family; by Tweedie's formula (`hasFDerivAt_logPart`)
  `∇ log π_γ(c) = -Λ(c - μ_γ) + Σᵢ Aᵢᵀ(E[βᵢ | c] - Hᵢc)` (`gradLogPi`).
* **Lemma 4.5** (`lemma4_5`). With `K = (1 - ρ_hi)P₀`,
  `G(c) = ‖∇ log π_γ(c)‖_{K⁻¹}` (`Gcert`) and `t(c) = (G + √(G² + 4p))/2`
  (`tcert`): `E_π‖γ̃ - c‖²_K ≤ t(c)²`.
* **Corollary 4.6** (`corollary4_6`). For any start,
  `TV(L(γ⁽ᵏ⁾), π_γ) ≤ 2Φ(½ρ_hi^k D) - 1`, `D = t(γ⁽⁰⁾)/√(1 - ρ_hi)`.
* **Proposition F.2** (`gradLogPi_eq_residual`, `offset_le`, `quad_sum_le`,
  `propositionF2`) and **Corollary 4.7 with `bᵢ = √q`** (`corollary4_7`): at a
  point `γ̂` with each `β̂ᵢ` the mode of `fᵢ(· | γ̂)`, and residual `r` of the
  `γ`-equation, `‖∇ log π_γ(γ̂)‖_{P₀⁻¹} ≤ ‖r‖_{P₀⁻¹} + √(ρ_hi J q)`.

Uses E1–E4 as hypotheses, as in Theorem 3.1(2). Nothing else is assumed.
-/

@[expose] public section

open Real Matrix MeasureTheory ProbabilityTheory Set StatFoundations Filter
open scoped ENNReal Topology

namespace TwoBlockGibbs.LogConcaveGroups

section General

variable {ι : Type} [Fintype ι] [DecidableEq ι]

/-- **Cauchy–Schwarz in a `K`-geometry**: `(gᵀv)² ≤ (gᵀK⁻¹g)(vᵀKv)`. -/
theorem dot_sq_le {K : Matrix ι ι ℝ} (hK : K.PosDef) (g v : ι → ℝ) :
    (g ⬝ᵥ v) ^ 2 ≤ (g ⬝ᵥ (K⁻¹ *ᵥ g)) * (v ⬝ᵥ (K *ᵥ v)) := by
  have hB0 : 0 ≤ v ⬝ᵥ (K *ᵥ v) := by simpa using hK.posSemidef.dotProduct_mulVec_nonneg v
  rcases hB0.eq_or_lt with h0 | hpos
  · have hv : v = 0 := by
      by_contra hne
      have h := hK.dotProduct_mulVec_pos hne
      simp only [star_trivial] at h
      linarith
    subst hv
    simp
  · obtain ⟨l, hlB⟩ : ∃ l, l * (v ⬝ᵥ (K *ᵥ v)) = g ⬝ᵥ v := ⟨_, div_mul_cancel₀ _ hpos.ne'⟩
    have h := two_dot_le hK one_pos g (l • v)
    simp only [dotProduct_smul, mulVec_smul, smul_dotProduct, smul_eq_mul, inv_one, one_mul] at h
    have e3 : l * (l * (v ⬝ᵥ (K *ᵥ v))) = l * (g ⬝ᵥ v) := by rw [hlB]
    have h1 : l * (g ⬝ᵥ v) ≤ g ⬝ᵥ (K⁻¹ *ᵥ g) := by linarith
    calc (g ⬝ᵥ v) ^ 2 = (v ⬝ᵥ (K *ᵥ v)) * (l * (g ⬝ᵥ v)) := by rw [← hlB]; ring
      _ ≤ (v ⬝ᵥ (K *ᵥ v)) * (g ⬝ᵥ (K⁻¹ *ᵥ g)) := mul_le_mul_of_nonneg_left h1 hpos.le
      _ = _ := mul_comm _ _

/-- `|gᵀv| ≤ ‖g‖_{K⁻¹} ‖v‖_K`. -/
theorem abs_dot_le_sqrt {K : Matrix ι ι ℝ} (hK : K.PosDef) (g v : ι → ℝ) :
    |g ⬝ᵥ v| ≤ √(g ⬝ᵥ (K⁻¹ *ᵥ g)) * √(v ⬝ᵥ (K *ᵥ v)) := by
  have hA : 0 ≤ g ⬝ᵥ (K⁻¹ *ᵥ g) := by simpa using hK.inv.posSemidef.dotProduct_mulVec_nonneg g
  rw [← Real.sqrt_mul hA]
  exact Real.abs_le_sqrt (dot_sq_le hK g v)

/-- The positive root bound: `s² ≤ p + Gs` with `p ≥ 0` gives
`s ≤ (G + √(G² + 4p))/2`. -/
theorem le_root_of_sq_le {s G p : ℝ} (hp : 0 ≤ p) (h : s ^ 2 ≤ p + G * s) :
    s ≤ (G + √(G ^ 2 + 4 * p)) / 2 := by
  have hr := Real.sq_sqrt (by positivity : 0 ≤ G ^ 2 + 4 * p)
  have hr0 := Real.sqrt_nonneg (G ^ 2 + 4 * p)
  by_contra hlt
  rw [not_le] at hlt
  have h1 : 0 < 2 * s - G - √(G ^ 2 + 4 * p) := by linarith
  have h2 : 0 < 2 * s - G + √(G ^ 2 + 4 * p) := by linarith
  nlinarith [mul_pos h1 h2]

/-- `t(G) = (G + √(G² + 4p))/2`, the root in Lemma 4.5. -/
noncomputable def tfun (p : ℕ) (G : ℝ) : ℝ := (G + √(G ^ 2 + 4 * p)) / 2

/-- `t` is increasing in `G ≥ 0`. -/
theorem tfun_mono {p : ℕ} {G G' : ℝ} (hG : 0 ≤ G) (h : G ≤ G') : tfun p G ≤ tfun p G' := by
  have hsq : G ^ 2 ≤ G' ^ 2 := pow_le_pow_left₀ hG h 2
  have : √(G ^ 2 + 4 * p) ≤ √(G' ^ 2 + 4 * p) := Real.sqrt_le_sqrt (by linarith)
  unfold tfun
  linarith

omit [DecidableEq ι] in
theorem hasFDerivAt_mulVec {κ : Type*} [Fintype κ] (H : Matrix κ ι ℝ) (x : ι → ℝ) :
    HasFDerivAt (fun y => H *ᵥ y) (mulVecL H) x :=
  (mulVecL H).hasFDerivAt.congr_of_eventuallyEq
    (Eventually.of_forall fun y => (mulVecL_apply H y).symm)

end General

namespace Model

variable {J p q : ℕ} (M : Model J p q) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}

/-! ### Lemma A.7(1): the gradient of `log π_γ` -/

/-- `E[βᵢ | γ]`. -/
noncomputable def condMean (i : Fin J) (γ : Fin p → ℝ) : Fin q → ℝ :=
  fun k => ∫ b, b k ∂M.condLaw i γ

theorem condMean_eq (hLC : M.LC) (i : Fin J) (γ : Fin p → ℝ) :
    M.condMean i γ = tmean (M.Vpot i) (M.A i *ᵥ γ) := funext fun k => by
  show ∫ b, b k ∂M.condLaw i γ = _
  rw [M.condLaw_eq_gibbs hLC i γ]
  exact integral_gibbs_tilt_coord (M.Vpot_strongConvex_Psi hLC i) (M.A i *ᵥ γ) k

/-- `∇ log π_γ(γ) = -Λ(γ - μ_γ) + Σᵢ Aᵢᵀ(E[βᵢ | γ] - Hᵢγ)` (Lemma A.7(1)). -/
noncomputable def gradLogPi (γ : Fin p → ℝ) : Fin p → ℝ :=
  -(M.Lam *ᵥ (γ - M.muGamma)) + ∑ i, (M.A i)ᵀ *ᵥ (M.condMean i γ - M.H i *ᵥ γ)

/-- `-log π_γ` up to a constant. -/
noncomputable def Wexp (γ : Fin p → ℝ) : ℝ :=
  1 / 2 * ((γ - M.muGamma) ⬝ᵥ (M.Lam *ᵥ (γ - M.muGamma)))
    + ∑ i, (1 / 2 * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))
      - logPart (M.Vpot i) (M.A i *ᵥ γ))

theorem margDens_eq_exp (hLC : M.LC) (γ : Fin p → ℝ) :
    M.margDens γ = ENNReal.ofReal (Real.exp (-M.Wexp γ)) := by
  have hc : ∀ i, M.condNorm i γ = ENNReal.ofReal (Real.exp
      (-(1 / 2) * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))
        + logPart (M.Vpot i) (M.A i *ᵥ γ))) := fun i => by
    have hV := M.Vpot_strongConvex_Psi hLC i
    have hK := (M.Psi_posDef i).inv
    have hg : gibbsNorm (tiltPot (M.Vpot i) (M.A i *ᵥ γ))
        = ENNReal.ofReal (partZ (M.Vpot i) (M.A i *ᵥ γ)) := gibbsNorm_tilt_eq hK hV _
    rw [M.condNorm_eq_tilt hLC i γ, hg, ← exp_logPart hK hV,
      ← ENNReal.ofReal_mul (Real.exp_pos _).le, ← Real.exp_add]
  rw [margDens, priorDens, Finset.prod_congr rfl fun i _ => hc i,
    ← ENNReal.ofReal_prod_of_nonneg fun i _ => (Real.exp_pos _).le, ← Real.exp_sum,
    ← ENNReal.ofReal_mul (Real.exp_pos _).le, ← Real.exp_add]
  congr 2
  unfold Wexp
  rw [neg_add, ← Finset.sum_neg_distrib]
  congr 1
  · ring
  · exact Finset.sum_congr rfl fun i _ => by ring

/-- The potential `W` of Lemma A.7(2) is `Wexp` plus a constant. -/
theorem W_eq (hLC : M.LC) (hZ0 : M.piGammaU univ ≠ 0) (hZt : M.piGammaU univ ≠ ⊤)
    {W : (Fin p → ℝ) → ℝ}
    (hWf : ∀ γ, M.margDens γ * (M.piGammaU univ)⁻¹ = ENNReal.ofReal (Real.exp (-W γ)))
    (γ : Fin p → ℝ) : W γ = M.Wexp γ + Real.log (M.piGammaU univ).toReal := by
  have hz0 : 0 < (M.piGammaU univ).toReal := ENNReal.toReal_pos hZ0 hZt
  have hZ : M.piGammaU univ = ENNReal.ofReal (M.piGammaU univ).toReal :=
    (ENNReal.ofReal_toReal hZt).symm
  have h := hWf γ
  rw [M.margDens_eq_exp hLC, hZ, ← ENNReal.ofReal_inv_of_pos hz0,
    ← ENNReal.ofReal_mul (Real.exp_pos _).le,
    ENNReal.ofReal_eq_ofReal_iff (mul_nonneg (Real.exp_pos _).le (inv_nonneg.2 hz0.le))
      (Real.exp_pos _).le] at h
  have h2 : Real.exp (-W γ) = Real.exp (-M.Wexp γ - Real.log (M.piGammaU univ).toReal) := by
    rw [Real.exp_sub, Real.exp_log hz0, ← h, div_eq_mul_inv]
  have := Real.exp_injective h2
  linarith

/-- **Lemma A.7(1), gradient.** `∇Wexp(c) = -∇ log π_γ(c)`. -/
theorem hasFDerivAt_Wexp (hLC : M.LC) (c : Fin p → ℝ) :
    HasFDerivAt M.Wexp (dotL (-M.gradLogPi c)) c := by
  have hq0 : HasFDerivAt (fun γ : Fin p → ℝ => (γ - M.muGamma) ⬝ᵥ (M.Lam *ᵥ (γ - M.muGamma)))
      (dotL (M.Lam *ᵥ (c - M.muGamma) + M.Lamᵀ *ᵥ (c - M.muGamma))) c := by
    have h := (hasFDerivAt_quad M.Lam (c - M.muGamma)).comp c
      ((hasFDerivAt_id c).sub_const M.muGamma)
    rw [ContinuousLinearMap.comp_id] at h
    exact h
  have hqi : ∀ i, HasFDerivAt
      (fun γ : Fin p → ℝ => (M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))
      (dotL ((M.H i)ᵀ *ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ c) + ((M.Psi i)⁻¹)ᵀ *ᵥ (M.H i *ᵥ c)))) c :=
    fun i => by
      have h := (hasFDerivAt_quad (M.Psi i)⁻¹ (M.H i *ᵥ c)).comp c (hasFDerivAt_mulVec (M.H i) c)
      rw [dotL_comp_mulVecL] at h
      exact h
  have hlog : ∀ i, HasFDerivAt (fun γ : Fin p → ℝ => logPart (M.Vpot i) (M.A i *ᵥ γ))
      (dotL ((M.A i)ᵀ *ᵥ M.condMean i c)) c := fun i => by
    have h := (hasFDerivAt_logPart (M.Psi_posDef i).inv (M.Vpot_strongConvex_Psi hLC i)
      (M.A i *ᵥ c)).comp c (hasFDerivAt_mulVec (M.A i) c)
    rw [dotL_comp_mulVecL, ← M.condMean_eq hLC] at h
    exact h
  have hsum := HasFDerivAt.sum (u := Finset.univ) fun i (_ : i ∈ Finset.univ) =>
    ((hqi i).const_mul (1 / 2)).sub (hlog i)
  have htot := (hq0.const_mul (1 / 2)).add hsum
  refine (htot.congr_fderiv ?_).congr_of_eventuallyEq (Eventually.of_forall fun γ => ?_)
  · have hΛ : M.Lamᵀ = M.Lam := by
      simpa [conjTranspose_eq_transpose_of_trivial] using M.Lam_posSemidef.isHermitian.eq
    have e1 : (1 / 2 : ℝ) • (M.Lam *ᵥ (c - M.muGamma) + M.Lamᵀ *ᵥ (c - M.muGamma))
        = M.Lam *ᵥ (c - M.muGamma) := by
      rw [hΛ, ← two_smul ℝ (M.Lam *ᵥ (c - M.muGamma)), smul_smul,
        show (1 / 2 : ℝ) * 2 = 1 by norm_num, one_smul]
    have e2 : ∀ i, (1 / 2 : ℝ) • ((M.H i)ᵀ *ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ c)
        + ((M.Psi i)⁻¹)ᵀ *ᵥ (M.H i *ᵥ c))) = (M.A i)ᵀ *ᵥ (M.H i *ᵥ c) := fun i => by
      rw [M.Psi_inv_transpose i, ← two_smul ℝ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ c)), mulVec_smul,
        smul_smul, show (1 / 2 : ℝ) * 2 = 1 by norm_num, one_smul, A, transpose_mul,
        M.Psi_inv_transpose i, mulVec_mulVec]
    simp only [← dotL_smul, ← dotL_sub, ← dotL_sum, ← dotL_add]
    congr 1
    simp only [e1, e2]
    rw [gradLogPi, neg_add, neg_neg, ← Finset.sum_neg_distrib]
    congr 1
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [mulVec_sub, neg_sub]
  · simp only [Wexp, Pi.add_apply, Finset.sum_apply, Pi.sub_apply]

theorem hasFDerivAt_W (hLC : M.LC) (hZ0 : M.piGammaU univ ≠ 0) (hZt : M.piGammaU univ ≠ ⊤)
    {W : (Fin p → ℝ) → ℝ}
    (hWf : ∀ γ, M.margDens γ * (M.piGammaU univ)⁻¹ = ENNReal.ofReal (Real.exp (-W γ)))
    (c : Fin p → ℝ) : HasFDerivAt W (dotL (-M.gradLogPi c)) c :=
  ((M.hasFDerivAt_Wexp hLC c).add_const (Real.log (M.piGammaU univ).toReal)).congr_of_eventuallyEq
    (Eventually.of_forall fun γ => M.W_eq hLC hZ0 hZt hWf γ)

/-! ### Lemma 4.5 and Corollary 4.6 -/

/-- `G(c) = ‖∇ log π_γ(c)‖_{K⁻¹}`, `K = (1 - ρ_hi)P₀`. -/
noncomputable def Gcert (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) (c : Fin p → ℝ) : ℝ :=
  √(M.gradLogPi c ⬝ᵥ (M.P0⁻¹ *ᵥ M.gradLogPi c) / (1 - M.rhoHi Cmin))

/-- `t(c) = (G(c) + √(G(c)² + 4p))/2`. -/
noncomputable def tcert (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) (c : Fin p → ℝ) : ℝ :=
  tfun p (M.Gcert Cmin c)

theorem tcert_nonneg (c : Fin p → ℝ) : 0 ≤ M.tcert Cmin c := by
  unfold tcert tfun Gcert
  positivity

/-- Integrals against `π_γ` are integrals against `e^{-W}`. -/
theorem integral_piGamma (hLC : M.LC) {W : (Fin p → ℝ) → ℝ} (hWc : Continuous W)
    (hWf : ∀ γ, M.margDens γ * (M.piGammaU univ)⁻¹ = ENNReal.ofReal (Real.exp (-W γ)))
    (f : (Fin p → ℝ) → ℝ) : ∫ γ, f γ ∂M.piGamma = ∫ γ, f γ * Real.exp (-W γ) := by
  rw [M.piGamma_eq hLC W hWf, integral_withDensity_eq_integral_toReal_smul
    (f := fun γ => ENNReal.ofReal (Real.exp (-W γ))) (ENNReal.measurable_ofReal.comp (Real.continuous_exp.measurable.comp hWc.measurable.neg))
    (ae_of_all _ fun _ => ENNReal.ofReal_lt_top)]
  refine integral_congr_ae (ae_of_all _ fun γ => ?_)
  show (ENNReal.ofReal (Real.exp (-W γ))).toReal • f γ = f γ * Real.exp (-W γ)
  rw [ENNReal.toReal_ofReal (Real.exp_pos _).le, smul_eq_mul, mul_comm]

theorem integral_dot_piGamma (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (b : Fin p → ℝ) :
    ∫ γ, b ⬝ᵥ γ ∂M.piGamma = b ⬝ᵥ M.postMean := by
  obtain ⟨-, hlin, -⟩ := M.postMoments hE1 hLC hLB hP0 hR
  have hk : ∀ k, Integrable (fun γ : Fin p → ℝ => b k * γ k) M.piGamma := fun k =>
    ((hlin (Pi.single k 1)).const_mul (b k)).congr
      (ae_of_all _ fun γ => by simp only [single_dotProduct, one_mul])
  show ∫ γ, ∑ k, b k * γ k ∂M.piGamma = ∑ k, b k * M.postMean k
  rw [integral_finsetSum _ fun k _ => hk k]
  exact Finset.sum_congr rfl fun k _ => integral_const_mul _ _

/-- **Core 29, Lemma 4.5 (gradient certificate).** Under LC, LB, `P₀ ≻ 0` and
Condition R, with E1, for every `c`:
`E_π‖γ̃ - c‖²_K ≤ t(c)²` with `K = (1 - ρ_hi)P₀`. -/
theorem lemma4_5 (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (c : Fin p → ℝ) :
    Integrable (fun γ => (γ - c) ⬝ᵥ (M.P0 *ᵥ (γ - c))) M.piGamma ∧
      (1 - M.rhoHi Cmin) * ∫ γ, (γ - c) ⬝ᵥ (M.P0 *ᵥ (γ - c)) ∂M.piGamma
        ≤ M.tcert Cmin c ^ 2 := by
  obtain ⟨W, -, hW, hWf⟩ := M.lemma_A7_2 hE1 hLC hLB hP0 hR
  have hR' : M.rhoHi Cmin < 1 := hR
  have hρ1 : 0 < 1 - M.rhoHi Cmin := by linarith
  have hK : ((1 - M.rhoHi Cmin) • M.P0).PosDef := hP0.smul hρ1
  have hZ0 := M.piGammaU_ne_zero hLC
  have hZt := M.piGammaU_ne_top hLC hLB hP0 hR
  obtain ⟨hπ, -, hqint⟩ := M.postMoments hE1 hLC hLB hP0 hR
  have hint := M.integral_piGamma hLC hW.continuous hWf
  have h1 : ∫ γ, Real.exp (-W γ) = 1 := by
    have h := hint (fun _ => (1 : ℝ))
    simp at h
    linarith
  have hgW := M.hasFDerivAt_W hLC hZ0 hZt hWf c
  obtain ⟨-, -, hsc⟩ := score_certificate hK hW hgW
  rw [h1, mul_one, Fintype.card_fin] at hsc
  set g := M.gradLogPi c with hg
  set Q := ∫ γ, (γ - c) ⬝ᵥ (M.P0 *ᵥ (γ - c)) ∂M.piGamma with hQ
  -- the left side is `(1 - ρ) Q`
  have hL : ∫ x, (x - c) ⬝ᵥ (((1 - M.rhoHi Cmin) • M.P0) *ᵥ (x - c)) * Real.exp (-W x)
      = (1 - M.rhoHi Cmin) * Q := by
    rw [← hint, hQ, ← integral_const_mul]
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    show (x - c) ⬝ᵥ (((1 - M.rhoHi Cmin) • M.P0) *ᵥ (x - c))
      = (1 - M.rhoHi Cmin) * ((x - c) ⬝ᵥ (M.P0 *ᵥ (x - c)))
    rw [smul_mulVec, dotProduct_smul, smul_eq_mul]
  -- the linear term is `-gᵀ(m - c)`
  have hlin : ∫ x, (-g) ⬝ᵥ (x - c) * Real.exp (-W x) = -(g ⬝ᵥ (M.postMean - c)) := by
    rw [← hint]
    have e : (fun x : Fin p → ℝ => (-g) ⬝ᵥ (x - c)) = fun x => -(g ⬝ᵥ x) + g ⬝ᵥ c := by
      funext x
      rw [neg_dotProduct, dotProduct_sub]
      ring
    have hgi : Integrable (fun x : Fin p → ℝ => g ⬝ᵥ x) M.piGamma :=
      (M.postMoments hE1 hLC hLB hP0 hR).2.1 g
    have hone : M.piGamma.real univ = 1 := by simp
    rw [e, integral_add (f := fun x => -(g ⬝ᵥ x)) (g := fun _ => g ⬝ᵥ c) hgi.neg
      (integrable_const _), integral_neg, M.integral_dot_piGamma hE1 hLC hLB hP0 hR g,
      integral_const, hone, one_smul, dotProduct_sub]
    ring
  rw [hL, hlin, sub_neg_eq_add] at hsc
  -- Cauchy–Schwarz and Jensen
  have hQ0 : 0 ≤ Q := integral_nonneg fun x => by
    have h := M.P0_posSemidef.dotProduct_mulVec_nonneg (x - c)
    simpa using h
  have hjen : (M.postMean - c) ⬝ᵥ (M.P0 *ᵥ (M.postMean - c)) ≤ Q := by
    have h := M.integral_quad_sub hE1 hLC hLB hP0 hR c
    have hV0 : 0 ≤ ∫ y, (y - M.postMean) ⬝ᵥ (M.P0 *ᵥ (y - M.postMean)) ∂M.piGamma :=
      integral_nonneg fun y => by
        have h := M.P0_posSemidef.dotProduct_mulVec_nonneg (y - M.postMean)
        simpa using h
    have hneg : (M.postMean - c) ⬝ᵥ (M.P0 *ᵥ (M.postMean - c))
        = (c - M.postMean) ⬝ᵥ (M.P0 *ᵥ (c - M.postMean)) := by
      rw [← neg_sub c M.postMean, mulVec_neg, neg_dotProduct, dotProduct_neg, neg_neg]
    rw [hneg, hQ, h]
    linarith
  have hA0 : 0 ≤ g ⬝ᵥ (M.P0⁻¹ *ᵥ g) := by
    simpa using hP0.inv.posSemidef.dotProduct_mulVec_nonneg g
  have hcs : g ⬝ᵥ (M.postMean - c) ≤ M.Gcert Cmin c * √((1 - M.rhoHi Cmin) * Q) := by
    have h := abs_dot_le_sqrt hP0 g (M.postMean - c)
    have h2 : √((M.postMean - c) ⬝ᵥ (M.P0 *ᵥ (M.postMean - c))) ≤ √Q := Real.sqrt_le_sqrt hjen
    have e : M.Gcert Cmin c * √((1 - M.rhoHi Cmin) * Q) = √(g ⬝ᵥ (M.P0⁻¹ *ᵥ g)) * √Q := by
      rw [Gcert, ← hg, ← Real.sqrt_mul (div_nonneg hA0 hρ1.le), ← Real.sqrt_mul hA0]
      congr 1
      field_simp
    rw [e]
    calc g ⬝ᵥ (M.postMean - c) ≤ |g ⬝ᵥ (M.postMean - c)| := le_abs_self _
      _ ≤ √(g ⬝ᵥ (M.P0⁻¹ *ᵥ g)) * √((M.postMean - c) ⬝ᵥ (M.P0 *ᵥ (M.postMean - c))) := h
      _ ≤ √(g ⬝ᵥ (M.P0⁻¹ *ᵥ g)) * √Q := mul_le_mul_of_nonneg_left h2 (Real.sqrt_nonneg _)
  -- solve the quadratic inequality
  have hs0 : 0 ≤ (1 - M.rhoHi Cmin) * Q := mul_nonneg hρ1.le hQ0
  have hsq := Real.sq_sqrt hs0
  have hroot := le_root_of_sq_le (Nat.cast_nonneg p)
    (show √((1 - M.rhoHi Cmin) * Q) ^ 2 ≤ p + M.Gcert Cmin c * √((1 - M.rhoHi Cmin) * Q) by
      rw [hsq]
      linarith)
  refine ⟨hqint c, ?_⟩
  rw [← hsq]
  exact pow_le_pow_left₀ (Real.sqrt_nonneg _) hroot 2

/-- **Core 29, Corollary 4.6 (start at any computed point).** Under LC, LB,
`P₀ ≻ 0` and Condition R, with E1–E4, for every start `γ⁽⁰⁾` and `k ≥ 1`,
`TV(L(γ⁽ᵏ⁾), π_γ) ≤ 2Φ(½ρ_hi^k D) - 1` with `D = t(γ⁽⁰⁾)/√(1 - ρ_hi)`. -/
theorem corollary4_6 (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) (γ0 : Fin p → ℝ) {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γ0) k) M.piGamma
      ≤ tvShape (M.rhoHi Cmin ^ k * (M.tcert Cmin γ0 / √(1 - M.rhoHi Cmin))) := by
  obtain ⟨hint, hle⟩ := M.lemma4_5 hE1 hLC hLB hP0 hR γ0
  have hR' : M.rhoHi Cmin < 1 := hR
  have hρ1 : 0 < 1 - M.rhoHi Cmin := by linarith
  have hB : 0 ≤ M.tcert Cmin γ0 ^ 2 / (1 - M.rhoHi Cmin) := div_nonneg (sq_nonneg _) hρ1.le
  have hEle : ∫ y, (y - γ0) ⬝ᵥ (M.P0 *ᵥ (y - γ0)) ∂M.piGamma
      ≤ M.tcert Cmin γ0 ^ 2 / (1 - M.rhoHi Cmin) := by
    rw [le_div_iff₀ hρ1]
    linarith
  have hq0 : ∀ y : Fin p → ℝ, 0 ≤ (y - γ0) ⬝ᵥ (M.P0 *ᵥ (y - γ0)) := fun y => by
    have h := M.P0_posSemidef.dotProduct_mulVec_nonneg (y - γ0)
    simpa using h
  have hc : ∫⁻ y, ENNReal.ofReal ((y - γ0) ⬝ᵥ (M.P0 *ᵥ (y - γ0))) ∂M.piGamma
      ≤ ENNReal.ofReal (M.tcert Cmin γ0 ^ 2 / (1 - M.rhoHi Cmin)) := by
    rw [← ofReal_integral_eq_lintegral_ofReal hint (ae_of_all _ hq0)]
    exact ENNReal.ofReal_le_ofReal hEle
  have h := M.theorem3_1_2_bounded_of_le hE1 hE2 hE3 hE4 hLC hLB hP0 (M.piGammaU_ne_zero hLC)
    (M.piGammaU_ne_top hLC hLB hP0 hR) γ0 γ0 hB hc hk
  have hsB : √(M.tcert Cmin γ0 ^ 2 / (1 - M.rhoHi Cmin))
      = M.tcert Cmin γ0 / √(1 - M.rhoHi Cmin) := by
    rw [Real.sqrt_div' _ hρ1.le, Real.sqrt_sq (M.tcert_nonneg γ0)]
  rw [sub_self, zero_dotProduct, Real.sqrt_zero, zero_add, hsB] at h
  exact h

/-! ### Proposition F.2 and Corollary 4.7 -/

/-- The residual of the `γ`-equation of the joint mode at `(γ, β)`. -/
noncomputable def residual (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) : Fin p → ℝ :=
  -(M.Lam *ᵥ (γ - M.muGamma)) + ∑ i, (M.A i)ᵀ *ᵥ (β i - M.H i *ᵥ γ)

/-- **Proposition F.2, step 1**: `∇ log π_γ(γ) = r + Σᵢ Aᵢᵀδᵢ`,
`δᵢ = E[βᵢ | γ] - βᵢ`. -/
theorem gradLogPi_eq_residual (γ : Fin p → ℝ) (β : Fin J → Fin q → ℝ) :
    M.gradLogPi γ = M.residual γ β + ∑ i, (M.A i)ᵀ *ᵥ (M.condMean i γ - β i) := by
  rw [gradLogPi, residual, add_assoc, ← Finset.sum_add_distrib]
  congr 1
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← mulVec_add]
  congr 1
  abel

/-- **Proposition F.2, step 2**: if `b̂` is the mode of `fᵢ(· | γ)`, then
`‖E[βᵢ | γ] - b̂‖²_{K_i^lo} ≤ q` (Lemma A.2(ii) and Jensen). -/
theorem offset_le (hLC : M.LC) (hLB : M.LB Cmin) (i : Fin J) (γ : Fin p → ℝ) {bh : Fin q → ℝ}
    (hmode : ∀ b, tiltPot (M.Vpot i) (M.A i *ᵥ γ) bh ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γ) b) :
    (M.condMean i γ - bh) ⬝ᵥ (M.Klo Cmin i *ᵥ (M.condMean i γ - bh)) ≤ q := by
  have hK := M.Klo_posDef hLB i
  have hV := M.Vpot_strongConvex hLC hLB i
  have hU := strongConvexWith_tiltPot hV (M.A i *ᵥ γ)
  have hUm : Measurable (tiltPot (M.Vpot i) (M.A i *ᵥ γ)) := hU.continuous.measurable
  have hμ : IsProbabilityMeasure (gibbs (tiltPot (M.Vpot i) (M.A i *ᵥ γ))) :=
    isProbabilityMeasure_gibbs hK hU
  have hq0 : ∀ x : Fin q → ℝ, 0 ≤ (x - bh) ⬝ᵥ (M.Klo Cmin i *ᵥ (x - bh)) := fun x => by
    have h := hK.posSemidef.dotProduct_mulVec_nonneg (x - bh)
    simpa using h
  have hqc : Continuous fun x : Fin q → ℝ => (x - bh) ⬝ᵥ (M.Klo Cmin i *ᵥ (x - bh)) :=
    (continuous_id.sub continuous_const).dotProduct
      (continuous_const.matrix_mulVec (continuous_id.sub continuous_const))
  have hqm : Measurable fun x : Fin q → ℝ => ENNReal.ofReal ((x - bh) ⬝ᵥ (M.Klo Cmin i *ᵥ (x - bh))) :=
    ENNReal.measurable_ofReal.comp hqc.measurable
  -- Lemma A.2(ii) under the normalized law
  have hA2 := lemma_A2_ii hK hU hmode
  have hL : ∫⁻ x, ENNReal.ofReal ((x - bh) ⬝ᵥ (M.Klo Cmin i *ᵥ (x - bh)))
      ∂gibbs (tiltPot (M.Vpot i) (M.A i *ᵥ γ)) ≤ q := by
    rw [lintegral_gibbs hUm hqm]
    have e : ∫⁻ x, ENNReal.ofReal (Real.exp (-tiltPot (M.Vpot i) (M.A i *ᵥ γ) x))
          * ENNReal.ofReal ((x - bh) ⬝ᵥ (M.Klo Cmin i *ᵥ (x - bh)))
        = ∫⁻ x, ENNReal.ofReal ((x - bh) ⬝ᵥ (M.Klo Cmin i *ᵥ (x - bh))
          * Real.exp (-tiltPot (M.Vpot i) (M.A i *ᵥ γ) x)) :=
      lintegral_congr fun x => by rw [ENNReal.ofReal_mul (hq0 x), mul_comm]
    rw [e]
    calc _ ≤ (Fintype.card (Fin q) : ℝ≥0∞) * gibbsNorm (tiltPot (M.Vpot i) (M.A i *ᵥ γ))
          * (gibbsNorm (tiltPot (M.Vpot i) (M.A i *ᵥ γ)))⁻¹ :=
          mul_le_mul_of_nonneg_right hA2 zero_le
      _ = q := by
          rw [mul_assoc, ENNReal.mul_inv_cancel (gibbsNorm_ne_zero hUm) (gibbsNorm_ne_top hK hU),
            mul_one, Fintype.card_fin]
  have hqi : Integrable (fun x : Fin q → ℝ => (x - bh) ⬝ᵥ (M.Klo Cmin i *ᵥ (x - bh)))
      (gibbs (tiltPot (M.Vpot i) (M.A i *ᵥ γ))) :=
    ⟨hqc.aestronglyMeasurable, (hasFiniteIntegral_iff_ofReal (ae_of_all _ hq0)).2
      (lt_of_le_of_lt hL (ENNReal.natCast_ne_top q).lt_top)⟩
  have hid : Integrable (fun x : Fin q → ℝ => x) (gibbs (tiltPot (M.Vpot i) (M.A i *ᵥ γ))) :=
    integrable_pi_iff.2 fun k => (integrable_dot hK hV (M.A i *ᵥ γ) (Pi.single k 1)).congr
      (ae_of_all _ fun x => by simp only [single_dotProduct, one_mul])
  have hmean : (∫ x, x ∂gibbs (tiltPot (M.Vpot i) (M.A i *ᵥ γ))) = M.condMean i γ :=
    funext fun k => by
      show _ = ∫ b, b k ∂M.condLaw i γ
      rw [M.condLaw_eq_gibbs hLC i γ]
      exact ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin q => ℝ) k).integral_comp_comm hid).symm
  -- Jensen
  have hconv : ConvexOn ℝ univ fun v : Fin q → ℝ => (v - bh) ⬝ᵥ (M.Klo Cmin i *ᵥ (v - bh)) := by
    have h := (convexOn_quadForm hK.posSemidef).translate_right (-bh)
    rw [preimage_univ] at h
    exact h.congr fun v _ => by simp only [Function.comp_apply, neg_add_eq_sub]
  have hj := hconv.map_integral_le (μ := gibbs (tiltPot (M.Vpot i) (M.A i *ᵥ γ)))
    (f := fun x => x) hqc.continuousOn isClosed_univ (ae_of_all _ fun _ => mem_univ _) hid hqi
  rw [hmean] at hj
  have hE : ∫ x, (x - bh) ⬝ᵥ (M.Klo Cmin i *ᵥ (x - bh)) ∂gibbs (tiltPot (M.Vpot i) (M.A i *ᵥ γ))
      ≤ q := by
    have h := (ofReal_integral_eq_lintegral_ofReal hqi (ae_of_all _ hq0)).symm ▸ hL
    rw [← ENNReal.ofReal_natCast] at h
    exact (ENNReal.ofReal_le_ofReal_iff (Nat.cast_nonneg q)).1 h
  exact hj.trans hE

/-- **Proposition F.2, step 3**: `‖Σᵢ Aᵢᵀδᵢ‖²_{P₀⁻¹} ≤ ρ_hi Σᵢ ‖δᵢ‖²_{K_i^lo}`. -/
theorem quad_sum_le (hLB : M.LB Cmin) (hP0 : M.P0.PosDef) (δ : Fin J → Fin q → ℝ) :
    (∑ i, (M.A i)ᵀ *ᵥ δ i) ⬝ᵥ (M.P0⁻¹ *ᵥ ∑ i, (M.A i)ᵀ *ᵥ δ i)
      ≤ M.rhoHi Cmin * ∑ i, δ i ⬝ᵥ (M.Klo Cmin i *ᵥ δ i) := by
  have hdet : IsUnit M.P0.det := (Matrix.isUnit_iff_isUnit_det _).1 hP0.isUnit
  have hS1 : (∑ i, (M.A i)ᵀ *ᵥ δ i) ⬝ᵥ (M.P0⁻¹ *ᵥ ∑ i, (M.A i)ᵀ *ᵥ δ i)
      = ∑ i, (M.A i *ᵥ (M.P0⁻¹ *ᵥ ∑ j, (M.A j)ᵀ *ᵥ δ j)) ⬝ᵥ δ i := by
    rw [sum_dotProduct]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [mulVec_transpose, ← dotProduct_mulVec, dotProduct_comm]
  have hS2 : (M.P0⁻¹ *ᵥ ∑ j, (M.A j)ᵀ *ᵥ δ j) ⬝ᵥ (M.P0 *ᵥ (M.P0⁻¹ *ᵥ ∑ j, (M.A j)ᵀ *ᵥ δ j))
      = (∑ i, (M.A i)ᵀ *ᵥ δ i) ⬝ᵥ (M.P0⁻¹ *ᵥ ∑ i, (M.A i)ᵀ *ᵥ δ i) := by
    rw [mulVec_mulVec, mul_nonsing_inv _ hdet, one_mulVec, dotProduct_comm]
  have hcross : ∀ t : ℝ, 0 < t →
      2 * ((∑ i, (M.A i)ᵀ *ᵥ δ i) ⬝ᵥ (M.P0⁻¹ *ᵥ ∑ i, (M.A i)ᵀ *ᵥ δ i))
        ≤ t⁻¹ * (M.rhoHi Cmin * ((∑ i, (M.A i)ᵀ *ᵥ δ i) ⬝ᵥ (M.P0⁻¹ *ᵥ ∑ i, (M.A i)ᵀ *ᵥ δ i)))
          + t * ∑ i, δ i ⬝ᵥ (M.Klo Cmin i *ᵥ δ i) := fun t ht => by
    have h := M.cross_le hLB ht (M.P0⁻¹ *ᵥ ∑ j, (M.A j)ᵀ *ᵥ δ j) δ
    rwa [← hS1, hS2] at h
  have hS0 : 0 ≤ (∑ i, (M.A i)ᵀ *ᵥ δ i) ⬝ᵥ (M.P0⁻¹ *ᵥ ∑ i, (M.A i)ᵀ *ᵥ δ i) := by
    simpa using hP0.inv.posSemidef.dotProduct_mulVec_nonneg (∑ i, (M.A i)ᵀ *ᵥ δ i)
  have hB0 : 0 ≤ ∑ i, δ i ⬝ᵥ (M.Klo Cmin i *ᵥ δ i) := Finset.sum_nonneg fun i _ => by
    simpa using (M.Klo_posDef hLB i).posSemidef.dotProduct_mulVec_nonneg (δ i)
  have hρ0 : 0 ≤ M.rhoHi Cmin := M.rhoG_nonneg Cmin
  generalize (∑ i, (M.A i)ᵀ *ᵥ δ i) ⬝ᵥ (M.P0⁻¹ *ᵥ ∑ i, (M.A i)ᵀ *ᵥ δ i) = S at hcross hS0 ⊢
  generalize ∑ i, δ i ⬝ᵥ (M.Klo Cmin i *ᵥ δ i) = B at hcross hB0 ⊢
  generalize M.rhoHi Cmin = ρ at hcross hρ0 ⊢
  refine le_of_forall_pos_le_add fun ε hε => ?_
  have hs : 0 < ε / (B + 1) := by positivity
  have h := hcross (ρ + ε / (B + 1)) (by positivity)
  have h2 : (ρ + ε / (B + 1))⁻¹ * (ρ * S) ≤ S := by
    rw [← mul_assoc]
    refine mul_le_of_le_one_left hS0 ?_
    rw [inv_mul_le_iff₀ (by positivity)]
    linarith
  have h3 : ε / (B + 1) * B ≤ ε := by
    rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
    nlinarith
  linarith

/-- The offsets at a point whose `β`-coordinates are the conditional modes:
`‖Σᵢ Aᵢᵀδᵢ‖²_{P₀⁻¹} ≤ ρ_hi J q`. -/
theorem quad_offsets_le (hLC : M.LC) (hLB : M.LB Cmin) (hP0 : M.P0.PosDef)
    {γh : Fin p → ℝ} {βh : Fin J → Fin q → ℝ}
    (hmode : ∀ i b, tiltPot (M.Vpot i) (M.A i *ᵥ γh) (βh i) ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γh) b) :
    (∑ i, (M.A i)ᵀ *ᵥ (M.condMean i γh - βh i))
        ⬝ᵥ (M.P0⁻¹ *ᵥ ∑ i, (M.A i)ᵀ *ᵥ (M.condMean i γh - βh i))
      ≤ M.rhoHi Cmin * (J * q) := by
  refine (M.quad_sum_le hLB hP0 _).trans ?_
  refine mul_le_mul_of_nonneg_left ?_ (M.rhoG_nonneg Cmin)
  calc ∑ i, (M.condMean i γh - βh i) ⬝ᵥ (M.Klo Cmin i *ᵥ (M.condMean i γh - βh i))
      ≤ ∑ _i : Fin J, (q : ℝ) := Finset.sum_le_sum fun i _ => M.offset_le hLC hLB i γh (hmode i)
    _ = J * q := by simp

/-- **Core 29, Proposition F.2.** Under LC, LB and `P₀ ≻ 0`: at the joint mode
`(γ̂, β̂)` (each `β̂ᵢ` the mode of `fᵢ(· | γ̂)`, and the `γ`-equation `r = 0`),
`‖∇ log π_γ(γ̂)‖²_{P₀⁻¹} ≤ ρ_hi J q`. -/
theorem propositionF2 (hLC : M.LC) (hLB : M.LB Cmin) (hP0 : M.P0.PosDef)
    {γh : Fin p → ℝ} {βh : Fin J → Fin q → ℝ}
    (hmode : ∀ i b, tiltPot (M.Vpot i) (M.A i *ᵥ γh) (βh i) ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γh) b)
    (hr : M.residual γh βh = 0) :
    M.gradLogPi γh ⬝ᵥ (M.P0⁻¹ *ᵥ M.gradLogPi γh) ≤ M.rhoHi Cmin * (J * q) := by
  rw [M.gradLogPi_eq_residual γh βh, hr, zero_add]
  exact M.quad_offsets_le hLC hLB hP0 hmode

/-- `Ḡ = (‖r‖_{P₀⁻¹} + √(ρ_hi J q))/√(1 - ρ_hi)`, the a priori bound on `G(γ̂)`. -/
noncomputable def Gbar (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) (γh : Fin p → ℝ)
    (βh : Fin J → Fin q → ℝ) : ℝ :=
  (√(M.residual γh βh ⬝ᵥ (M.P0⁻¹ *ᵥ M.residual γh βh)) + √(M.rhoHi Cmin * (J * q)))
    / √(1 - M.rhoHi Cmin)

theorem Gcert_le_Gbar (hLC : M.LC) (hLB : M.LB Cmin) (hP0 : M.P0.PosDef)
    (hR : M.ConditionR Cmin) {γh : Fin p → ℝ} {βh : Fin J → Fin q → ℝ}
    (hmode : ∀ i b, tiltPot (M.Vpot i) (M.A i *ᵥ γh) (βh i) ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γh) b) :
    M.Gcert Cmin γh ≤ M.Gbar Cmin γh βh := by
  have hR' : M.rhoHi Cmin < 1 := hR
  have hρ1 : 0 < 1 - M.rhoHi Cmin := by linarith
  rw [Gcert, Gbar, Real.sqrt_div' _ hρ1.le]
  refine div_le_div_of_nonneg_right ?_ (Real.sqrt_nonneg _)
  set s := ∑ i, (M.A i)ᵀ *ᵥ (M.condMean i γh - βh i) with hs
  have h := sqrt_quad_sub_le hP0.inv (M.residual γh βh) (-s)
  rw [sub_neg_eq_add, mulVec_neg, neg_dotProduct, dotProduct_neg, neg_neg,
    ← M.gradLogPi_eq_residual γh βh] at h
  refine h.trans (add_le_add le_rfl (Real.sqrt_le_sqrt ?_))
  exact M.quad_offsets_le hLC hLB hP0 hmode

/-- **Core 29, Corollary 4.7 (a priori offsets `bᵢ = √q`, without UB).** Under
LC, LB, `P₀ ≻ 0` and Condition R, with E1–E4: let `γ̂` be any point, each `β̂ᵢ`
the mode of `fᵢ(· | γ̂)`, and `r` the residual of the `γ`-equation. Then for the
chain started at `γ̂` and `k ≥ 1`,
`TV(L(γ⁽ᵏ⁾), π_γ) ≤ 2Φ(½ρ_hi^k t(Ḡ)/√(1 - ρ_hi)) - 1`. -/
theorem corollary4_7 (hE1 : Literature.SaumardWellner2014.Theorem38)
    (hE2 : Literature.BobkovLedoux2000.Proposition42) (hE3 : Literature.Villani2009.Theorem41)
    (hE4 : Literature.Villani2009.Corollary522) (hLC : M.LC) (hLB : M.LB Cmin)
    (hP0 : M.P0.PosDef) (hR : M.ConditionR Cmin) {γh : Fin p → ℝ} {βh : Fin J → Fin q → ℝ}
    (hmode : ∀ i b, tiltPot (M.Vpot i) (M.A i *ᵥ γh) (βh i) ≤ tiltPot (M.Vpot i) (M.A i *ᵥ γh) b)
    {k : ℕ} (hk : 1 ≤ k) :
    tv (M.chainLaw (Measure.dirac γh) k) M.piGamma
      ≤ tvShape (M.rhoHi Cmin ^ k * (tfun p (M.Gbar Cmin γh βh) / √(1 - M.rhoHi Cmin))) := by
  refine (M.corollary4_6 hE1 hE2 hE3 hE4 hLC hLB hP0 hR γh hk).trans (tvShape_mono ?_)
  refine mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right ?_ (Real.sqrt_nonneg _))
    (pow_nonneg (M.rhoG_nonneg Cmin) k)
  exact tfun_mono (Real.sqrt_nonneg _) (M.Gcert_le_Gbar hLC hLB hP0 hR hmode)

end Model

end TwoBlockGibbs.LogConcaveGroups
