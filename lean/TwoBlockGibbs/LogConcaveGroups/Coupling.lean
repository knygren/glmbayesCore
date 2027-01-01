module

public import TwoBlockGibbs.LogConcaveGroups.Contraction
public import StatFoundations.Analysis.QuantileLaw

/-!
# Core 29, Theorem 3.1(1), rank-one case: the one-dimensional laws

Round 4b. For a group with rank-one `Aᵢ = aᵢvᵢᵀ`, `a ≠ 0`, under LC and LB:

* `law_proj_rankOne`: there is one potential `W` with
  `W - κ w²/2` convex, `κ = (aᵀ(K_i^lo)⁻¹a)⁻¹` (Lemma A.1), such that for
  every `γ` the law of `aᵀβᵢ` under `fᵢ(· | γ)` is the tilt
  `g_s ∝ e^{sw - W(w)}` with `s = vᵀγ`. This is Core 29's "the tilt is
  along `aᵢ`, with parameter `sᵢ = vᵢᵀγ`" (§A.6), and `W` does not depend on
  `γ`: it is the potential of the projected base `e^{-Vᵢ}` (Lemma A.5).
* `law_proj_quantile`: so `w_U(vᵀγ)` with `U ~ Unif(0,1)` has the law of
  `aᵀβᵢ` given `γ` (inversion sampling, `StatFoundations.map_tiltQuantile`),
  and `(γ, u) ↦ w_u(vᵀγ)` is jointly measurable.

Drawing `wᵢ = w_{Uᵢ}(vᵢᵀγ)` and `w̃ᵢ = w_{Uᵢ}(vᵢᵀγ̃)` with a common `Uᵢ`
gives, by Lemma A.3, `wᵢ - w̃ᵢ = Dᵢ vᵢᵀ(γ - γ̃)` with
`0 ≤ Dᵢ ≤ aᵀ(K_i^lo)⁻¹a` (`quantile_increment`), the hypothesis of
`Model.rankOne_step`. Round 4c assembles the coupled kernel.

Uses E1 (through Lemma A.1) as a hypothesis.
-/

@[expose] public section

open Matrix MeasureTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

namespace Model

variable {J p q : ℕ} (M : Model J p q)

/-- In the rank-one case the block-1 density is a tilt of the density at
`γ = 0`: `condDensU i γ b = c(γ) e^{(vᵀγ)(aᵀb)} condDensU i 0 b`. -/
lemma condDensU_rankOne {i : Fin J} {a : Fin q → ℝ} {v : Fin p → ℝ}
    (hA : M.A i = vecMulVec a v) (γ : Fin p → ℝ) (b : Fin q → ℝ) :
    M.condDensU i γ b
      = ENNReal.ofReal (Real.exp (-(1 / 2) * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))))
        * (ENNReal.ofReal (Real.exp ((v ⬝ᵥ γ) * (a ⬝ᵥ b))) * M.condDensU i 0 b) := by
  rw [M.lemma_A5 i γ b, M.lemma_A5 i 0 b, hA]
  simp only [mulVec_zero, dotProduct_zero, mul_zero, Real.exp_zero, ENNReal.ofReal_one, one_mul,
    zero_dotProduct, zero_sub, vecMulVec_mulVec', smul_dotProduct, smul_eq_mul]
  rw [sub_eq_add_neg, Real.exp_add, ENNReal.ofReal_mul (Real.exp_pos _).le]

/-- **The law of `aᵀβᵢ` given `γ`, rank-one case.** One potential `W`, with
`W - κw²/2` convex and `κ = (aᵀ(K_i^lo)⁻¹a)⁻¹`, serves every `γ`: the law of
`aᵀβᵢ` under `fᵢ(· | γ)` is the normalized tilt `g_{vᵀγ} ∝ e^{(vᵀγ)w - W(w)}`. -/
theorem law_proj_rankOne (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin) (i : Fin J)
    {a : Fin q → ℝ} {v : Fin p → ℝ} (hA : M.A i = vecMulVec a v) (ha : a ≠ 0) :
    ∃ W : ℝ → ℝ,
      ConvexOn ℝ univ (fun w => W w - (a ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a))⁻¹ / 2 * w ^ 2) ∧
      ∀ γ : Fin p → ℝ,
        (volume.withDensity fun b => M.condDensU i γ b / M.condNorm i γ).map (fun b => a ⬝ᵥ b)
          = (∫⁻ w, tiltDens W (v ⬝ᵥ γ) w)⁻¹ • volume.withDensity (tiltDens W (v ⬝ᵥ γ)) := by
  obtain ⟨hm0, h10, hslc0, hpos0⟩ := M.condDens_facts hLC hLB i 0
  obtain ⟨f, hfm, hmap, hslc1, hfpos⟩ :=
    lemma_A1 hE1 (M.Klo_posDef hLB i) hm0 h10 hslc0 ha
  have hκpos : 0 < a ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a) := by
    simpa using (M.Klo_posDef hLB i).inv.dotProduct_mulVec_pos ha
  obtain ⟨W, -, hW, hfW⟩ := SLC1.exists_potential (inv_nonneg.2 hκpos.le) hslc1 (hfpos hpos0)
  refine ⟨W, hW, fun γ => ?_⟩
  have hφm : Measurable fun b : Fin q → ℝ => a ⬝ᵥ b :=
    (continuous_const.dotProduct continuous_id).measurable
  have hN0 := M.condNorm_ne_zero hLC i 0
  have hNt0 := M.condNorm_ne_top hLC hLB i 0
  have hm0u : Measurable (M.condDensU i 0) :=
    (M.measurable_condDensU hLC i).comp (measurable_const.prodMk measurable_id)
  -- the law at `γ` is a multiple of the tilt of the law at `0`
  have h1 : (volume.withDensity fun b => M.condDensU i γ b / M.condNorm i γ)
      = (ENNReal.ofReal (Real.exp (-(1 / 2) * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))))
          / M.condNorm i γ) •
        volume.withDensity fun b =>
          ENNReal.ofReal (Real.exp ((v ⬝ᵥ γ) * (a ⬝ᵥ b))) * M.condDensU i 0 b := by
    rw [← withDensity_smul' _ _
      (ENNReal.div_ne_top ENNReal.ofReal_ne_top (M.condNorm_ne_zero hLC i γ))]
    congr 1
    funext b
    rw [Pi.smul_apply, smul_eq_mul, M.condDensU_rankOne hA γ b]
    simp only [div_eq_mul_inv]
    ring
  -- its image under `b ↦ aᵀb` (Lemma A.1 and the tilt identity)
  have h2 : (volume.withDensity fun b =>
        ENNReal.ofReal (Real.exp ((v ⬝ᵥ γ) * (a ⬝ᵥ b))) * M.condDensU i 0 b).map
          (fun b => a ⬝ᵥ b)
      = M.condNorm i 0 • volume.withDensity (tiltDens W (v ⬝ᵥ γ)) := by
    rw [lemma_A1_tilt hm0u a (v ⬝ᵥ γ)]
    have e0 : volume.withDensity (M.condDensU i 0)
        = M.condNorm i 0 • volume.withDensity (fun b => M.condDensU i 0 b / M.condNorm i 0) := by
      rw [← withDensity_smul' _ _ hNt0]
      congr 1
      funext b
      rw [Pi.smul_apply, smul_eq_mul, mul_comm, ENNReal.div_mul_cancel hN0 hNt0]
    rw [e0, Measure.map_smul _ hφm.aemeasurable, hmap, withDensity_smul_measure,
      ← withDensity_mul _ hfm (g := fun w => ENNReal.ofReal (Real.exp ((v ⬝ᵥ γ) * w)))
        (by fun_prop)]
    congr 2
    funext w
    rw [Pi.mul_apply, hfW w, tiltDens, ← ENNReal.ofReal_mul (Real.exp_pos _).le, ← Real.exp_add]
    congr 2
    ring
  -- normalize: the image is a probability measure
  have h3 : (volume.withDensity fun b => M.condDensU i γ b / M.condNorm i γ).map
        (fun b => a ⬝ᵥ b)
      = (ENNReal.ofReal (Real.exp (-(1 / 2) * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))))
          / M.condNorm i γ * M.condNorm i 0) • volume.withDensity (tiltDens W (v ⬝ᵥ γ)) := by
    rw [h1, Measure.map_smul _ hφm.aemeasurable, h2, smul_smul]
  have hprob : (volume.withDensity fun b => M.condDensU i γ b / M.condNorm i γ).map
      (fun b => a ⬝ᵥ b) univ = 1 := by
    rw [Measure.map_apply hφm MeasurableSet.univ, preimage_univ,
      withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]
    exact (M.condDens_facts hLC hLB i γ).2.1
  rw [h3] at hprob ⊢
  rw [smul_apply, smul_eq_mul, withDensity_apply _ MeasurableSet.univ,
    Measure.restrict_univ] at hprob
  rw [ENNReal.eq_inv_of_mul_eq_one_left hprob]

/-- **Inversion sampling of `aᵀβᵢ`, rank-one case.** With `W` as in
`law_proj_rankOne`, for `U ~ Unif(0,1)` the quantile `w_U(vᵀγ)` has the law of
`aᵀβᵢ` under `fᵢ(· | γ)`, for every `γ`; and `(s, u) ↦ w_u(s)` is jointly
measurable. -/
theorem law_proj_quantile (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin) (i : Fin J)
    {a : Fin q → ℝ} {v : Fin p → ℝ} (hA : M.A i = vecMulVec a v) (ha : a ≠ 0) :
    ∃ W : ℝ → ℝ,
      ConvexOn ℝ univ (fun w => W w - (a ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a))⁻¹ / 2 * w ^ 2) ∧
      Measurable (fun x : ℝ × ℝ => tiltQuantile W x.1 x.2) ∧
      ∀ γ : Fin p → ℝ,
        (volume.restrict (Ioo (0 : ℝ) 1)).map (tiltQuantile W (v ⬝ᵥ γ))
          = (volume.withDensity fun b => M.condDensU i γ b / M.condNorm i γ).map
              (fun b => a ⬝ᵥ b) := by
  obtain ⟨W, hW, hlaw⟩ := M.law_proj_rankOne hE1 hLC hLB i hA ha
  have hκ : 0 < (a ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a))⁻¹ := by
    refine inv_pos.2 ?_
    simpa using (M.Klo_posDef hLB i).inv.dotProduct_mulVec_pos ha
  exact ⟨W, hW, measurable_tiltQuantile hκ hW, fun γ => by
    rw [map_tiltQuantile hκ hW, hlaw γ]⟩

/-- **The coupled increment (Lemmas A.1 and A.3).** For a common `u ∈ (0,1)`,
`w_u(s) - w_u(s̃) = D (s - s̃)` with `0 ≤ D ≤ 1/κ`. With `s = vᵀγ`,
`s̃ = vᵀγ̃` and `1/κ = aᵀ(K_i^lo)⁻¹a`, this is the hypothesis of
`Model.rankOne_step`. -/
theorem quantile_increment {W : ℝ → ℝ} {κ : ℝ} (hκ : 0 < κ)
    (hW : ConvexOn ℝ univ fun w => W w - κ / 2 * w ^ 2) {u : ℝ} (hu0 : 0 < u) (hu1 : u < 1)
    (s s' : ℝ) :
    ∃ D : ℝ, 0 ≤ D ∧ D ≤ 1 / κ ∧ tiltQuantile W s u - tiltQuantile W s' u = D * (s - s') := by
  rcases eq_or_ne s s' with rfl | hne
  · exact ⟨0, le_rfl, by positivity, by simp⟩
  refine ⟨(tiltQuantile W s u - tiltQuantile W s' u) / (s - s'), ?_, ?_, ?_⟩
  · rcases lt_or_gt_of_ne hne with h | h
    · obtain ⟨h1, -⟩ := lemma_A3 hκ hW hu0 hu1 h.le
      exact div_nonneg_of_nonpos (sub_nonpos.2 h1) (sub_nonpos.2 h.le)
    · obtain ⟨h1, -⟩ := lemma_A3 hκ hW hu0 hu1 h.le
      exact div_nonneg (sub_nonneg.2 h1) (sub_nonneg.2 h.le)
  · rcases lt_or_gt_of_ne hne with h | h
    · obtain ⟨-, h2⟩ := lemma_A3 hκ hW hu0 hu1 h.le
      have hd : 0 < s' - s := sub_pos.2 h
      have e : (tiltQuantile W s u - tiltQuantile W s' u) / (s - s')
          = (tiltQuantile W s' u - tiltQuantile W s u) / (s' - s) := by
        rw [div_eq_div_iff (sub_ne_zero.2 hne) (sub_ne_zero.2 hne.symm)]
        ring
      rw [e, div_le_iff₀ hd]
      have e2 : (s' - s) / κ = 1 / κ * (s' - s) := by ring
      linarith
    · obtain ⟨-, h2⟩ := lemma_A3 hκ hW hu0 hu1 h.le
      have hd : 0 < s - s' := sub_pos.2 h
      rw [div_le_iff₀ hd]
      have e2 : (s - s') / κ = 1 / κ * (s - s') := by ring
      linarith
  · rw [div_mul_cancel₀ _ (sub_ne_zero.2 hne)]

end Model

end TwoBlockGibbs.LogConcaveGroups
