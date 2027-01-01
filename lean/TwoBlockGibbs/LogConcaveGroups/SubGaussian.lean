module

public import TwoBlockGibbs.LogConcaveGroups.Projection
public import StatFoundations.Analysis.TiltMGF
public import StatFoundations.Analysis.ConvexIBP

/-!
# Strongly log-concave laws are sub-Gaussian (the core of Lemma A.4(i))

**`subGaussian_of_slc`.** If `X` has a probability density `p ∈ SLC K`,
`K ≻ 0`, that vanishes nowhere, then for every `a`

`log E e^{aᵀX} - E aᵀX ≤ ½ aᵀK⁻¹a`.

This is Core 29's Lemma A.4(i) in its essential form: for tilts
`μ_θ ∝ e^{θᵀb - V(b)}` of a `K`-strongly convex `V`,
`KL(μ_θ ‖ μ_θ') = log E_θ e^{aᵀβ} - E_θ aᵀβ` with `a = θ' - θ`, so
`KL(μ_θ ‖ μ_θ') ≤ ½‖θ - θ'‖²_{K⁻¹}`. The identification of the KL divergence
is done where E2 uses it (round G2).

**Proof.** By Lemma A.1, `aᵀX` has a density `e^{-W}` with `W - κw²/2` convex,
`κ = (aᵀK⁻¹a)⁻¹`; its law is that of the quantile `w_U(0)`,
`U ~ Unif(0,1)`; `StatFoundations.tilt_mgf_le` bounds the one-dimensional
log-MGF by `1/(2κ)`.

Uses E1 (through Lemma A.1) as a hypothesis.
-/

@[expose] public section

open Matrix MeasureTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

variable {ι : Type} [Fintype ι] [DecidableEq ι]

/-- **Strongly log-concave laws are sub-Gaussian.** For a probability density
`p ∈ SLC K` (`K ≻ 0`) vanishing nowhere and any `a`:
`log E e^{aᵀX} - E aᵀX ≤ ½ aᵀK⁻¹a`. -/
theorem subGaussian_of_slc (hE1 : Literature.SaumardWellner2014.Theorem38)
    {K : Matrix ι ι ℝ} (hK : K.PosDef) {p : (ι → ℝ) → ℝ≥0∞} (hp : Measurable p)
    (h1 : ∫⁻ x, p x = 1) (hslc : SLC K p) (hpos : ∀ x, p x ≠ 0) (a : ι → ℝ) :
    Real.log (∫ x, Real.exp (a ⬝ᵥ x) ∂volume.withDensity p)
      - ∫ x, a ⬝ᵥ x ∂volume.withDensity p ≤ 1 / 2 * (a ⬝ᵥ (K⁻¹ *ᵥ a)) := by
  have : IsProbabilityMeasure (volume.withDensity p) :=
    ⟨by rw [withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]; exact h1⟩
  by_cases ha : a = 0
  · subst ha
    simp
  obtain ⟨f, hfm, hmap, hslc1, hfpos⟩ := lemma_A1 hE1 hK hp h1 hslc ha
  have hx : 0 < a ⬝ᵥ (K⁻¹ *ᵥ a) := by simpa using hK.inv.dotProduct_mulVec_pos ha
  have hκ : 0 < (a ⬝ᵥ (K⁻¹ *ᵥ a))⁻¹ := inv_pos.2 hx
  obtain ⟨W, -, hW, hfW⟩ := SLC1.exists_potential hκ.le hslc1 (hfpos hpos)
  have hφ : Measurable fun x : ι → ℝ => a ⬝ᵥ x :=
    (continuous_const.dotProduct continuous_id).measurable
  -- the law of `aᵀX` is that of the quantile `w_U(0)`
  have hf1 : ∫⁻ w, f w = 1 := by
    have h := congrArg (fun μ : Measure ℝ => μ univ) hmap
    simp only [Measure.map_apply hφ MeasurableSet.univ, preimage_univ,
      withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ] at h
    rw [← h, h1]
  have htilt : tiltDens W 0 = f := funext fun w => by
    rw [hfW w, tiltDens, zero_mul, zero_sub]
  have hlaw : (volume.withDensity p).map (fun x => a ⬝ᵥ x)
      = (volume.restrict (Ioo (0 : ℝ) 1)).map (tiltQuantile W 0) := by
    rw [hmap, map_tiltQuantile hκ hW 0, htilt, hf1, inv_one, one_smul]
  have hq := measurable_tiltQuantile_s hκ hW 0
  -- transfer the two expectations to the quantile representation
  have e1 : ∫ x, Real.exp (a ⬝ᵥ x) ∂volume.withDensity p
      = ∫ u in Ioo (0 : ℝ) 1, Real.exp (tiltQuantile W 0 u) := by
    rw [← integral_map hφ.aemeasurable Real.continuous_exp.aestronglyMeasurable, hlaw,
      integral_map hq.aemeasurable Real.continuous_exp.aestronglyMeasurable]
  have e2 : ∫ x, a ⬝ᵥ x ∂volume.withDensity p = ∫ u in Ioo (0 : ℝ) 1, tiltQuantile W 0 u := by
    have h1' : ∫ w, w ∂((volume.withDensity p).map fun x => a ⬝ᵥ x)
        = ∫ x, a ⬝ᵥ x ∂volume.withDensity p :=
      integral_map hφ.aemeasurable aestronglyMeasurable_id
    have h2' : ∫ w, w ∂((volume.restrict (Ioo (0 : ℝ) 1)).map (tiltQuantile W 0))
        = ∫ u in Ioo (0 : ℝ) 1, tiltQuantile W 0 u :=
      integral_map hq.aemeasurable aestronglyMeasurable_id
    rw [← h1', hlaw, h2']
  rw [e1, e2]
  refine (tilt_mgf_le hκ hW 0).trans (le_of_eq ?_)
  have hx0 := hx.ne'
  field_simp

end TwoBlockGibbs.LogConcaveGroups
