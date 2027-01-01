module

public import AcceptReject.IndepNormalGamma.Composition
public import StatFoundations.Probability.Gaussian.LinearKernel
public import StatFoundations.Probability.Gaussian.Diagonal
public import StatFoundations.MeasureTheory.Map
public import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
public import Mathlib.Probability.Kernel.Composition.Lemmas

/-!
# Core 05, Theorem 1 on the `β` scale

`AcceptReject/IndepNormalGamma/Composition.lean` proves Theorem 1 in the whitened coordinates `z`.
Here the map `z ↦ β = μ₀ + Hz` (`toBeta`) takes it to the coordinates of
the paper.

* `postDens`: the posterior density of `(τ, β)` up to a constant,
  `τ^{a₀ + n_w/2 - 1} e^{-b₀τ} exp(-½[τ RSS(β) + (β - μ₀)ᵀP₀(β - μ₀)])`;
* `mpost`: the conditional mean `m(τ) = Q(τ)⁻¹(τXᵀW(y - o) + P₀μ₀)`;
* `toBeta_zstar`: `μ₀ + H z*(τ) = m(τ)`;
* `cov_eq`: `H diag((1 + λⱼτ)⁻¹) Hᵀ = Q(τ)⁻¹`;
* `condKernelBeta`, the law of `β` given `τ`, and **Proposition 1**
  (`condKernelBeta_gaussian`): for `τ ≥ 0` it is `N(m(τ), Q(τ)⁻¹)`;
* **Theorem 1** (`theorem1_beta`): drawing `τ` from the marginal of
  Proposition 2 and then `β ~ N(m(τ), Q(τ)⁻¹)` gives the joint posterior of
  `(τ, β)`:
  `margDens · Leb ⊗ condKernelBeta = |det H|⁻¹ · (postDens · Leb)`.
  The constant `|det H|⁻¹` is the Jacobian of `z ↦ β`. It disappears when
  both sides are normalized (`theorem1_beta_smul`).

Nothing is assumed.
-/

@[expose] public section

open Matrix Real MeasureTheory ProbabilityTheory WithLp
open scoped ENNReal NNReal

namespace AcceptReject.IndepNormalGamma

/-- `A x = A y ⇒ x = y` for invertible `A`. -/
lemma mulVec_cancel {p : ℕ} {A : Matrix (Fin p) (Fin p) ℝ} (hA : IsUnit A.det)
    {x y : Fin p → ℝ} (h : A *ᵥ x = A *ᵥ y) : x = y := by
  have := congrArg (fun v => A⁻¹ *ᵥ v) h
  simpa only [mulVec_mulVec, nonsing_inv_mul _ hA, one_mulVec] using this

namespace Model

variable {n p : ℕ} (M : Model n p)

/-- The posterior density of `(τ, β)`, up to a constant. -/
noncomputable def postDens (τ : ℝ) (β : Fin p → ℝ) : ℝ :=
  if 0 < τ then
    τ ^ (M.a0 + M.nw / 2 - 1) * Real.exp (-M.b0 * τ)
      * Real.exp (-(1 / 2) * (τ * M.RSS β + (β - M.mu0) ⬝ᵥ (M.P0 *ᵥ (β - M.mu0))))
  else 0

/-- The conditional mean `m(τ) = Q(τ)⁻¹(τXᵀW(y - o) + P₀μ₀)`. -/
noncomputable def mpost (τ : ℝ) : Fin p → ℝ :=
  (M.Q τ)⁻¹ *ᵥ (τ • (M.Xᴴ *ᵥ (diagonal M.wt *ᵥ M.yo)) + M.P0 *ᵥ M.mu0)

theorem measurable_postDens :
    Measurable fun q : ℝ × (Fin p → ℝ) => M.postDens q.1 q.2 := by
  simp only [postDens, RSS]
  exact Measurable.ite (measurableSet_lt measurable_const measurable_fst) (by fun_prop)
    measurable_const

section whitened

variable {H : Matrix (Fin p) (Fin p) ℝ} {lam : Fin p → ℝ}

/-- The change of coordinates `β = μ₀ + Hz`. -/
noncomputable def toBeta (H : Matrix (Fin p) (Fin p) ℝ) (z : Fin p → ℝ) : Fin p → ℝ :=
  M.mu0 + H *ᵥ z

/-- The law of `β` given `τ`: the image of `condKernel` under `z ↦ μ₀ + Hz`. -/
noncomputable def condKernelBeta (H : Matrix (Fin p) (Fin p) ℝ) (lam : Fin p → ℝ) :
    Kernel ℝ (Fin p → ℝ) :=
  (M.condKernel H lam).map (M.toBeta H)

theorem measurable_toBeta : Measurable (M.toBeta H) := by
  have : Measurable fun z : Fin p → ℝ => H *ᵥ z :=
    (Matrix.mulVecLin H).continuous_of_finiteDimensional.measurable
  exact this.const_add M.mu0

theorem jointDens_eq (τ : ℝ) (z : Fin p → ℝ) :
    M.jointDens H τ z = M.postDens τ (M.toBeta H z) := by
  simp only [jointDens, postDens, toBeta, add_sub_cancel_left]

theorem det_H_ne_zero (h1 : Hᴴ * M.P0 * H = 1) : H.det ≠ 0 := by
  intro h
  have := congrArg Matrix.det h1
  rw [det_mul, det_mul, h, mul_zero, det_one] at this
  exact zero_ne_one this

theorem isUnit_det_conjTranspose (h1 : Hᴴ * M.P0 * H = 1) : IsUnit Hᴴ.det := by
  rw [det_conjTranspose, star_trivial]
  exact isUnit_iff_ne_zero.2 (M.det_H_ne_zero h1)

/-- `HᵀQ(τ)H = diag(1 + τλ)`. -/
theorem HQH (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam) (τ : ℝ) :
    Hᴴ * M.Q τ * H = diagonal fun j => 1 + τ * lam j := by
  unfold Q
  rw [Matrix.mul_add, Matrix.add_mul, Matrix.mul_smul, Matrix.smul_mul, h2, h1]
  ext i j
  by_cases hij : i = j
  · subst hij
    simp [add_comm]
  · simp [hij]

/-- **The conditional mean.** `μ₀ + H z*(τ) = m(τ)` for `τ ≥ 0`. -/
theorem toBeta_zstar (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam) {τ : ℝ}
    (hτ : 0 ≤ τ) : M.toBeta H (M.zstar H lam τ) = M.mpost τ := by
  have hd : ∀ j, 0 < 1 + lam j * τ := fun j => by
    have := mul_nonneg (M.lam_nonneg h2 j) hτ
    linarith
  have hdet : IsUnit (M.Q τ).det := by
    rw [M.lemma1_det h1 h2 τ]
    refine isUnit_iff_ne_zero.2 (mul_ne_zero M.P0_posDef.det_pos.ne' ?_)
    exact Finset.prod_ne_zero_iff.2 fun j _ => by
      rw [mul_comm]
      exact (hd j).ne'
  have hkey : M.Q τ *ᵥ (H *ᵥ M.zstar H lam τ)
      = τ • (M.Xᴴ *ᵥ (diagonal M.wt *ᵥ M.r0)) := by
    apply mulVec_cancel (M.isUnit_det_conjTranspose h1)
    rw [mulVec_mulVec (M := Hᴴ) (N := M.Q τ), mulVec_mulVec (M := Hᴴ * M.Q τ) (N := H),
      M.HQH h1 h2 τ, mulVec_smul]
    ext j
    rw [mulVec_diagonal]
    simp only [Pi.smul_apply, smul_eq_mul, zstar, tvec]
    rw [mul_comm τ (lam j), mul_div_assoc', mul_div_cancel_left₀ _ (hd j).ne']
  have hA : M.A *ᵥ M.mu0 = M.Xᴴ *ᵥ (diagonal M.wt *ᵥ (M.X *ᵥ M.mu0)) := by
    unfold A
    rw [← mulVec_mulVec, ← mulVec_mulVec]
  unfold toBeta mpost
  apply mulVec_cancel hdet
  rw [mulVec_mulVec (M := M.Q τ) (N := (M.Q τ)⁻¹), mul_nonsing_inv _ hdet, one_mulVec,
    mulVec_add, hkey, Q, add_mulVec, smul_mulVec, r0, mulVec_sub, mulVec_sub, ← hA, smul_sub]
  abel

/-- **The conditional covariance.** `H diag((1 + λⱼτ)⁻¹) Hᵀ = Q(τ)⁻¹` for
`τ ≥ 0`. -/
theorem cov_eq (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam) {τ : ℝ}
    (hτ : 0 ≤ τ) : H * diagonal (fun j => (1 + lam j * τ)⁻¹) * Hᴴ = (M.Q τ)⁻¹ := by
  have hd : ∀ j, 0 < 1 + lam j * τ := fun j => by
    have := mul_nonneg (M.lam_nonneg h2 j) hτ
    linarith
  have hu := M.isUnit_det_conjTranspose h1
  have hdd : (diagonal fun j => 1 + τ * lam j) * diagonal (fun j => (1 + lam j * τ)⁻¹) = 1 := by
    rw [diagonal_mul_diagonal, ← diagonal_one]
    congr 1
    funext j
    show (1 + τ * lam j) * (1 + lam j * τ)⁻¹ = 1
    rw [mul_comm τ (lam j), mul_inv_cancel₀ (hd j).ne']
  have hX : Hᴴ * (M.Q τ * (H * diagonal (fun j => (1 + lam j * τ)⁻¹) * Hᴴ)) = Hᴴ := by
    calc Hᴴ * (M.Q τ * (H * diagonal (fun j => (1 + lam j * τ)⁻¹) * Hᴴ))
        = Hᴴ * M.Q τ * H * diagonal (fun j => (1 + lam j * τ)⁻¹) * Hᴴ := by
          simp only [Matrix.mul_assoc]
      _ = Hᴴ := by rw [M.HQH h1 h2 τ, hdd, Matrix.one_mul]
  symm
  apply inv_eq_right_inv
  calc M.Q τ * (H * diagonal (fun j => (1 + lam j * τ)⁻¹) * Hᴴ)
      = (Hᴴ)⁻¹ * Hᴴ * (M.Q τ * (H * diagonal (fun j => (1 + lam j * τ)⁻¹) * Hᴴ)) := by
        rw [nonsing_inv_mul _ hu, Matrix.one_mul]
    _ = (Hᴴ)⁻¹ * Hᴴ := by rw [Matrix.mul_assoc (Hᴴ)⁻¹ Hᴴ, hX]
    _ = 1 := nonsing_inv_mul _ hu

/-- **Proposition 1 on the `β` scale.** For `τ ≥ 0`, `β` given `τ` is
`N(m(τ), Q(τ)⁻¹)` (as a law on Euclidean space). -/
theorem condKernelBeta_gaussian (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam)
    {τ : ℝ} (hτ : 0 ≤ τ) :
    (M.condKernelBeta H lam τ).map (toLp 2)
      = multivariateGaussian (toLp 2 (M.mpost τ)) (M.Q τ)⁻¹ := by
  have hd : ∀ j, 0 < 1 + lam j * τ := fun j => by
    have := mul_nonneg (M.lam_nonneg h2 j) hτ
    linarith
  have hv : 0 ≤ fun j => (1 + lam j * τ)⁻¹ := fun j => (inv_pos.2 (hd j)).le
  have hT : Measurable (toLp 2 : (Fin p → ℝ) → EuclideanSpace ℝ (Fin p)) := by
    rw [← MeasurableEquiv.coe_toLp]
    exact MeasurableEquiv.measurable _
  have haff : Measurable fun x : EuclideanSpace ℝ (Fin p) =>
      toLp 2 M.mu0 + StatFoundations.rectCLM H x := by fun_prop
  have hcomp : (toLp 2 ∘ M.toBeta H)
      = (fun x => toLp 2 M.mu0 + StatFoundations.rectCLM H x) ∘ toLp 2 := by
    funext z
    exact WithLp.ofLp_injective 2 (by simp [toBeta])
  have hpi : (Measure.pi fun j => gaussianReal (M.zstar H lam τ j) (condVar lam τ j)).map (toLp 2)
      = multivariateGaussian (toLp 2 (M.zstar H lam τ)) (diagonal fun j => (1 + lam j * τ)⁻¹) :=
    (StatFoundations.multivariateGaussian_diagonal_mean _ hv).symm
  rw [condKernelBeta, Kernel.map_apply _ M.measurable_toBeta,
    Measure.map_map hT M.measurable_toBeta, hcomp, ← Measure.map_map haff hT,
    M.condKernel_eq_pi h2 hτ, hpi,
    StatFoundations.multivariateGaussian_map_affine_rect _ _ (PosSemidef.diagonal hv) H,
    M.cov_eq h1 h2 hτ, ← M.toBeta_zstar h1 h2 hτ]
  congr 1

/-- Lebesgue measure under `z ↦ μ₀ + Hz`. -/
theorem map_toBeta_volume (h1 : Hᴴ * M.P0 * H = 1) :
    (volume : Measure (Fin p → ℝ)).map (M.toBeta H) = ENNReal.ofReal |H.det⁻¹| • volume := by
  have hf : M.toBeta H = (fun x => M.mu0 + x) ∘ H.mulVecLin := by
    funext z
    simp [toBeta]
  rw [hf, ← Measure.map_map (measurable_const_add _)
      (Matrix.mulVecLin H).continuous_of_finiteDimensional.measurable,
    Real.map_matrix_volume_pi_eq_smul_volume_pi (M.det_H_ne_zero h1),
    Measure.map_smul _ (measurable_const_add M.mu0).aemeasurable,
    Measure.IsAddLeftInvariant.map_add_left_eq_self]

/-- **Theorem 1 (exactness of the two-step scheme), as stated.** Drawing `τ`
from the marginal of Proposition 2 and then `β ~ N(m(τ), Q(τ)⁻¹)`
(`condKernelBeta_gaussian`) gives the joint posterior of `(τ, β)`, up to the
constant `|det H|⁻¹`. -/
theorem theorem1_beta (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam) :
    (volume.withDensity fun τ => ENNReal.ofReal (M.margDens H lam τ)) ⊗ₘ M.condKernelBeta H lam
      = ENNReal.ofReal |H.det⁻¹| • volume.withDensity
          fun q : ℝ × (Fin p → ℝ) => ENNReal.ofReal (M.postDens q.1 q.2) := by
  have hΦ : Measurable (Prod.map (id : ℝ → ℝ) (M.toBeta H)) :=
    measurable_id.prodMap M.measurable_toBeta
  have hpost := M.measurable_postDens.ennreal_ofReal
  have hJ : (fun q : ℝ × (Fin p → ℝ) => ENNReal.ofReal (M.jointDens H q.1 q.2))
      = (fun q : ℝ × (Fin p → ℝ) => ENNReal.ofReal (M.postDens q.1 q.2))
        ∘ Prod.map id (M.toBeta H) := by
    funext q
    simp only [Function.comp_apply, Prod.map_fst, Prod.map_snd, id_eq, M.jointDens_eq]
  have hvol : (volume : Measure (ℝ × (Fin p → ℝ))).map (Prod.map id (M.toBeta H))
      = ENNReal.ofReal |H.det⁻¹| • volume := by
    rw [Measure.volume_eq_prod, ← Measure.map_prod_map _ _ measurable_id M.measurable_toBeta,
      Measure.map_id, M.map_toBeta_volume h1, Measure.prod_smul_right]
  rw [condKernelBeta, Measure.compProd_map M.measurable_toBeta, M.theorem1 h1 h2, hJ,
    StatFoundations.map_withDensity_comp hΦ hpost, hvol, withDensity_smul_measure]

/-- **Theorem 1 on the `β` scale, normalized.** Scaling the marginal by `c`
(for example `1/Z`) scales the joint by the same `c`. -/
theorem theorem1_beta_smul (h1 : Hᴴ * M.P0 * H = 1) (h2 : Hᴴ * M.A * H = diagonal lam)
    (c : ℝ≥0∞) :
    (c • volume.withDensity fun τ => ENNReal.ofReal (M.margDens H lam τ))
        ⊗ₘ M.condKernelBeta H lam
      = c • ENNReal.ofReal |H.det⁻¹| • volume.withDensity
          fun q : ℝ × (Fin p → ℝ) => ENNReal.ofReal (M.postDens q.1 q.2) := by
  rw [Measure.compProd_smul_left, M.theorem1_beta h1 h2]

end whitened

end Model

end AcceptReject.IndepNormalGamma
