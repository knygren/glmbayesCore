module

public import StatFoundations.Analysis.LogPartition
public import Mathlib.Analysis.Convex.SpecificFunctions.Basic
public import Mathlib.MeasureTheory.Group.Integral

/-!
# A curvature ceiling bounds the tilted mean map from below

Let `V` be strongly convex (so the tilted family `∝ e^{θᵀx - V(x)}` exists
for every `θ`) and let `K ≻ 0` be a **curvature ceiling**:
`V - ½ xᵀKx` is concave. Then

* `convexOn_logPart_sub_quad`: `θ ↦ log Z(θ) - ½ θᵀK⁻¹θ` is convex;
* `tmean_sub_dot_ge`: the tilted mean map `m(θ) = E_θ X = ∇ log Z(θ)` is
  `K⁻¹`-strongly monotone,
  `(m(a) - m(b))ᵀ(a - b) ≥ (a - b)ᵀK⁻¹(a - b)`.

The second is the Cramér–Rao bound `Cov_θ(X) ⪰ K⁻¹` in integrated form:
`Cov_θ(X) = ∇m(θ)`, so it is the derivative of the inequality along the
segment from `b` to `a`. It is the form in which the bound is used for the
lower bound on the `L²` rate (Core 29, Theorem 3.1(4)), and its proof needs
no derivatives of `V`.

**Proof.** Write `h(x) = ½xᵀKx - V(x)`, convex, and substitute
`x = y + K⁻¹θ`. Then
`θᵀx - V(x) - ½θᵀK⁻¹θ = -½yᵀKy + h(y + K⁻¹θ)`
(`tilt_shift_exponent`), so `log Z(θ) - ½θᵀK⁻¹θ = log ∫ e^{e_θ(y)} dy`
with `e_θ(y)` convex in `θ` for each `y`. The log of the integral of the
exponential of a family convex in `θ` is convex: with `Jθ = ∫ e^{e_θ}`,
convexity of `exp` gives
`e^{e_θ(y) - s log J_a - t log J_b} ≤ s e^{e_a(y)}/J_a + t e^{e_b(y)}/J_b`
for `θ = sa + tb`, and integrating gives `J_θ ≤ J_a^s J_b^t`. Monotonicity
of the gradient of a convex function gives the second statement.

Nothing is assumed.
-/

@[expose] public section

open Set MeasureTheory Filter Matrix

namespace StatFoundations

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- **Completing the square.** For `K` symmetric with `KS = 1`,
`θᵀ(y + Sθ) - ½(y + Sθ)ᵀK(y + Sθ) - ½θᵀSθ = -½yᵀKy`. -/
theorem tilt_shift_exponent {K S : Matrix ι ι ℝ} (hKs : Kᵀ = K) (hKS : K * S = 1)
    (θ y : ι → ℝ) :
    θ ⬝ᵥ (y + S *ᵥ θ) - 1 / 2 * ((y + S *ᵥ θ) ⬝ᵥ (K *ᵥ (y + S *ᵥ θ)))
        - 1 / 2 * (θ ⬝ᵥ (S *ᵥ θ))
      = -(1 / 2 * (y ⬝ᵥ (K *ᵥ y))) := by
  have h1 : K *ᵥ (S *ᵥ θ) = θ := by rw [mulVec_mulVec, hKS, one_mulVec]
  have h2 : (S *ᵥ θ) ⬝ᵥ (K *ᵥ y) = θ ⬝ᵥ y := by
    rw [dotProduct_mulVec, ← mulVec_transpose, hKs, h1]
  simp only [mulVec_add, h1, dotProduct_add, add_dotProduct, h2]
  rw [dotProduct_comm y θ, dotProduct_comm (S *ᵥ θ) θ]
  ring

omit [Fintype ι] [DecidableEq ι] in
theorem transpose_eq_of_posDef {K : Matrix ι ι ℝ} (hK : K.PosDef) : Kᵀ = K := by
  have h := hK.isHermitian.eq
  rwa [conjTranspose_eq_transpose_of_trivial] at h

/-- The shifted exponent `e_θ(y) = θᵀ(y + Sθ) - V(y + Sθ) - ½θᵀSθ`. -/
noncomputable def shiftExp (V : (ι → ℝ) → ℝ) (S : Matrix ι ι ℝ) (θ y : ι → ℝ) : ℝ :=
  θ ⬝ᵥ (y + S *ᵥ θ) - V (y + S *ᵥ θ) - 1 / 2 * (θ ⬝ᵥ (S *ᵥ θ))

/-- `J(θ) = ∫ e^{e_θ(y)} dy`. -/
noncomputable def shiftPart (V : (ι → ℝ) → ℝ) (S : Matrix ι ι ℝ) (θ : ι → ℝ) : ℝ :=
  ∫ y, Real.exp (shiftExp V S θ y)

section

variable {K' : Matrix ι ι ℝ} {V : (ι → ℝ) → ℝ}

theorem integrable_exp_shiftExp (hK' : K'.PosDef) (hV : StrongConvexWith K' V)
    (S : Matrix ι ι ℝ) (θ : ι → ℝ) : Integrable fun y => Real.exp (shiftExp V S θ y) := by
  have h := ((integrable_exp_tilt hK' hV θ).comp_add_right (S *ᵥ θ)).const_mul
    (Real.exp (-(1 / 2 * (θ ⬝ᵥ (S *ᵥ θ)))))
  refine h.congr (ae_of_all _ fun y => ?_)
  simp only [shiftExp]
  rw [← Real.exp_add]
  congr 1
  ring

omit [DecidableEq ι] in
theorem partZ_eq_shift (S : Matrix ι ι ℝ) (θ : ι → ℝ) :
    partZ V θ = Real.exp (1 / 2 * (θ ⬝ᵥ (S *ᵥ θ))) * shiftPart V S θ := by
  have hsh := integral_add_right_eq_self (μ := (volume : Measure (ι → ℝ)))
    (fun x => Real.exp (θ ⬝ᵥ x - V x)) (S *ᵥ θ)
  rw [partZ, ← hsh, shiftPart, ← integral_const_mul]
  refine integral_congr_ae (ae_of_all _ fun y => ?_)
  simp only [shiftExp]
  rw [← Real.exp_add]
  congr 1
  ring

theorem shiftPart_pos (hK' : K'.PosDef) (hV : StrongConvexWith K' V) (S : Matrix ι ι ℝ)
    (θ : ι → ℝ) : 0 < shiftPart V S θ := by
  have h := partZ_pos hK' hV θ
  rw [partZ_eq_shift S θ] at h
  by_contra hle
  push Not at hle
  have := Real.exp_pos (1 / 2 * (θ ⬝ᵥ (S *ᵥ θ)))
  nlinarith

theorem logPart_sub_quad_eq (hK' : K'.PosDef) (hV : StrongConvexWith K' V)
    (S : Matrix ι ι ℝ) (θ : ι → ℝ) :
    logPart V θ - 1 / 2 * (θ ⬝ᵥ (S *ᵥ θ)) = Real.log (shiftPart V S θ) := by
  rw [logPart, partZ_eq_shift S θ, Real.log_mul (Real.exp_pos _).ne'
    (shiftPart_pos hK' hV S θ).ne', Real.log_exp]
  ring

/-- **Log-convexity in the shift.** -/
theorem convexOn_logPart_sub_quad (hK' : K'.PosDef) (hV : StrongConvexWith K' V)
    {K : Matrix ι ι ℝ} (hK : K.PosDef)
    (hUB : ConcaveOn ℝ univ fun x => V x - 1 / 2 * (x ⬝ᵥ (K *ᵥ x))) :
    ConvexOn ℝ univ fun θ => logPart V θ - 1 / 2 * (θ ⬝ᵥ (K⁻¹ *ᵥ θ)) := by
  set S := K⁻¹ with hS
  have hKs : Kᵀ = K := transpose_eq_of_posDef hK
  have hKS : K * S = 1 := mul_nonsing_inv K ((isUnit_iff_isUnit_det _).1 hK.isUnit)
  set c : (ι → ℝ) → ℝ := fun x => V x - 1 / 2 * (x ⬝ᵥ (K *ᵥ x)) with hc
  -- `e_θ(y) = -½yᵀKy - c(y + Sθ)`
  have he : ∀ θ y, shiftExp V S θ y = -(1 / 2 * (y ⬝ᵥ (K *ᵥ y))) - c (y + S *ᵥ θ) := by
    intro θ y
    have h := tilt_shift_exponent hKs hKS θ y
    simp only [shiftExp, hc]
    linarith
  refine ⟨convex_univ, fun a _ b _ s t hs ht hst => ?_⟩
  simp only [smul_eq_mul]
  rw [logPart_sub_quad_eq hK' hV S, logPart_sub_quad_eq hK' hV S,
    logPart_sub_quad_eq hK' hV S]
  set θ := s • a + t • b with hθ
  set Ja := shiftPart V S a
  set Jb := shiftPart V S b
  have hJa := shiftPart_pos hK' hV S a
  have hJb := shiftPart_pos hK' hV S b
  have hJθ := shiftPart_pos hK' hV S θ
  -- pointwise convexity of the exponent
  have hpt : ∀ y, shiftExp V S θ y ≤ s * shiftExp V S a y + t * shiftExp V S b y := by
    intro y
    rw [he, he, he]
    have hz : y + S *ᵥ θ = s • (y + S *ᵥ a) + t • (y + S *ᵥ b) := by
      rw [hθ, mulVec_add, mulVec_smul, mulVec_smul]
      calc y + (s • (S *ᵥ a) + t • (S *ᵥ b))
          = (s + t) • y + (s • (S *ᵥ a) + t • (S *ᵥ b)) := by rw [hst, one_smul]
        _ = s • (y + S *ᵥ a) + t • (y + S *ᵥ b) := by module
    have hcc := hUB.2 (mem_univ (y + S *ᵥ a)) (mem_univ (y + S *ᵥ b)) hs ht hst
    simp only [smul_eq_mul] at hcc
    rw [hz]
    have : c (s • (y + S *ᵥ a) + t • (y + S *ᵥ b))
        ≥ s * c (y + S *ᵥ a) + t * c (y + S *ᵥ b) := hcc
    have hq : -(1 / 2 * (y ⬝ᵥ (K *ᵥ y)))
        = s * -(1 / 2 * (y ⬝ᵥ (K *ᵥ y))) + t * -(1 / 2 * (y ⬝ᵥ (K *ᵥ y))) := by
      rw [← add_mul, hst, one_mul]
    linarith
  set LA := Real.log Ja
  set LB := Real.log Jb
  have hexp : ∀ y, Real.exp (shiftExp V S θ y) * Real.exp (-(s * LA + t * LB))
      ≤ s * (Real.exp (shiftExp V S a y) * Ja⁻¹) + t * (Real.exp (shiftExp V S b y) * Jb⁻¹) := by
    intro y
    rw [← Real.exp_add]
    have e1 : Real.exp (shiftExp V S a y) * Ja⁻¹ = Real.exp (shiftExp V S a y - LA) := by
      rw [Real.exp_sub, Real.exp_log hJa, div_eq_mul_inv]
    have e2 : Real.exp (shiftExp V S b y) * Jb⁻¹ = Real.exp (shiftExp V S b y - LB) := by
      rw [Real.exp_sub, Real.exp_log hJb, div_eq_mul_inv]
    rw [e1, e2]
    calc Real.exp (shiftExp V S θ y + -(s * LA + t * LB))
        ≤ Real.exp (s * (shiftExp V S a y - LA) + t * (shiftExp V S b y - LB)) := by
          rw [Real.exp_le_exp]; nlinarith [hpt y]
      _ ≤ s * Real.exp (shiftExp V S a y - LA) + t * Real.exp (shiftExp V S b y - LB) := by
          have h := convexOn_exp.2 (mem_univ (shiftExp V S a y - LA))
            (mem_univ (shiftExp V S b y - LB)) hs ht hst
          simpa only [smul_eq_mul] using h
  have iθ := integrable_exp_shiftExp hK' hV S θ
  have ia := integrable_exp_shiftExp hK' hV S a
  have ib := integrable_exp_shiftExp hK' hV S b
  have iA : Integrable fun y => s * (Real.exp (shiftExp V S a y) * Ja⁻¹) :=
    (ia.mul_const Ja⁻¹).const_mul s
  have iB : Integrable fun y => t * (Real.exp (shiftExp V S b y) * Jb⁻¹) :=
    (ib.mul_const Jb⁻¹).const_mul t
  have iAB : Integrable fun y => s * (Real.exp (shiftExp V S a y) * Ja⁻¹)
      + t * (Real.exp (shiftExp V S b y) * Jb⁻¹) := iA.add iB
  have iθ' : Integrable fun y => Real.exp (shiftExp V S θ y) * Real.exp (-(s * LA + t * LB)) :=
    iθ.mul_const _
  have hint := integral_mono iθ' iAB hexp
  rw [integral_mul_const, integral_add iA iB, integral_const_mul, integral_const_mul,
    integral_mul_const, integral_mul_const] at hint
  have hJa' : (∫ y, Real.exp (shiftExp V S a y)) = Ja := rfl
  have hJb' : (∫ y, Real.exp (shiftExp V S b y)) = Jb := rfl
  have hJθ' : (∫ y, Real.exp (shiftExp V S θ y)) = shiftPart V S θ := rfl
  rw [hJa', hJb', hJθ', mul_inv_cancel₀ hJa.ne', mul_inv_cancel₀ hJb.ne', mul_one, mul_one,
    hst] at hint
  -- `J_θ e^{-(s LA + t LB)} ≤ 1`
  have hle : shiftPart V S θ ≤ Real.exp (s * LA + t * LB) := by
    have h2 : shiftPart V S θ * Real.exp (-(s * LA + t * LB)) * Real.exp (s * LA + t * LB)
        = shiftPart V S θ := by
      rw [mul_assoc, ← Real.exp_add, neg_add_cancel, Real.exp_zero, mul_one]
    have h3 := mul_le_mul_of_nonneg_right hint (Real.exp_pos (s * LA + t * LB)).le
    rw [h2, one_mul] at h3
    exact h3
  exact (Real.log_le_iff_le_exp hJθ).mpr hle

end

variable {K' : Matrix ι ι ℝ} {V : (ι → ℝ) → ℝ}

/-- Linear functionals are integrable under every tilted law. -/
theorem integrable_dot_gibbs (hK' : K'.PosDef) (hV : StrongConvexWith K' V) (θ a : ι → ℝ) :
    Integrable (fun x => a ⬝ᵥ x) (gibbs fun x => V x - θ ⬝ᵥ x) := by
  have hUm : Measurable fun x => V x - θ ⬝ᵥ x := (hV.tilt θ).continuous.measurable
  have hZ0 := gibbsNorm_ne_zero hUm
  unfold gibbs
  rw [integrable_withDensity_iff_integrable_smul' (measurable_gibbsDens hUm)
    (ae_of_all _ fun x => ENNReal.div_lt_top ENNReal.ofReal_ne_top hZ0)]
  refine ((integrable_dot_mul_tilt hK' hV θ a).mul_const
    (gibbsNorm fun x => V x - θ ⬝ᵥ x)⁻¹.toReal).congr (ae_of_all _ fun x => ?_)
  simp only [smul_eq_mul, gibbsDens_eq, ENNReal.toReal_mul, ENNReal.toReal_ofReal,
    Real.exp_nonneg]
  rw [neg_sub]
  ring

/-- **The tilted mean map is `K⁻¹`-strongly monotone** (Cramér–Rao in
integrated form): under a curvature ceiling `K`,
`(a - b)ᵀK⁻¹(a - b) ≤ (m(a) - m(b))ᵀ(a - b)`. -/
theorem tmean_sub_dot_ge (hK' : K'.PosDef) (hV : StrongConvexWith K' V)
    {K : Matrix ι ι ℝ} (hK : K.PosDef)
    (hUB : ConcaveOn ℝ univ fun x => V x - 1 / 2 * (x ⬝ᵥ (K *ᵥ x))) (a b : ι → ℝ) :
    (a - b) ⬝ᵥ (K⁻¹ *ᵥ (a - b)) ≤ (tmean V a - tmean V b) ⬝ᵥ (a - b) := by
  set S := K⁻¹ with hS
  have hSt : Sᵀ = S := by rw [hS, transpose_nonsing_inv, transpose_eq_of_posDef hK]
  set ψ : (ι → ℝ) → ℝ := fun θ => logPart V θ - 1 / 2 * (θ ⬝ᵥ (S *ᵥ θ)) with hψ
  have hψc : ConvexOn ℝ univ ψ := convexOn_logPart_sub_quad hK' hV hK hUB
  have hgrad : ∀ θ, HasFDerivAt ψ (dotL (tmean V θ - S *ᵥ θ)) θ := by
    intro θ
    have h1 := hasFDerivAt_logPart hK' hV θ
    have h2 := (hasFDerivAt_quad S θ).const_mul (1 / 2 : ℝ)
    refine (h1.sub h2).congr_fderiv ?_
    refine ContinuousLinearMap.ext fun v => ?_
    simp only [FunLike.coe_sub, FunLike.coe_smul, Pi.sub_apply, Pi.smul_apply, dotL_apply,
      smul_eq_mul, sub_dotProduct, add_dotProduct, hSt]
    ring
  have h1 := dirDeriv_ge hψc b a
  have h2 := dirDeriv_ge hψc a b
  rw [dirDeriv_eq_of_hasFDerivAt (hgrad a), dotL_apply] at h1
  rw [dirDeriv_eq_of_hasFDerivAt (hgrad b), dotL_apply] at h2
  have e1 : (tmean V b - S *ᵥ b) ⬝ᵥ (b - a) = -((tmean V b - S *ᵥ b) ⬝ᵥ (a - b)) := by
    rw [← neg_sub a b, dotProduct_neg]
  rw [e1] at h2
  have e2 : (tmean V a - S *ᵥ a) ⬝ᵥ (a - b) - (tmean V b - S *ᵥ b) ⬝ᵥ (a - b)
      = (tmean V a - tmean V b) ⬝ᵥ (a - b) - (a - b) ⬝ᵥ (S *ᵥ (a - b)) := by
    rw [← sub_dotProduct, mulVec_sub, dotProduct_comm (a - b) (S *ᵥ a - S *ᵥ b),
      ← sub_dotProduct]
    congr 1
    abel
  linarith

end StatFoundations
