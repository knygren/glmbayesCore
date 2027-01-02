module

public import TwoBlockGibbs.LogConcaveGroups.Certificate
public import TwoBlockGibbs.LogConcaveGroups.GeneralCoupling
public import StatFoundations.Analysis.LogPartitionLower

/-!
# Core 29, Lemmas A.6(2) and A.7(3): the Cramér–Rao lower bounds

With `K_i^hi = C_{i,max} + Ψᵢ⁻¹` (Definition 2.10):

* **Lemma A.6(2)** (`lemma_A6_2`). Under LC and UB,
  `Cov(βᵢ | γ) ⪰ (K_i^hi)⁻¹`. Stated here in integrated form: the
  conditional-mean map `γ ↦ E[βᵢ | γ]`, a function of `θᵢ = Aᵢγ`, satisfies
  `(E[βᵢ | γ] - E[βᵢ | γ'])ᵀAᵢ(γ - γ') ≥ ‖Aᵢ(γ - γ')‖²_{(K_i^hi)⁻¹}`.
  Since `Cov(βᵢ | γ) = ∇_θ E_θ[βᵢ]` (Lemma A.7(1)), the covariance form is
  this inequality's derivative along the segment.
* **Lemma A.7(3)** (`lemma_A7_3`). Under LC and UB, `R(γ) ⪰ R_lo`, with
  `R_lo = M(C_max) = Σᵢ Aᵢᵀ(K_i^hi)⁻¹Aᵢ`. Integrated form:
  `(γ - γ')ᵀ Σᵢ Aᵢᵀ(E[βᵢ | γ] - E[βᵢ | γ']) ≥ (γ - γ')ᵀ R_lo (γ - γ')`.
  Since `R(γ) = ∇_γ Σᵢ AᵢᵀE[βᵢ | γ]`, the matrix form is again the
  derivative.

The integrated forms are what the lower bound on the `L²` rate uses
(Theorem 3.1(4)). The proof is not the score argument of Core 29-S01 but a
convexity argument (`StatFoundations.tmean_sub_dot_ge`): under UB,
`θ ↦ log Z(θ) - ½θᵀ(K^hi)⁻¹θ` is convex. It needs neither LB nor
Lemma 2.8.
-/

@[expose] public section

open Matrix MeasureTheory StatFoundations

namespace TwoBlockGibbs.LogConcaveGroups

namespace Model

variable {J p q : ℕ} (M : Model J p q) {Cmin Cmax : Fin J → Matrix (Fin q) (Fin q) ℝ}

/-- `K_i^hi = C_{i,max} + Ψᵢ⁻¹`. -/
noncomputable def Khi (Cmax : Fin J → Matrix (Fin q) (Fin q) ℝ) (i : Fin J) :
    Matrix (Fin q) (Fin q) ℝ :=
  Cmax i + (M.Psi i)⁻¹

theorem Khi_posDef (hUB : M.UB Cmin Cmax) (i : Fin J) : (M.Khi Cmax i).PosDef :=
  Matrix.PosDef.posSemidef_add (hUB i).1.1 (M.Psi_posDef i).inv

/-- Under UB, `K_i^hi` is a curvature ceiling for `Vᵢ`: `Vᵢ - ½bᵀK_i^hi b` is
concave. -/
theorem Vpot_ceiling (hUB : M.UB Cmin Cmax) (i : Fin J) :
    ConcaveOn ℝ Set.univ fun b => M.Vpot i b - 1 / 2 * (b ⬝ᵥ (M.Khi Cmax i *ᵥ b)) := by
  refine (hUB i).1.2.neg.congr fun b _ => ?_
  simp only [Pi.neg_apply, Vpot, Khi, add_mulVec, dotProduct_add]
  ring

/-- **Core 29, Lemma A.6(2), integrated form.** -/
theorem lemma_A6_2 (hLC : M.LC) (hUB : M.UB Cmin Cmax) (i : Fin J) (γ γ' : Fin p → ℝ) :
    (M.A i *ᵥ (γ - γ')) ⬝ᵥ ((M.Khi Cmax i)⁻¹ *ᵥ (M.A i *ᵥ (γ - γ')))
      ≤ (M.condMean i γ - M.condMean i γ') ⬝ᵥ (M.A i *ᵥ (γ - γ')) := by
  rw [M.condMean_eq hLC i γ, M.condMean_eq hLC i γ', mulVec_sub]
  exact tmean_sub_dot_ge (M.Psi_posDef i).inv (M.Vpot_strongConvex_Psi hLC i)
    (M.Khi_posDef hUB i) (M.Vpot_ceiling hUB i) _ _

/-- The drift numerator `Σᵢ Aᵢᵀ E[βᵢ | γ]`. -/
noncomputable def driftSum (γ : Fin p → ℝ) : Fin p → ℝ := ∑ i, (M.A i)ᵀ *ᵥ M.condMean i γ

/-- **Core 29, Lemma A.7(3), integrated form.** `R ⪰ R_lo = M(C_max)`. -/
theorem lemma_A7_3 (hLC : M.LC) (hUB : M.UB Cmin Cmax) (γ γ' : Fin p → ℝ) :
    (γ - γ') ⬝ᵥ (M.Mmat Cmax *ᵥ (γ - γ'))
      ≤ (γ - γ') ⬝ᵥ (M.driftSum γ - M.driftSum γ') := by
  rw [M.quad_Mmat, driftSum, driftSum, ← Finset.sum_sub_distrib, dotProduct_sum]
  refine Finset.sum_le_sum fun i _ => ?_
  rw [← mulVec_sub, show (γ - γ') ⬝ᵥ ((M.A i)ᵀ *ᵥ (M.condMean i γ - M.condMean i γ'))
      = (M.A i *ᵥ (γ - γ')) ⬝ᵥ (M.condMean i γ - M.condMean i γ') by
    rw [dotProduct_mulVec, vecMul_transpose]]
  exact (M.lemma_A6_2 hLC hUB i γ γ').trans_eq (dotProduct_comm _ _)

end Model

end TwoBlockGibbs.LogConcaveGroups
