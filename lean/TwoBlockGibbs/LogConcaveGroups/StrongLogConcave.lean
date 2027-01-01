module

public import TwoBlockGibbs.LogConcaveGroups.Kernel
public import TwoBlockGibbs.LogConcaveGroups.Rate

/-!
# Core 29: curvature floors of the ridge, and the block-1 conditionals

Round 3a. Notation as in Core 29, Section 2 and Appendix A.2.

**Lemma 2.9 (curvature bounds for the ridge-modified likelihood).** For
`ω ∈ [0, 1]`, `ℓ` concave with curvature floor `C_min`, and `C^Q ⪰ 0`:

1. `ℓ^ω` is concave and has the curvature floor
   `C^ω_min = (1 - ω)C_min + ωC^Q ⪰ ωC^Q` (`lemma2_9_floor`,
   `lemma2_9_floor_ge`);
2. if `C_max` is a curvature ceiling for `ℓ`, then `(1 - ω)C_max + ωC^Q` is a
   curvature ceiling for `ℓ^ω` (`lemma2_9_ceiling`).

Core 29 derives `C^Q ⪰ 0` from `C^Q = -∇²ℓ(m)` and the concavity of `ℓ`.
Here `C^Q` is data (as in `ridgeEll`), so `C^Q ⪰ 0` is a hypothesis. The
key step is that `T_m(b) + ½ bᵀC^Q b` is affine (`taylorQuad_add_quad`),
which needs no symmetry of `C^Q`.

For the model: `Model.ridge` is the ridge-modified model (each `ℓᵢ`
replaced by `ℓᵢ^ω`, everything else unchanged), it satisfies LC and LB with
the floors `C^ω_{i,min}` (`ridge_LC`, `ridge_LB`), and its `ρ_hi` is at most
`ρ^G(ωC^Q)` (`lemma2_9_rhoHi`), because `ρ^G` is non-increasing in the
floors (`rhoG_antitone`, which generalizes Corollary 4.2).

**Lemma A.5 (tilt representation).** With
`Vᵢ(b) = -ℓᵢ(b) + ½ bᵀΨᵢ⁻¹b` (`Model.Vpot`),
`e^{ℓᵢ(b)} φ(b; Hᵢγ, Ψᵢ) ∝ exp{θᵢᵀb - Vᵢ(b)}` with `θᵢ = Aᵢγ`
(`lemma_A5`; the factor free of `b` is explicit). Under LC, `Vᵢ` is
`Ψᵢ⁻¹`-strongly convex (`Vpot_strongConvex_Psi`); under LC and LB it is
`K_i^lo = C_{i,min} + Ψᵢ⁻¹`-strongly convex (`Vpot_strongConvex`). So each
block-1 conditional density is in `SLC(K_i^lo)` (`condDensU_slc`), the form
that Lemma A.1 and Saumard and Wellner's Theorem 3.8 take.

Nothing is assumed.
-/

@[expose] public section

open Matrix StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

/-! ### Lemma 2.9 -/

section Ridge

variable {q : ℕ}

/-- `T_m(b) + ½ bᵀC^Q b` is affine in `b`. -/
lemma taylorQuad_add_quad (ℓm : ℝ) (m g : Fin q → ℝ) (CQ : Matrix (Fin q) (Fin q) ℝ)
    (b : Fin q → ℝ) :
    taylorQuad ℓm m g CQ b + 1 / 2 * (b ⬝ᵥ (CQ *ᵥ b))
      = (ℓm - g ⬝ᵥ m - 1 / 2 * (m ⬝ᵥ (CQ *ᵥ m)))
        + (g + (1 / 2 : ℝ) • (CQ *ᵥ m) + (1 / 2 : ℝ) • (m ᵥ* CQ)) ⬝ᵥ b := by
  unfold taylorQuad
  simp only [mulVec_sub, dotProduct_sub, sub_dotProduct, add_dotProduct, smul_dotProduct,
    smul_eq_mul]
  rw [dotProduct_comm (CQ *ᵥ m) b, ← Matrix.dotProduct_mulVec m CQ b]
  ring

lemma convexOn_affine (c : ℝ) (w : Fin q → ℝ) :
    ConvexOn ℝ Set.univ fun b : Fin q → ℝ => c + w ⬝ᵥ b :=
  (convexOn_const c convex_univ).add (convexOn_dotProduct w)

lemma concaveOn_affine (c : ℝ) (w : Fin q → ℝ) :
    ConcaveOn ℝ Set.univ fun b : Fin q → ℝ => c + w ⬝ᵥ b :=
  (concaveOn_const c convex_univ).add (concaveOn_dotProduct w)

/-- If `f + ½ bᵀCb` is concave and `C ⪰ 0`, then `f` is concave. -/
lemma concaveOn_of_add_quad {f : (Fin q → ℝ) → ℝ} {C : Matrix (Fin q) (Fin q) ℝ}
    (hC : C.PosSemidef) (hf : ConcaveOn ℝ Set.univ fun b => f b + 1 / 2 * (b ⬝ᵥ (C *ᵥ b))) :
    ConcaveOn ℝ Set.univ f := by
  refine (hf.add ((convexOn_quadForm hC).smul (by norm_num : (0 : ℝ) ≤ 1 / 2)).neg).congr
    fun b _ => ?_
  simp only [Pi.add_apply, Pi.neg_apply, smul_eq_mul]
  ring

/-- `ℓ^ω + ½ bᵀ((1 - ω)C + ωC^Q)b = (1 - ω)(ℓ + ½ bᵀCb) + ω(T_m + ½ bᵀC^Q b)`. -/
lemma ridgeEll_add_quad (ω : ℝ) (ℓ : (Fin q → ℝ) → ℝ) (m g : Fin q → ℝ)
    (CQ C : Matrix (Fin q) (Fin q) ℝ) (b : Fin q → ℝ) :
    ridgeEll ω ℓ m g CQ b + 1 / 2 * (b ⬝ᵥ (((1 - ω) • C + ω • CQ) *ᵥ b))
      = (1 - ω) * (ℓ b + 1 / 2 * (b ⬝ᵥ (C *ᵥ b)))
        + ω * (taylorQuad (ℓ m) m g CQ b + 1 / 2 * (b ⬝ᵥ (CQ *ᵥ b))) := by
  unfold ridgeEll
  simp only [add_mulVec, smul_mulVec, dotProduct_add, dotProduct_smul, smul_eq_mul]
  ring

lemma concaveOn_taylorQuad_add_quad (ℓm : ℝ) (m g : Fin q → ℝ) (CQ : Matrix (Fin q) (Fin q) ℝ) :
    ConcaveOn ℝ Set.univ fun b => taylorQuad ℓm m g CQ b + 1 / 2 * (b ⬝ᵥ (CQ *ᵥ b)) :=
  (concaveOn_affine _ _).congr fun b _ => (taylorQuad_add_quad ℓm m g CQ b).symm

lemma convexOn_taylorQuad_add_quad (ℓm : ℝ) (m g : Fin q → ℝ) (CQ : Matrix (Fin q) (Fin q) ℝ) :
    ConvexOn ℝ Set.univ fun b => taylorQuad ℓm m g CQ b + 1 / 2 * (b ⬝ᵥ (CQ *ᵥ b)) :=
  (convexOn_affine _ _).congr fun b _ => (taylorQuad_add_quad ℓm m g CQ b).symm

/-- **Lemma 2.9 (1).** For `ω ∈ [0, 1]`, a floor `C` of `ℓ` and `C^Q ⪰ 0`,
`ℓ^ω` is concave and `(1 - ω)C + ωC^Q` is a curvature floor for it. -/
theorem lemma2_9_floor {ω : ℝ} (hω0 : 0 ≤ ω) (hω1 : ω ≤ 1) {ℓ : (Fin q → ℝ) → ℝ}
    {C : Matrix (Fin q) (Fin q) ℝ} (hC : CurvFloor C ℓ) (m g : Fin q → ℝ)
    {CQ : Matrix (Fin q) (Fin q) ℝ} (hCQ : CQ.PosSemidef) :
    ConcaveOn ℝ Set.univ (ridgeEll ω ℓ m g CQ)
      ∧ CurvFloor ((1 - ω) • C + ω • CQ) (ridgeEll ω ℓ m g CQ) := by
  have h1 : 0 ≤ 1 - ω := by linarith
  have hPSD : ((1 - ω) • C + ω • CQ).PosSemidef := (hC.1.smul h1).add (hCQ.smul hω0)
  have hF : ConcaveOn ℝ Set.univ fun b =>
      ridgeEll ω ℓ m g CQ b + 1 / 2 * (b ⬝ᵥ (((1 - ω) • C + ω • CQ) *ᵥ b)) := by
    refine ((hC.2.smul h1).add ((concaveOn_taylorQuad_add_quad (ℓ m) m g CQ).smul hω0)).congr
      fun b _ => ?_
    simp only [Pi.add_apply, smul_eq_mul, ridgeEll_add_quad]
  exact ⟨concaveOn_of_add_quad hPSD hF, hPSD, hF⟩

/-- **Lemma 2.9 (1).** `C^ω_min ⪰ ωC^Q`. -/
theorem lemma2_9_floor_ge {ω : ℝ} (hω1 : ω ≤ 1) {C CQ : Matrix (Fin q) (Fin q) ℝ}
    (hC : C.PosSemidef) : ((1 - ω) • C + ω • CQ - ω • CQ).PosSemidef := by
  rw [add_sub_cancel_right]
  exact hC.smul (by linarith)

/-- **Lemma 2.9 (2).** If `C` is a curvature ceiling for `ℓ` and `C^Q ⪰ 0`,
then `(1 - ω)C + ωC^Q` is a curvature ceiling for `ℓ^ω`. -/
theorem lemma2_9_ceiling {ω : ℝ} (hω0 : 0 ≤ ω) (hω1 : ω ≤ 1) {ℓ : (Fin q → ℝ) → ℝ}
    {C : Matrix (Fin q) (Fin q) ℝ} (hC : CurvCeiling C ℓ) (m g : Fin q → ℝ)
    {CQ : Matrix (Fin q) (Fin q) ℝ} (hCQ : CQ.PosSemidef) :
    CurvCeiling ((1 - ω) • C + ω • CQ) (ridgeEll ω ℓ m g CQ) := by
  have h1 : 0 ≤ 1 - ω := by linarith
  refine ⟨(hC.1.smul h1).add (hCQ.smul hω0),
    ((hC.2.smul h1).add ((convexOn_taylorQuad_add_quad (ℓ m) m g CQ).smul hω0)).congr
      fun b _ => ?_⟩
  simp only [Pi.add_apply, smul_eq_mul, ridgeEll_add_quad]

end Ridge

namespace Model

variable {J p q : ℕ} (M : Model J p q)

/-! ### `ρ^G` is non-increasing in the floors -/

/-- `M(C) ⪯ M(C')` for `C ⪰ C' ⪰ 0`. -/
theorem Mmat_antitone {C C' : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hC' : ∀ i, (C' i).PosSemidef) (h : ∀ i, (C i - C' i).PosSemidef) :
    (M.Mmat C' - M.Mmat C).PosSemidef := by
  rw [Mmat, Mmat, ← Finset.sum_sub_distrib]
  refine posSemidef_sum _ fun i _ => ?_
  rw [← Matrix.sub_mul, ← Matrix.mul_sub]
  refine conj_posSemidef (StatFoundations.inv_sub_inv_posSemidef
    (Matrix.PosDef.posSemidef_add (hC' i) (M.Psi_posDef i).inv) ?_) _
  rw [add_sub_add_right_eq_sub]
  exact h i

/-- **`ρ^G` is non-increasing in the floors:** `ρ^G(C) ≤ ρ^G(C')` for
`C ⪰ C' ⪰ 0`. With `C' = 0` this is Corollary 4.2. -/
theorem rhoG_antitone {C C' : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hC' : ∀ i, (C' i).PosSemidef) (h : ∀ i, (C i - C' i).PosSemidef) :
    M.rhoG C ≤ M.rhoG C' := by
  refine le_csInf ?_ ?_
  · exact ⟨1, zero_le_one, M.one_mem hC'⟩
  rintro ρ ⟨hρ, hρ'⟩
  apply M.rhoG_le hρ
  have h' := hρ'.add (M.Mmat_antitone hC' h)
  rwa [sub_add_sub_cancel] at h'

/-! ### The ridge-modified model -/

/-- **The ridge-modified model (Definition 2.1)**: each `ℓᵢ` replaced by
`ℓᵢ^ω`, with reference points `mᵢ`, gradients `gᵢ` and curvatures `C_i^Q`. -/
noncomputable def ridge (ω : ℝ) (m g : Fin J → Fin q → ℝ)
    (CQ : Fin J → Matrix (Fin q) (Fin q) ℝ) : Model J p q :=
  { M with ell := fun i => ridgeEll ω (M.ell i) (m i) (g i) (CQ i) }

/-- The floors `C^ω_{i,min} = (1 - ω)C_{i,min} + ωC_i^Q`. -/
noncomputable def ridgeFloor (ω : ℝ) (Cmin CQ : Fin J → Matrix (Fin q) (Fin q) ℝ) :
    Fin J → Matrix (Fin q) (Fin q) ℝ :=
  fun i => (1 - ω) • Cmin i + ω • CQ i

theorem ridge_rhoG (ω : ℝ) (m g : Fin J → Fin q → ℝ)
    (CQ C : Fin J → Matrix (Fin q) (Fin q) ℝ) : (M.ridge ω m g CQ).rhoG C = M.rhoG C := rfl

/-- **Lemma 2.9 for the model**: the ridge model satisfies LC. -/
theorem ridge_LC {ω : ℝ} (hω0 : 0 ≤ ω) (hω1 : ω ≤ 1) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) (m g : Fin J → Fin q → ℝ) {CQ : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hCQ : ∀ i, (CQ i).PosSemidef) : (M.ridge ω m g CQ).LC :=
  fun i => (lemma2_9_floor hω0 hω1 (hLB i) (m i) (g i) (hCQ i)).1

/-- **Lemma 2.9 for the model**: the ridge model satisfies LB with the
floors `C^ω_{i,min}`. -/
theorem ridge_LB {ω : ℝ} (hω0 : 0 ≤ ω) (hω1 : ω ≤ 1) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) (m g : Fin J → Fin q → ℝ) {CQ : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hCQ : ∀ i, (CQ i).PosSemidef) : (M.ridge ω m g CQ).LB (ridgeFloor ω Cmin CQ) :=
  fun i => (lemma2_9_floor hω0 hω1 (hLB i) (m i) (g i) (hCQ i)).2

/-- **Lemma 2.9: the rate of the ridge sampler.** `ρ_hi ≤ ρ^G(ωC^Q)` for the
ridge model with floors `C^ω_{i,min}`, whether or not `ℓᵢ` has a ceiling. -/
theorem lemma2_9_rhoHi {ω : ℝ} (hω0 : 0 ≤ ω) (hω1 : ω ≤ 1)
    {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hCmin : ∀ i, (Cmin i).PosSemidef)
    (m g : Fin J → Fin q → ℝ) {CQ : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hCQ : ∀ i, (CQ i).PosSemidef) :
    (M.ridge ω m g CQ).rhoHi (ridgeFloor ω Cmin CQ) ≤ M.rhoG fun i => ω • CQ i := by
  rw [rhoHi, ridge_rhoG]
  exact M.rhoG_antitone (fun i => (hCQ i).smul hω0) fun i => lemma2_9_floor_ge hω1 (hCmin i)

/-! ### Lemma A.5 -/

/-- The block-1 potential `Vᵢ(b) = -ℓᵢ(b) + ½ bᵀΨᵢ⁻¹b`. -/
noncomputable def Vpot (i : Fin J) (b : Fin q → ℝ) : ℝ :=
  -M.ell i b + 1 / 2 * (b ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ b))

/-- `K_i^lo = C_{i,min} + Ψᵢ⁻¹`. -/
noncomputable def Klo (Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ) (i : Fin J) :
    Matrix (Fin q) (Fin q) ℝ :=
  Cmin i + (M.Psi i)⁻¹

lemma A_mulVec (i : Fin J) (γ : Fin p → ℝ) :
    M.A i *ᵥ γ = (M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ) := by
  rw [A, ← Matrix.mulVec_mulVec]

lemma sym_dot (i : Fin J) (x y : Fin q → ℝ) :
    x ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ y) = ((M.Psi i)⁻¹ *ᵥ x) ⬝ᵥ y := by
  rw [Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, M.Psi_inv_transpose i]

/-- The exponent of the block-1 density, expanded:
`ℓᵢ(b) - ½(b - Hᵢγ)ᵀΨᵢ⁻¹(b - Hᵢγ) = -½(Hᵢγ)ᵀΨᵢ⁻¹(Hᵢγ) + θᵢᵀb - Vᵢ(b)`. -/
lemma condDensU_exponent (i : Fin J) (γ : Fin p → ℝ) (b : Fin q → ℝ) :
    M.ell i b - 1 / 2 * ((b - M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (b - M.H i *ᵥ γ)))
      = -(1 / 2) * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))
        + ((M.A i *ᵥ γ) ⬝ᵥ b - M.Vpot i b) := by
  rw [M.A_mulVec]
  unfold Vpot
  simp only [mulVec_sub, dotProduct_sub, sub_dotProduct]
  rw [dotProduct_comm b ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)), M.sym_dot i (M.H i *ᵥ γ) b]
  ring

/-- **Lemma A.5 (tilt representation).** `e^{ℓᵢ(b)} φ(b; Hᵢγ, Ψᵢ)`, up to
the Gaussian constant, is `c(γ) · exp{θᵢᵀb - Vᵢ(b)}` with `θᵢ = Aᵢγ` and
`c(γ) = exp{-½(Hᵢγ)ᵀΨᵢ⁻¹(Hᵢγ)}` free of `b`. -/
theorem lemma_A5 (i : Fin J) (γ : Fin p → ℝ) (b : Fin q → ℝ) :
    M.condDensU i γ b
      = ENNReal.ofReal (Real.exp (-(1 / 2) * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ)))))
        * ENNReal.ofReal (Real.exp ((M.A i *ᵥ γ) ⬝ᵥ b - M.Vpot i b)) := by
  unfold condDensU
  rw [M.condDensU_exponent, Real.exp_add, ENNReal.ofReal_mul (Real.exp_pos _).le]

lemma convexOn_Vpot (hLC : M.LC) (i : Fin J) : ConvexOn ℝ Set.univ (M.Vpot i) := by
  refine ((hLC i).neg.add ((convexOn_quadForm (M.Psi_posDef i).inv.posSemidef).smul
    (by norm_num : (0 : ℝ) ≤ 1 / 2))).congr fun b _ => ?_
  simp only [Pi.add_apply, Pi.neg_apply, smul_eq_mul, Vpot]

/-- **Lemma A.5.** Under LC, `Vᵢ` is `Ψᵢ⁻¹`-strongly convex. -/
theorem Vpot_strongConvex_Psi (hLC : M.LC) (i : Fin J) :
    StrongConvexWith (M.Psi i)⁻¹ (M.Vpot i) := by
  refine ⟨M.convexOn_Vpot hLC i, (hLC i).neg.congr fun b _ => ?_⟩
  simp only [Pi.neg_apply, Vpot]
  ring

/-- **Lemma A.5.** Under LC and LB, `Vᵢ` is `K_i^lo`-strongly convex,
`K_i^lo = C_{i,min} + Ψᵢ⁻¹`. -/
theorem Vpot_strongConvex (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) (i : Fin J) : StrongConvexWith (M.Klo Cmin i) (M.Vpot i) := by
  refine ⟨M.convexOn_Vpot hLC i, (hLB i).2.neg.congr fun b _ => ?_⟩
  simp only [Pi.neg_apply, Vpot, Klo, add_mulVec, dotProduct_add]
  ring

/-- `K_i^lo ≻ 0`. -/
theorem Klo_posDef {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin) (i : Fin J) :
    (M.Klo Cmin i).PosDef :=
  Matrix.PosDef.posSemidef_add (hLB i).1 (M.Psi_posDef i).inv

/-- **Each block-1 conditional is `K_i^lo`-strongly log-concave**: under LC
and LB its unnormalized density is in `SLC(K_i^lo)`, the class of
Saumard and Wellner (2014), Definition 2.9 (Core 29, Definition 2.6). -/
theorem condDensU_slc (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) (i : Fin J) (γ : Fin p → ℝ) :
    SLC (M.Klo Cmin i) (M.condDensU i γ) := by
  have e : M.condDensU i γ = fun b => ENNReal.ofReal (Real.exp (-(M.Vpot i b
      + (1 / 2 * ((M.H i *ᵥ γ) ⬝ᵥ ((M.Psi i)⁻¹ *ᵥ (M.H i *ᵥ γ))) + (-(M.A i *ᵥ γ)) ⬝ᵥ b)))) := by
    funext b
    unfold condDensU
    rw [M.condDensU_exponent, neg_dotProduct]
    congr 2
    ring
  rw [e]
  exact slc_of_strongConvexWith ((M.Vpot_strongConvex hLC hLB i).add_affine _ _)

end Model

end TwoBlockGibbs.LogConcaveGroups
