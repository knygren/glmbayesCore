module

public import TwoBlockGibbs.LogConcaveGroups.Coupling
public import StatFoundations.MeasureTheory.PiDensity

/-!
# Core 29, Theorem 3.1(1) for rank-one `Aᵢ`: the coupled kernel

Round 4c.

**Theorem 3.1(1), rank-one case** (`theorem3_1_1_rankOne`). Under LC, LB,
`P₀ ≻ 0` and E1, if every `Aᵢ = aᵢvᵢᵀ` with `aᵢ ≠ 0` (automatic when
`q = 1` or `p = 1`, for groups that are not empty), there is a Markovian
coupling `K̄` of the γ-chain (Definition 2.4): a kernel on pairs whose two
marginals at `(γ, γ̃)` are `K(γ, ·)` and `K(γ̃, ·)` (the `gammaKernel` of
`Kernel.lean`), under which the contraction holds pathwise:

`‖γ' - γ̃'‖²_{P₀} ≤ ρ_hi² ‖γ - γ̃‖²_{P₀}` almost surely.

**The coupling** (Core 29, §A.6). Common uniforms `Uᵢ` and common block-2
noise `Z ~ N(0, P₀⁻¹)`: from `γ`,
`γ' = P₀⁻¹(Λμ_γ + Σᵢ wᵢvᵢ) + Z` with `wᵢ = w^{(i)}_{Uᵢ}(vᵢᵀγ)`
(`sampler`), the quantile of the tilt of `aᵢᵀβᵢ` (round 4b).

**Why its marginals are right.** Given `γ`, block 1 is the product of the
group conditionals (`block1_eq_pi`, through `StatFoundations.withDensity_pi`),
block 2 sees `β` only through `aᵢᵀβᵢ` (`mean2_rankOne`), and
`w^{(i)}_{Uᵢ}(vᵢᵀγ)` has the law of `aᵢᵀβᵢ` (`law_proj_quantile`). So one
iteration of the sampler has the law of `sampler γ (U, Z)`
(`gammaKernel_eq_sampler`).

**Why it contracts.** With the same `Uᵢ`, Lemma A.3 gives
`wᵢ - w̃ᵢ = Dᵢ vᵢᵀ(γ - γ̃)` with `0 ≤ Dᵢ ≤ aᵢᵀ(K_i^lo)⁻¹aᵢ`
(`quantile_increment`; `Dᵢ = 0` when `Uᵢ ∉ (0,1)`), and the common noise
cancels; `rankOne_contraction` finishes, for every value of the randomness.

E1 is a hypothesis (Lemma A.1).
-/

@[expose] public section

open Matrix MeasureTheory ProbabilityTheory Set StatFoundations
open scoped ENNReal

namespace TwoBlockGibbs.LogConcaveGroups

namespace Model

variable {J p q : ℕ} (M : Model J p q)

/-! ### Block 1 is a product; the γ-chain as an image -/

/-- The block-1 conditional of group `i`, `fᵢ(· | γ)`. -/
noncomputable abbrev condLaw (i : Fin J) (γ : Fin p → ℝ) : Measure (Fin q → ℝ) :=
  volume.withDensity fun b => M.condDensU i γ b / M.condNorm i γ

theorem condLaw_isProb (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) (i : Fin J) (γ : Fin p → ℝ) : IsProbabilityMeasure (M.condLaw i γ) :=
  ⟨by
    show (volume.withDensity fun b => M.condDensU i γ b / M.condNorm i γ) univ = 1
    rw [withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]
    exact (M.condDens_facts hLC hLB i γ).2.1⟩

/-- **Block 1 is the product of the group conditionals**: given `γ`, the
`βᵢ` are independent with laws `fᵢ(· | γ)`. -/
theorem block1_eq_pi (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) (γ : Fin p → ℝ) : M.block1 γ = Measure.pi fun i => M.condLaw i γ := by
  have : ∀ i, IsProbabilityMeasure (M.condLaw i γ) := fun i => M.condLaw_isProb hLC hLB i γ
  rw [block1, Kernel.withDensity_apply _ (M.measurable_block1Dens hLC), Kernel.const_apply]
  exact withDensity_pi (μ := fun _ : Fin J => (volume : Measure (Fin q → ℝ)))
    (f := fun i b => M.condDensU i γ b / M.condNorm i γ)
    (fun i => (M.condDens_facts hLC hLB i γ).1)
    (fun i b => ENNReal.div_ne_top ENNReal.ofReal_ne_top (M.condNorm_ne_zero hLC i γ))
    (fun i => ne_of_eq_of_ne (M.condDens_facts hLC hLB i γ).2.1 ENNReal.one_ne_top)

/-- The block-2 noise `N(0, P₀⁻¹)` is a probability measure. -/
instance isProbabilityMeasure_noise2 : IsProbabilityMeasure M.noise2 := by
  unfold noise2
  infer_instance

/-- **One iteration as an image**: `K(γ, ·)` is the law of `mean₂(β) + Z` with
`β ~ block 1` and `Z ~ N(0, P₀⁻¹)` independent. -/
theorem gammaKernel_apply (γ : Fin p → ℝ) :
    M.gammaKernel γ = ((M.block1 γ).prod M.noise2).map (fun x => M.mean2 x.1 + x.2) := by
  have hg : Measurable fun x : (Fin J → Fin q → ℝ) × (Fin p → ℝ) => M.mean2 x.1 + x.2 :=
    (M.measurable_mean2.comp measurable_fst).add measurable_snd
  ext s hs
  rw [gammaKernel, Kernel.comp_apply' _ _ _ hs, Measure.map_apply hg hs,
    Measure.prod_apply (hg hs)]
  refine lintegral_congr fun β => ?_
  rw [block2, Kernel.map_apply' _ hg _ hs, Kernel.prod_apply, Kernel.id_apply, Kernel.const_apply,
    Measure.dirac_prod, Measure.map_apply measurable_prodMk_left (hg hs)]

/-! ### The rank-one sampler -/

/-- The block-2 mean written through the projections `wᵢ = aᵢᵀβᵢ`:
`P₀⁻¹(Λμ_γ + Σᵢ wᵢvᵢ)`. -/
noncomputable def wmean (v : Fin J → Fin p → ℝ) (w : Fin J → ℝ) : Fin p → ℝ :=
  M.P0⁻¹ *ᵥ (M.Lam *ᵥ M.muGamma + ∑ i, w i • v i)

theorem measurable_wmean (v : Fin J → Fin p → ℝ) : Measurable (M.wmean v) := by
  have h : Measurable fun w : Fin J → ℝ => ∑ i, w i • v i :=
    Finset.measurable_sum _ fun i _ => (measurable_pi_apply i).smul_const (v i)
  have hP : Measurable fun x : Fin p → ℝ => M.P0⁻¹ *ᵥ x := by fun_prop
  exact hP.comp (measurable_const.add h)

/-- **Block 2 sees `β` only through `aᵢᵀβᵢ`** when `Aᵢ = aᵢvᵢᵀ`. -/
lemma mean2_rankOne {a : Fin J → Fin q → ℝ} {v : Fin J → Fin p → ℝ}
    (hA : ∀ i, M.A i = vecMulVec (a i) (v i)) (β : Fin J → Fin q → ℝ) :
    M.mean2 β = M.wmean v (fun i => a i ⬝ᵥ β i) := by
  simp only [mean2, wmean, hA, vecMulVec_transpose_mulVec]

/-- The law of the common randomness: uniforms `Uᵢ` on `(0, 1)` and the
block-2 noise `Z ~ N(0, P₀⁻¹)`, independent. -/
noncomputable abbrev noiseLaw : Measure ((Fin J → ℝ) × (Fin p → ℝ)) :=
  (Measure.pi fun _ : Fin J => volume.restrict (Ioo (0 : ℝ) 1)).prod M.noise2

/-- **The sampler**: from `γ` and the randomness `(U, Z)`,
`γ' = P₀⁻¹(Λμ_γ + Σᵢ w^{(i)}_{Uᵢ}(vᵢᵀγ) vᵢ) + Z`. -/
noncomputable def sampler (W : Fin J → ℝ → ℝ) (v : Fin J → Fin p → ℝ) (γ : Fin p → ℝ)
    (ω : (Fin J → ℝ) × (Fin p → ℝ)) : Fin p → ℝ :=
  M.wmean v (fun i => tiltQuantile (W i) (v i ⬝ᵥ γ) (ω.1 i)) + ω.2

/-- **The coupled kernel**: both copies use the same randomness. -/
noncomputable def coupledKernel (W : Fin J → ℝ → ℝ) (v : Fin J → Fin p → ℝ) :
    Kernel ((Fin p → ℝ) × (Fin p → ℝ)) ((Fin p → ℝ) × (Fin p → ℝ)) :=
  (Kernel.id ×ₖ Kernel.const _ M.noiseLaw).map
    fun x => (M.sampler W v x.1.1 x.2, M.sampler W v x.1.2 x.2)

theorem measurable_sampler {W : Fin J → ℝ → ℝ} (v : Fin J → Fin p → ℝ)
    (hWm : ∀ i, Measurable fun x : ℝ × ℝ => tiltQuantile (W i) x.1 x.2) :
    Measurable fun x : (Fin p → ℝ) × ((Fin J → ℝ) × (Fin p → ℝ)) => M.sampler W v x.1 x.2 := by
  have hs : ∀ i, Measurable fun x : (Fin p → ℝ) × ((Fin J → ℝ) × (Fin p → ℝ)) => v i ⬝ᵥ x.1 :=
    fun i => (continuous_const.dotProduct continuous_fst).measurable
  have hq : Measurable fun x : (Fin p → ℝ) × ((Fin J → ℝ) × (Fin p → ℝ)) =>
      fun i => tiltQuantile (W i) (v i ⬝ᵥ x.1) (x.2.1 i) :=
    measurable_pi_iff.2 fun i =>
      (hWm i).comp ((hs i).prodMk ((measurable_pi_apply i).comp (measurable_fst.comp measurable_snd)))
  exact ((M.measurable_wmean v).comp hq).add (measurable_snd.comp measurable_snd)

/-- The sampler at a fixed `γ` is measurable in the randomness. -/
theorem measurable_sampler_at {W : Fin J → ℝ → ℝ} (v : Fin J → Fin p → ℝ)
    (hWm : ∀ i, Measurable fun x : ℝ × ℝ => tiltQuantile (W i) x.1 x.2) (γ : Fin p → ℝ) :
    Measurable (M.sampler W v γ) := by
  have hq : ∀ i, Measurable fun ω : (Fin J → ℝ) × (Fin p → ℝ) =>
      tiltQuantile (W i) (v i ⬝ᵥ γ) (ω.1 i) := fun i => by
    have h1 : Measurable fun ω : (Fin J → ℝ) × (Fin p → ℝ) => ((v i ⬝ᵥ γ, ω.1 i) : ℝ × ℝ) :=
      (measurable_const : Measurable fun _ : (Fin J → ℝ) × (Fin p → ℝ) => v i ⬝ᵥ γ).prodMk
        ((measurable_pi_apply i).comp measurable_fst)
    exact (hWm i).comp h1
  have hQ : Measurable fun ω : (Fin J → ℝ) × (Fin p → ℝ) =>
      fun i => tiltQuantile (W i) (v i ⬝ᵥ γ) (ω.1 i) := measurable_pi_iff.2 hq
  unfold sampler
  exact ((M.measurable_wmean v).comp hQ).add measurable_snd

/-- The pair of samplers from `γ` and `γ̃`, with common randomness. -/
theorem measurable_sampler_pair {W : Fin J → ℝ → ℝ} (v : Fin J → Fin p → ℝ)
    (hWm : ∀ i, Measurable fun x : ℝ × ℝ => tiltQuantile (W i) x.1 x.2) (x y : Fin p → ℝ) :
    Measurable fun ω => (M.sampler W v x ω, M.sampler W v y ω) :=
  (M.measurable_sampler_at v hWm x).prodMk (M.measurable_sampler_at v hWm y)

/-- Step 1: `d ↦ vᵀg(d)`. -/
theorem measurable_dot_comp {D : Type*} [MeasurableSpace D] (w : Fin p → ℝ)
    {g : D → Fin p → ℝ} (hg : Measurable g) : Measurable fun d => w ⬝ᵥ g d := by
  have hc : Continuous fun y : Fin p → ℝ => w ⬝ᵥ y := continuous_const.dotProduct continuous_id
  exact hc.measurable.comp hg

/-- Step 2: `d ↦ (h d).1 i`. -/
theorem measurable_coord_comp {D : Type*} [MeasurableSpace D] (i : Fin J)
    {h : D → (Fin J → ℝ) × (Fin p → ℝ)} (hh : Measurable h) :
    Measurable fun d => (h d).1 i :=
  (measurable_pi_apply i).comp (measurable_fst.comp hh)

/-- Step 3: the pair `(vᵀg(d), (h d).1 i)`. -/
theorem measurable_arg_comp {D : Type*} [MeasurableSpace D] (i : Fin J) (w : Fin p → ℝ)
    {g : D → Fin p → ℝ} {h : D → (Fin J → ℝ) × (Fin p → ℝ)} (hg : Measurable g)
    (hh : Measurable h) : Measurable fun d => ((w ⬝ᵥ g d, (h d).1 i) : ℝ × ℝ) :=
  (measurable_dot_comp w hg).prodMk (measurable_coord_comp i hh)

/-- Step 4: one quantile coordinate. -/
theorem measurable_quantile_comp {D : Type*} [MeasurableSpace D] {W : Fin J → ℝ → ℝ}
    (v : Fin J → Fin p → ℝ)
    (hWm : ∀ i, Measurable fun x : ℝ × ℝ => tiltQuantile (W i) x.1 x.2) (i : Fin J)
    {g : D → Fin p → ℝ} {h : D → (Fin J → ℝ) × (Fin p → ℝ)} (hg : Measurable g)
    (hh : Measurable h) :
    Measurable fun d => tiltQuantile (W i) (v i ⬝ᵥ g d) ((h d).1 i) := by
  -- compose first, without an expected type, so that `Measurable.comp` does not
  -- have to guess the two functions (which unfolds `tiltQuantile`)
  have hc := (hWm i).comp (measurable_arg_comp i (v i) hg hh)
  exact hc

/-- The sampler along measurable maps: if `g` and `h` are measurable, so is
`d ↦ sampler (g d) (h d)`. -/
theorem measurable_sampler_comp {D : Type*} [MeasurableSpace D] {W : Fin J → ℝ → ℝ}
    (v : Fin J → Fin p → ℝ)
    (hWm : ∀ i, Measurable fun x : ℝ × ℝ => tiltQuantile (W i) x.1 x.2)
    {g : D → Fin p → ℝ} {h : D → (Fin J → ℝ) × (Fin p → ℝ)} (hg : Measurable g)
    (hh : Measurable h) : Measurable fun d => M.sampler W v (g d) (h d) := by
  have hQ : Measurable fun d => fun i => tiltQuantile (W i) (v i ⬝ᵥ g d) ((h d).1 i) :=
    measurable_pi_iff.2 fun i => measurable_quantile_comp v hWm i hg hh
  have h1 := (M.measurable_wmean v).comp hQ
  have h2 := measurable_snd.comp hh
  have h3 := h1.add h2
  unfold sampler
  exact h3

/-- The pair of samplers, jointly in the starting pair and the randomness. -/
theorem measurable_sampler_joint {W : Fin J → ℝ → ℝ} (v : Fin J → Fin p → ℝ)
    (hWm : ∀ i, Measurable fun x : ℝ × ℝ => tiltQuantile (W i) x.1 x.2) :
    Measurable fun z : ((Fin p → ℝ) × (Fin p → ℝ)) × ((Fin J → ℝ) × (Fin p → ℝ)) =>
      (M.sampler W v z.1.1 z.2, M.sampler W v z.1.2 z.2) :=
  (M.measurable_sampler_comp v hWm measurable_fst.fst measurable_snd).prodMk
    (M.measurable_sampler_comp v hWm measurable_fst.snd measurable_snd)

theorem coupledKernel_apply {W : Fin J → ℝ → ℝ} (v : Fin J → Fin p → ℝ)
    (hWm : ∀ i, Measurable fun x : ℝ × ℝ => tiltQuantile (W i) x.1 x.2) (x y : Fin p → ℝ) :
    M.coupledKernel W v (x, y)
      = M.noiseLaw.map fun ω => (M.sampler W v x ω, M.sampler W v y ω) := by
  have hG := M.measurable_sampler_joint v hWm
  have hpair := M.measurable_sampler_pair v hWm x y
  ext s hs
  rw [coupledKernel, Kernel.map_apply' _ hG _ hs, Kernel.prod_apply' _ _ _ (hG hs),
    Kernel.id_apply, lintegral_dirac, Kernel.const_apply, Measure.map_apply hpair hs]
  rfl

/-- **The sampler has the law of one iteration**: `K(γ, ·)` is the image of
the randomness under `sampler γ`. -/
theorem gammaKernel_eq_sampler (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) {a : Fin J → Fin q → ℝ} {v : Fin J → Fin p → ℝ}
    (hA : ∀ i, M.A i = vecMulVec (a i) (v i)) {W : Fin J → ℝ → ℝ}
    (hWm : ∀ i, Measurable fun x : ℝ × ℝ => tiltQuantile (W i) x.1 x.2)
    (hlaw : ∀ i γ, (volume.restrict (Ioo (0 : ℝ) 1)).map (tiltQuantile (W i) (v i ⬝ᵥ γ))
      = (volume.withDensity fun b => M.condDensU i γ b / M.condNorm i γ).map
          (fun b => a i ⬝ᵥ b))
    (γ : Fin p → ℝ) :
    M.gammaKernel γ = M.noiseLaw.map (M.sampler W v γ) := by
  have : ∀ i, IsProbabilityMeasure (M.condLaw i γ) := fun i => M.condLaw_isProb hLC hLB i γ
  have hΦ : Measurable fun β : Fin J → Fin q → ℝ => fun i => a i ⬝ᵥ β i :=
    measurable_pi_iff.2 fun i =>
      (continuous_const.dotProduct continuous_id).measurable.comp (measurable_pi_apply i)
  have hh : Measurable fun x : (Fin J → ℝ) × (Fin p → ℝ) => M.wmean v x.1 + x.2 :=
    ((M.measurable_wmean v).comp measurable_fst).add measurable_snd
  have hq1 : ∀ i, Measurable (tiltQuantile (W i) (v i ⬝ᵥ γ)) := fun i =>
    (hWm i).comp (measurable_const.prodMk measurable_id)
  have hQ : Measurable fun u : Fin J → ℝ => fun i => tiltQuantile (W i) (v i ⬝ᵥ γ) (u i) :=
    measurable_pi_iff.2 fun i => (hq1 i).comp (measurable_pi_apply i)
  -- the projections of block 1 have the law of the quantiles
  have hproj : (M.block1 γ).map (fun β i => a i ⬝ᵥ β i)
      = (Measure.pi fun _ : Fin J => volume.restrict (Ioo (0 : ℝ) 1)).map
          (fun u i => tiltQuantile (W i) (v i ⬝ᵥ γ) (u i)) := by
    rw [M.block1_eq_pi hLC hLB,
      Measure.pi_map_pi (f := fun i b => a i ⬝ᵥ b)
        (fun i => (continuous_const.dotProduct continuous_id).measurable.aemeasurable),
      Measure.pi_map_pi (f := fun i => tiltQuantile (W i) (v i ⬝ᵥ γ))
        (fun i => (hq1 i).aemeasurable)]
    congr 1
    funext i
    exact (hlaw i γ).symm
  rw [M.gammaKernel_apply γ, noiseLaw]
  calc ((M.block1 γ).prod M.noise2).map (fun x => M.mean2 x.1 + x.2)
      = (((M.block1 γ).prod M.noise2).map (Prod.map (fun β i => a i ⬝ᵥ β i) id)).map
          (fun x => M.wmean v x.1 + x.2) := by
        rw [Measure.map_map hh (hΦ.prodMap measurable_id)]
        congr 1
        funext x
        simp [M.mean2_rankOne hA]
    _ = (((M.block1 γ).map (fun β i => a i ⬝ᵥ β i)).prod (M.noise2.map id)).map
          (fun x => M.wmean v x.1 + x.2) := by
        rw [Measure.map_prod_map _ _ hΦ measurable_id]
    _ = (((Measure.pi fun _ : Fin J => volume.restrict (Ioo (0 : ℝ) 1)).map
            (fun u i => tiltQuantile (W i) (v i ⬝ᵥ γ) (u i))).prod (M.noise2.map id)).map
          (fun x => M.wmean v x.1 + x.2) := by
        rw [hproj]
    _ = ((Measure.pi fun _ : Fin J => volume.restrict (Ioo (0 : ℝ) 1)).prod M.noise2).map
          (M.sampler W v γ) := by
        rw [Measure.map_prod_map _ _ hQ measurable_id, Measure.map_map hh (hQ.prodMap measurable_id)]
        rfl

/-! ### The contraction -/

/-- **Pathwise contraction of the sampler**: for every value of the common
randomness, `‖sampler γ ω - sampler γ̃ ω‖²_{P₀} ≤ ρ_hi² ‖γ - γ̃‖²_{P₀}`. -/
theorem sampler_contraction (hP0 : M.P0.PosDef) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) {a : Fin J → Fin q → ℝ} {v : Fin J → Fin p → ℝ}
    (hA : ∀ i, M.A i = vecMulVec (a i) (v i)) {W : Fin J → ℝ → ℝ}
    (hκ : ∀ i, 0 < (a i ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a i))⁻¹)
    (hW : ∀ i, ConvexOn ℝ univ
      (fun w => W i w - (a i ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a i))⁻¹ / 2 * w ^ 2))
    (x y : Fin p → ℝ) (ω : (Fin J → ℝ) × (Fin p → ℝ)) :
    (M.sampler W v x ω - M.sampler W v y ω) ⬝ᵥ (M.P0 *ᵥ (M.sampler W v x ω - M.sampler W v y ω))
      ≤ M.rhoHi Cmin ^ 2 * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y))) := by
  -- the increments of the quantiles
  have hinc : ∀ i, ∃ D : ℝ, 0 ≤ D ∧ D ≤ a i ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a i) ∧
      tiltQuantile (W i) (v i ⬝ᵥ x) (ω.1 i) - tiltQuantile (W i) (v i ⬝ᵥ y) (ω.1 i)
        = D * (v i ⬝ᵥ x - v i ⬝ᵥ y) := by
    intro i
    have hpos : 0 < a i ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a i) := inv_pos.1 (hκ i)
    by_cases hu : 0 < ω.1 i ∧ ω.1 i < 1
    · obtain ⟨D, h0, h1, h2⟩ := quantile_increment (hκ i) (hW i) hu.1 hu.2 (v i ⬝ᵥ x) (v i ⬝ᵥ y)
      rw [one_div, inv_inv] at h1
      exact ⟨D, h0, h1, h2⟩
    · refine ⟨0, le_rfl, hpos.le, ?_⟩
      rw [tiltQuantile_eq_zero (hκ i) (hW i) hu, tiltQuantile_eq_zero (hκ i) (hW i) hu]
      ring
  choose D hD0 hD1 hD2 using hinc
  have e : M.sampler W v x ω - M.sampler W v y ω
      = M.wmean v (fun i => tiltQuantile (W i) (v i ⬝ᵥ x) (ω.1 i))
        - M.wmean v (fun i => tiltQuantile (W i) (v i ⬝ᵥ y) (ω.1 i)) := by
    rw [sampler, sampler, add_sub_add_right_eq_sub]
  rw [e]
  refine M.rankOne_contraction hP0 (fun i => (hLB i).1) hA hD0 hD1 ?_
  have hdet : IsUnit M.P0.det := (Matrix.isUnit_iff_isUnit_det _).1 hP0.isUnit
  rw [wmean, wmean, ← mulVec_sub, mulVec_mulVec, mul_nonsing_inv _ hdet, one_mulVec,
    add_sub_add_left_eq_sub, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [← sub_smul, hD2 i, dotProduct_sub]

/-- The first marginal of the coupled kernel is the γ-chain from `γ`. -/
theorem coupledKernel_fst (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) {a : Fin J → Fin q → ℝ} {v : Fin J → Fin p → ℝ}
    (hA : ∀ i, M.A i = vecMulVec (a i) (v i)) {W : Fin J → ℝ → ℝ}
    (hWm : ∀ i, Measurable fun x : ℝ × ℝ => tiltQuantile (W i) x.1 x.2)
    (hlaw : ∀ i γ, (volume.restrict (Ioo (0 : ℝ) 1)).map (tiltQuantile (W i) (v i ⬝ᵥ γ))
      = (volume.withDensity fun b => M.condDensU i γ b / M.condNorm i γ).map
          (fun b => a i ⬝ᵥ b))
    (x y : Fin p → ℝ) :
    (M.coupledKernel W v (x, y)).map Prod.fst = M.gammaKernel x := by
  have hpair := M.measurable_sampler_pair v hWm x y
  rw [M.coupledKernel_apply v hWm, Measure.map_map measurable_fst hpair,
    M.gammaKernel_eq_sampler hLC hLB hA hWm hlaw x]
  rfl

/-- The second marginal of the coupled kernel is the γ-chain from `γ̃`. -/
theorem coupledKernel_snd (hLC : M.LC) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) {a : Fin J → Fin q → ℝ} {v : Fin J → Fin p → ℝ}
    (hA : ∀ i, M.A i = vecMulVec (a i) (v i)) {W : Fin J → ℝ → ℝ}
    (hWm : ∀ i, Measurable fun x : ℝ × ℝ => tiltQuantile (W i) x.1 x.2)
    (hlaw : ∀ i γ, (volume.restrict (Ioo (0 : ℝ) 1)).map (tiltQuantile (W i) (v i ⬝ᵥ γ))
      = (volume.withDensity fun b => M.condDensU i γ b / M.condNorm i γ).map
          (fun b => a i ⬝ᵥ b))
    (x y : Fin p → ℝ) :
    (M.coupledKernel W v (x, y)).map Prod.snd = M.gammaKernel y := by
  have hpair := M.measurable_sampler_pair v hWm x y
  rw [M.coupledKernel_apply v hWm, Measure.map_map measurable_snd hpair,
    M.gammaKernel_eq_sampler hLC hLB hA hWm hlaw y]
  rfl

/-- Under the coupled kernel the contraction holds almost surely. -/
theorem coupledKernel_ae (hP0 : M.P0.PosDef) {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ}
    (hLB : M.LB Cmin) {a : Fin J → Fin q → ℝ} {v : Fin J → Fin p → ℝ}
    (hA : ∀ i, M.A i = vecMulVec (a i) (v i)) {W : Fin J → ℝ → ℝ}
    (hWm : ∀ i, Measurable fun x : ℝ × ℝ => tiltQuantile (W i) x.1 x.2)
    (hκ : ∀ i, 0 < (a i ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a i))⁻¹)
    (hW : ∀ i, ConvexOn ℝ univ
      (fun w => W i w - (a i ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a i))⁻¹ / 2 * w ^ 2))
    (x y : Fin p → ℝ) :
    ∀ᵐ z ∂M.coupledKernel W v (x, y),
      (z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2))
        ≤ M.rhoHi Cmin ^ 2 * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y))) := by
  have hpair := M.measurable_sampler_pair v hWm x y
  have hq : Measurable fun z : (Fin p → ℝ) × (Fin p → ℝ) =>
      (z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2)) :=
    (Continuous.dotProduct (continuous_fst.sub continuous_snd)
      (continuous_const.matrix_mulVec (continuous_fst.sub continuous_snd))).measurable
  rw [M.coupledKernel_apply v hWm,
    ae_map_iff hpair.aemeasurable (measurableSet_le hq measurable_const)]
  exact ae_of_all _ fun ω => M.sampler_contraction hP0 hLB hA hκ hW x y ω

/-- **Core 29, Theorem 3.1(1), rank-one case.** Under LC, LB and `P₀ ≻ 0`,
with E1, if every `Aᵢ = aᵢvᵢᵀ` with `aᵢ ≠ 0`, there is a Markovian coupling of
the γ-chain — a kernel on pairs with marginals `K(γ, ·)` and `K(γ̃, ·)` —
under which `‖γ' - γ̃'‖²_{P₀} ≤ ρ_hi² ‖γ - γ̃‖²_{P₀}` almost surely. -/
theorem theorem3_1_1_rankOne (hE1 : Literature.SaumardWellner2014.Theorem38) (hLC : M.LC)
    {Cmin : Fin J → Matrix (Fin q) (Fin q) ℝ} (hLB : M.LB Cmin) (hP0 : M.P0.PosDef)
    {a : Fin J → Fin q → ℝ} {v : Fin J → Fin p → ℝ}
    (hA : ∀ i, M.A i = vecMulVec (a i) (v i)) (ha : ∀ i, a i ≠ 0) :
    ∃ K2 : Kernel ((Fin p → ℝ) × (Fin p → ℝ)) ((Fin p → ℝ) × (Fin p → ℝ)),
      (∀ x y, (K2 (x, y)).map Prod.fst = M.gammaKernel x) ∧
      (∀ x y, (K2 (x, y)).map Prod.snd = M.gammaKernel y) ∧
      ∀ x y, ∀ᵐ z ∂K2 (x, y),
        (z.1 - z.2) ⬝ᵥ (M.P0 *ᵥ (z.1 - z.2))
          ≤ M.rhoHi Cmin ^ 2 * ((x - y) ⬝ᵥ (M.P0 *ᵥ (x - y))) := by
  choose W hW hWm hlaw using fun i => M.law_proj_quantile hE1 hLC hLB i (hA i) (ha i)
  have hκ : ∀ i, 0 < (a i ⬝ᵥ ((M.Klo Cmin i)⁻¹ *ᵥ a i))⁻¹ := fun i => by
    refine inv_pos.2 ?_
    simpa using (M.Klo_posDef hLB i).inv.dotProduct_mulVec_pos (ha i)
  exact ⟨M.coupledKernel W v, M.coupledKernel_fst hLC hLB hA hWm hlaw,
    M.coupledKernel_snd hLC hLB hA hWm hlaw, M.coupledKernel_ae hP0 hLB hA hWm hκ hW⟩

end Model

end TwoBlockGibbs.LogConcaveGroups
