module

public import AcceptReject.IndepNormalGamma.Defs
public import StatFoundations.Analysis.Concave
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Algebra.BigOperators.Ring.Finset

/-!
# Core 05, Lemma 2: properties of the three components

For the scalars of `AcceptReject.IndepNormalGamma.Data` (`λⱼ ≥ 0`, `R₀ ≥ 0`, `b₀ > 0`):

**(1) Shape term.** `V` has derivative `dV ψ = a₀ + (n_w - peff(e^ψ))/2`
(`hasDerivAt_V`), `dV` is antitone, so `V` is concave (`V_concave`) and lies
below its tangents (`V_le_tangent`). The slope satisfies
`a₀ + (n_w - r)/2 ≤ dV ψ ≤ a₀ + n_w/2` (`dV_ge`, `dV_le`). Under
Assumption A every slope is positive (`dV_pos`) and `V` is strictly
increasing (`V_strictMono`).

**(2) Rate term.** `0 < b₀ ≤ c` (`b0_le_c`, `c_pos`).

**(3) Conflict term on the τ scale.** `S₊(0) = 0`, `S₊ ≥ 0`, `S₊` is
nondecreasing and bounded by `‖ẑ‖²` on `[0, ∞)`, with derivative `dSplus`
(`hasDerivAt_Splus`), which is nonnegative and antitone, so `S₊` is concave
on `[0, ∞)` (`Splus_concave`). The two consequences the envelope uses:
* `Splus_chord`: `S₊(τ) ≥ (τ/τ₀) S₊(τ₀)` for `0 < τ ≤ τ₀` (the chord from
  the origin);
* `Splus_line`: on `[τ_u, τ_v]`, `S₊` lies above every line through
  `(τ_u, S₊(τ_u))` with slope at most `S₊′(τ_v)`.
Both are proved term by term, from the algebra of `τ/(1 + λτ)`.

**(4) Conflict term on the ψ scale.** `D` is antitone, with
`-½‖ẑ‖² ≤ D ≤ 0` (`D_antitone`, `D_ge`, `D_nonpos`).

**Differences from Core 05's statement** (see `ASSUMPTIONS.md` §3): "V is
increasing" is stated under Assumption A only; the lower bounds on `dV` and
`D` and the upper bound on `S₊` are non-strict, since they are equalities
when `r = 0` or `ẑ = 0`.

Nothing is assumed.
-/

@[expose] public section

open Real

namespace AcceptReject.IndepNormalGamma

/-! ### One-variable algebra -/

lemma frac_nonneg {x : ℝ} (hx : 0 ≤ x) : 0 ≤ x / (1 + x) := div_nonneg hx (by linarith)

lemma frac_le_one {x : ℝ} (hx : 0 ≤ x) : x / (1 + x) ≤ 1 :=
  div_le_one_of_le₀ (by linarith) (by linarith)

lemma frac_mono {x y : ℝ} (hx : 0 ≤ x) (hxy : x ≤ y) : x / (1 + x) ≤ y / (1 + y) := by
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith

section g

variable {l : ℝ} (hl : 0 ≤ l)
include hl

lemma g_nonneg {τ : ℝ} (hτ : 0 ≤ τ) : 0 ≤ τ / (1 + l * τ) := by
  have := mul_nonneg hl hτ
  exact div_nonneg hτ (by linarith)

lemma g_mono {τ₁ τ₂ : ℝ} (h0 : 0 ≤ τ₁) (h : τ₁ ≤ τ₂) :
    τ₁ / (1 + l * τ₁) ≤ τ₂ / (1 + l * τ₂) := by
  have h1 := mul_nonneg hl h0
  have h2 := mul_nonneg hl (h0.trans h)
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith

lemma g_chord {τ τ₀ : ℝ} (hτ : 0 < τ) (h : τ ≤ τ₀) :
    τ / τ₀ * (τ₀ / (1 + l * τ₀)) ≤ τ / (1 + l * τ) := by
  have hτ0 : 0 < τ₀ := lt_of_lt_of_le hτ h
  have h1 := mul_nonneg hl hτ.le
  have e : τ / τ₀ * (τ₀ / (1 + l * τ₀)) = τ / (1 + l * τ₀) := by
    rw [div_mul_div_comm, mul_comm τ τ₀, mul_div_mul_left _ _ hτ0.ne']
  rw [e]
  exact div_le_div_of_nonneg_left hτ.le (by linarith)
    (by nlinarith [mul_le_mul_of_nonneg_left h hl])

lemma g_line {τu τ τv : ℝ} (hu : 0 ≤ τu) (h1 : τu ≤ τ) (h2 : τ ≤ τv) :
    (τ - τu) / (1 + l * τv) ^ 2 ≤ τ / (1 + l * τ) - τu / (1 + l * τu) := by
  have hA : 0 < 1 + l * τu := by have := mul_nonneg hl hu; linarith
  have hB : 0 < 1 + l * τ := by have := mul_nonneg hl (hu.trans h1); linarith
  have hC : 0 < 1 + l * τv := by have := mul_nonneg hl ((hu.trans h1).trans h2); linarith
  have key : τ / (1 + l * τ) - τu / (1 + l * τu) = (τ - τu) / ((1 + l * τ) * (1 + l * τu)) := by
    rw [div_sub_div _ _ hB.ne' hA.ne']
    ring
  have e1 : 1 + l * τ ≤ 1 + l * τv := by nlinarith [mul_le_mul_of_nonneg_left h2 hl]
  have e2 : 1 + l * τu ≤ 1 + l * τv := by nlinarith [mul_le_mul_of_nonneg_left (h1.trans h2) hl]
  have hden : (1 + l * τ) * (1 + l * τu) ≤ (1 + l * τv) ^ 2 := by
    calc (1 + l * τ) * (1 + l * τu) ≤ (1 + l * τv) * (1 + l * τv) :=
          mul_le_mul e1 e2 hA.le hC.le
      _ = (1 + l * τv) ^ 2 := by ring
  rw [key]
  exact div_le_div_of_nonneg_left (by linarith) (mul_pos hB hA) hden

lemma g_le_inv (hl' : 0 < l) {τ : ℝ} (hτ : 0 ≤ τ) : τ / (1 + l * τ) ≤ 1 / l := by
  have := mul_nonneg hl hτ
  rw [div_le_div_iff₀ (by linarith) hl']
  nlinarith

lemma dg_anti {τ₁ τ₂ a : ℝ} (ha : 0 ≤ a) (h0 : 0 ≤ τ₁) (h : τ₁ ≤ τ₂) :
    a / (1 + l * τ₂) ^ 2 ≤ a / (1 + l * τ₁) ^ 2 := by
  have hA : 0 < 1 + l * τ₁ := by have := mul_nonneg hl h0; linarith
  have e : 1 + l * τ₁ ≤ 1 + l * τ₂ := by nlinarith [mul_le_mul_of_nonneg_left h hl]
  exact div_le_div_of_nonneg_left ha (pow_pos hA 2) (pow_le_pow_left₀ hA.le e 2)

end g

namespace Data

variable (d : Data)

/-! ### (2) The rate term -/

theorem b0_le_c : d.b0 ≤ d.c := by
  unfold c
  linarith [d.R0_nonneg]

theorem c_pos : 0 < d.c := lt_of_lt_of_le d.b0_pos d.b0_le_c

/-! ### (1) The shape term -/

theorem peff_nonneg {τ : ℝ} (hτ : 0 ≤ τ) : 0 ≤ d.peff τ :=
  Finset.sum_nonneg fun j _ => frac_nonneg (mul_nonneg (d.lam_nonneg j) hτ)

theorem peff_mono {τ₁ τ₂ : ℝ} (h0 : 0 ≤ τ₁) (h : τ₁ ≤ τ₂) : d.peff τ₁ ≤ d.peff τ₂ :=
  Finset.sum_le_sum fun j _ =>
    frac_mono (mul_nonneg (d.lam_nonneg j) h0) (mul_le_mul_of_nonneg_left h (d.lam_nonneg j))

theorem peff_le_r {τ : ℝ} (hτ : 0 ≤ τ) : d.peff τ ≤ d.r := by
  rw [peff, r, Finset.natCast_card_filter]
  apply Finset.sum_le_sum
  intro j _
  have hx : 0 ≤ d.lam j * τ := mul_nonneg (d.lam_nonneg j) hτ
  split_ifs with h
  · exact frac_le_one hx
  · have h0 : d.lam j = 0 := le_antisymm (not_lt.1 h) (d.lam_nonneg j)
    simp [h0]

theorem hasDerivAt_V (ψ : ℝ) : HasDerivAt d.V (d.dV ψ) ψ := by
  have hterm : ∀ j ∈ (Finset.univ : Finset (Fin d.p)),
      HasDerivAt (fun x => Real.log (1 + d.lam j * Real.exp x))
        (d.lam j * Real.exp ψ / (1 + d.lam j * Real.exp ψ)) ψ := by
    intro j _
    have hpos : 0 < 1 + d.lam j * Real.exp ψ := by
      have := mul_nonneg (d.lam_nonneg j) (Real.exp_pos ψ).le
      linarith
    exact (((Real.hasDerivAt_exp ψ).const_mul (d.lam j)).const_add 1).log hpos.ne'
  have h := ((hasDerivAt_id' (x := ψ)).const_mul (d.a0 + d.nw / 2)).sub
    ((HasDerivAt.fun_sum hterm).const_mul (1 / 2))
  show HasDerivAt (fun x => (d.a0 + d.nw / 2) * x
    - 1 / 2 * ∑ j, Real.log (1 + d.lam j * Real.exp x)) (d.dV ψ) ψ
  convert h using 1
  simp only [dV, peff]
  ring

theorem dV_antitone : Antitone d.dV := by
  intro a b h
  unfold dV
  have := d.peff_mono (Real.exp_pos a).le (Real.exp_le_exp.2 h)
  linarith

theorem V_concave : ConcaveOn ℝ Set.univ d.V := by
  have hderiv : deriv d.V = d.dV := funext fun ψ => (d.hasDerivAt_V ψ).deriv
  apply AntitoneOn.concaveOn_of_deriv convex_univ
  · exact fun ψ _ => (d.hasDerivAt_V ψ).continuousAt.continuousWithinAt
  · exact fun ψ _ => (d.hasDerivAt_V ψ).differentiableAt.differentiableWithinAt
  · rw [hderiv]
    exact fun x _ y _ hxy => d.dV_antitone hxy

/-- The tangent of `V` at any anchor lies above `V`. -/
theorem V_le_tangent (a x : ℝ) : d.V x ≤ d.V a + d.dV a * (x - a) :=
  StatFoundations.ConcaveOn.le_tangent d.V_concave (d.hasDerivAt_V a) x

theorem dV_le (ψ : ℝ) : d.dV ψ ≤ d.a0 + d.nw / 2 := by
  unfold dV
  have := d.peff_nonneg (Real.exp_pos ψ).le
  linarith

theorem dV_ge (ψ : ℝ) : d.a0 + (d.nw - d.r) / 2 ≤ d.dV ψ := by
  unfold dV
  have := d.peff_le_r (Real.exp_pos ψ).le
  linarith

/-- Under Assumption A every slope of `V` is positive. -/
theorem dV_pos (hA : d.AssumptionA) (ψ : ℝ) : 0 < d.dV ψ :=
  lt_of_lt_of_le hA (d.dV_ge ψ)

/-- Under Assumption A, `V` is strictly increasing. -/
theorem V_strictMono (hA : d.AssumptionA) : StrictMono d.V :=
  strictMono_of_deriv_pos fun ψ => by rw [(d.hasDerivAt_V ψ).deriv]; exact d.dV_pos hA ψ

/-! ### (3) The conflict term on the τ scale -/

theorem w_nonneg (j : Fin d.p) : 0 ≤ d.w j := by
  unfold w
  split_ifs with h
  · exact div_nonneg (sq_nonneg _) h.le
  · exact le_rfl

theorem Splus_zero : d.Splus 0 = 0 := by simp [Splus]

theorem Splus_nonneg {τ : ℝ} (hτ : 0 ≤ τ) : 0 ≤ d.Splus τ :=
  Finset.sum_nonneg fun j _ => mul_nonneg (d.w_nonneg j) (g_nonneg (d.lam_nonneg j) hτ)

theorem Splus_mono {τ₁ τ₂ : ℝ} (h0 : 0 ≤ τ₁) (h : τ₁ ≤ τ₂) : d.Splus τ₁ ≤ d.Splus τ₂ :=
  Finset.sum_le_sum fun j _ =>
    mul_le_mul_of_nonneg_left (g_mono (d.lam_nonneg j) h0 h) (d.w_nonneg j)

theorem Splus_le_zhat2 {τ : ℝ} (hτ : 0 ≤ τ) : d.Splus τ ≤ d.zhat2 := by
  apply Finset.sum_le_sum
  intro j _
  by_cases h : 0 < d.lam j
  · rw [div_eq_mul_one_div (d.w j) (d.lam j)]
    exact mul_le_mul_of_nonneg_left (g_le_inv (d.lam_nonneg j) h hτ) (d.w_nonneg j)
  · have hw : d.w j = 0 := by simp [w, h]
    simp [hw]

/-- The chord from the origin lies below `S₊`: `S₊(τ) ≥ (τ/τ₀) S₊(τ₀)` for
`0 < τ ≤ τ₀`. -/
theorem Splus_chord {τ τ₀ : ℝ} (hτ : 0 < τ) (h : τ ≤ τ₀) : τ / τ₀ * d.Splus τ₀ ≤ d.Splus τ := by
  rw [Splus, Splus, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro j _
  calc τ / τ₀ * (d.w j * (τ₀ / (1 + d.lam j * τ₀)))
      = d.w j * (τ / τ₀ * (τ₀ / (1 + d.lam j * τ₀))) := by ring
    _ ≤ d.w j * (τ / (1 + d.lam j * τ)) :=
        mul_le_mul_of_nonneg_left (g_chord (d.lam_nonneg j) hτ h) (d.w_nonneg j)

theorem dSplus_nonneg (τ : ℝ) : 0 ≤ d.dSplus τ :=
  Finset.sum_nonneg fun j _ => div_nonneg (d.w_nonneg j) (sq_nonneg _)

theorem dSplus_anti {τ₁ τ₂ : ℝ} (h0 : 0 ≤ τ₁) (h : τ₁ ≤ τ₂) : d.dSplus τ₂ ≤ d.dSplus τ₁ :=
  Finset.sum_le_sum fun j _ => dg_anti (d.lam_nonneg j) (d.w_nonneg j) h0 h

/-- On `[τ_u, τ_v] ⊆ [0, ∞)`, `S₊` lies above every line through
`(τ_u, S₊(τ_u))` with slope `s ≤ S₊′(τ_v)`. -/
theorem Splus_line {τu τ τv s : ℝ} (hu : 0 ≤ τu) (h1 : τu ≤ τ) (h2 : τ ≤ τv)
    (hs : s ≤ d.dSplus τv) : d.Splus τu + s * (τ - τu) ≤ d.Splus τ := by
  have hsum : d.dSplus τv * (τ - τu) ≤ d.Splus τ - d.Splus τu := by
    rw [dSplus, Splus, Splus, Finset.sum_mul, ← Finset.sum_sub_distrib]
    apply Finset.sum_le_sum
    intro j _
    have hg := g_line (d.lam_nonneg j) hu h1 h2
    calc d.w j / (1 + d.lam j * τv) ^ 2 * (τ - τu)
        = d.w j * ((τ - τu) / (1 + d.lam j * τv) ^ 2) := by ring
      _ ≤ d.w j * (τ / (1 + d.lam j * τ) - τu / (1 + d.lam j * τu)) :=
          mul_le_mul_of_nonneg_left hg (d.w_nonneg j)
      _ = d.w j * (τ / (1 + d.lam j * τ)) - d.w j * (τu / (1 + d.lam j * τu)) := by ring
  have hst := mul_le_mul_of_nonneg_right hs (sub_nonneg.2 h1)
  linarith

theorem hasDerivAt_Splus {τ : ℝ} (hτ : 0 ≤ τ) : HasDerivAt d.Splus (d.dSplus τ) τ := by
  have hterm : ∀ j ∈ (Finset.univ : Finset (Fin d.p)),
      HasDerivAt (fun x => d.w j * (x / (1 + d.lam j * x)))
        (d.w j / (1 + d.lam j * τ) ^ 2) τ := by
    intro j _
    have hpos : 0 < 1 + d.lam j * τ := by
      have := mul_nonneg (d.lam_nonneg j) hτ
      linarith
    have hne := hpos.ne'
    have h := ((hasDerivAt_id' (x := τ)).div
      (((hasDerivAt_id' (x := τ)).const_mul (d.lam j)).const_add 1) hne).const_mul (d.w j)
    convert h using 1
    field_simp
    ring
  exact HasDerivAt.fun_sum hterm

theorem Splus_concave : ConcaveOn ℝ (Set.Ici 0) d.Splus := by
  apply AntitoneOn.concaveOn_of_deriv (convex_Ici 0)
  · exact fun τ hτ => (d.hasDerivAt_Splus hτ).continuousAt.continuousWithinAt
  · rw [interior_Ici]
    exact fun τ hτ => (d.hasDerivAt_Splus (le_of_lt hτ)).differentiableAt.differentiableWithinAt
  · rw [interior_Ici]
    intro x hx y hy hxy
    rw [(d.hasDerivAt_Splus (le_of_lt hx)).deriv, (d.hasDerivAt_Splus (le_of_lt hy)).deriv]
    exact d.dSplus_anti (le_of_lt hx) hxy

/-! ### (4) The conflict term on the ψ scale -/

theorem D_antitone : Antitone d.D := by
  intro a b h
  unfold D
  have := d.Splus_mono (Real.exp_pos a).le (Real.exp_le_exp.2 h)
  linarith

theorem D_nonpos (ψ : ℝ) : d.D ψ ≤ 0 := by
  unfold D
  have := d.Splus_nonneg (Real.exp_pos ψ).le
  linarith

theorem D_ge (ψ : ℝ) : -(1 / 2) * d.zhat2 ≤ d.D ψ := by
  unfold D
  have := d.Splus_le_zhat2 (Real.exp_pos ψ).le
  linarith

end Data

end AcceptReject.IndepNormalGamma
