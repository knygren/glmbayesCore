module

public import AcceptReject.IndepNormalGamma.Envelope
public import Mathlib.Analysis.Calculus.Deriv.MeanValue
public import Mathlib.Analysis.Convex.Slope

/-!
# Core 05, Section 3.6: how tight the envelope is on a cell

**Lemma 7 (loss per cell).** On the interior cell `[u, v]` the envelope
exceeds the log-marginal by at most

    Δ = (V′(u) - V′(v)) (v - u)/4 + ½ [S₊(e^v) - S₊(e^u) - s (e^v - e^u)]

(`cellLoss`, `lemma7`). The shape part is the height of the triangle between
the two tangents and the chord of `V` (`shape_loss`, through the
arithmetic–geometric mean inequality `triangle_bound`); the conflict part is
the gap of the conflict bound at the right end of the cell, where it is
largest (`conflict_loss`).

**N1 (second-order loss; not in Core 05 as a theorem).** For a cell with
`u ≤ v ≤ ψ_max`,

    Δ ≤ (r/32 + T₂ e^{2ψ_max}) (v - u)²,   T₂ = Σ_{λⱼ>0} tⱼ²   (`cellLoss_le_sq`).

* shape part: `V′` is Lipschitz with constant `r/8` (`dV_lip`; each
  logistic term `λe^ψ/(1 + λe^ψ)` has slope at most `1/4`), so the part is at
  most `(r/32)(v - u)²` (this is Core 05's `|V″| ≤ r/8`, Lemma 2(1));
* conflict part: `S₊` lies below its tangent at `e^u`, and `S₊′` is
  Lipschitz on `[0, ∞)` with constant `2 T₂` (`dSplus_sub_le`), so the part
  is at most `T₂ (e^v - e^u)² ≤ T₂ e^{2ψ_max} (v - u)²`.

The constant needs only an upper end `ψ_max` of the range, no lower end.
This makes precise Core 05's remark that both terms of `Δⱼ` are of second
order in the cell width, with no rule for placing the anchors.

Nothing is assumed.
-/

@[expose] public section

open Real

namespace AcceptReject.IndepNormalGamma

/-- The arithmetic–geometric mean step of Lemma 7: if `M ≤ xA` and `M ≤ yB`
with all of `x, y, A, B` nonnegative, then `M ≤ (x + y)(A + B)/4`. -/
lemma triangle_bound {x y A B M : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) (hA : 0 ≤ A) (hB : 0 ≤ B)
    (hM1 : M ≤ x * A) (hM2 : M ≤ y * B) : M ≤ (x + y) * (A + B) / 4 := by
  have h1 : M * A ≤ y * B * A := mul_le_mul_of_nonneg_right hM2 hA
  have h2 : M * B ≤ x * A * B := mul_le_mul_of_nonneg_right hM1 hB
  have h3 : 4 * (A * B) ≤ (A + B) ^ 2 := by nlinarith [sq_nonneg (A - B)]
  have h4 : 4 * (A * B) * (x + y) ≤ (A + B) ^ 2 * (x + y) :=
    mul_le_mul_of_nonneg_right h3 (by linarith)
  have h5 : M * (A + B) * 4 ≤ (x + y) * (A + B) ^ 2 := by nlinarith
  rcases eq_or_lt_of_le (add_nonneg hA hB) with h0 | hpos
  · have hA0 : A = 0 := by linarith
    rw [hA0, mul_zero] at hM1
    rw [← h0, mul_zero, zero_div]
    exact hM1
  · nlinarith [h5, hpos]

/-- A logistic term `λe^ψ/(1 + λe^ψ)` has slope at most `1/4`. -/
lemma logistic_lip {l : ℝ} (hl : 0 ≤ l) {u v : ℝ} (huv : u ≤ v) :
    l * exp v / (1 + l * exp v) - l * exp u / (1 + l * exp u) ≤ 1 / 4 * (v - u) := by
  have hd : ∀ ψ, HasDerivAt (fun ψ => l * exp ψ / (1 + l * exp ψ))
      (l * exp ψ / (1 + l * exp ψ) ^ 2) ψ := by
    intro ψ
    have hpos : 0 < 1 + l * exp ψ := by
      have := mul_nonneg hl (exp_pos ψ).le
      linarith
    have h := ((hasDerivAt_exp ψ).const_mul l).div
      (((hasDerivAt_exp ψ).const_mul l).const_add 1) hpos.ne'
    convert h using 1
    congr 1
    ring
  have hle : ∀ ψ, deriv (fun ψ => l * exp ψ / (1 + l * exp ψ)) ψ ≤ 1 / 4 := by
    intro ψ
    rw [(hd ψ).deriv]
    have hx := mul_nonneg hl (exp_pos ψ).le
    have hpos : 0 < 1 + l * exp ψ := by linarith
    rw [div_le_iff₀ (pow_pos hpos 2)]
    nlinarith [sq_nonneg (l * exp ψ - 1)]
  exact image_sub_le_mul_sub_of_deriv_le (fun ψ => (hd ψ).differentiableAt) hle huv

/-- `e^v - e^u ≤ e^v (v - u)`. -/
lemma exp_sub_le (u v : ℝ) : exp v - exp u ≤ exp v * (v - u) := by
  have h := Real.add_one_le_exp (u - v)
  have e : exp v * exp (u - v) = exp u := by
    rw [← Real.exp_add]
    congr 1
    ring
  have := mul_le_mul_of_nonneg_left h (exp_pos v).le
  nlinarith [this, e]

section terms

variable {l : ℝ} (hl : 0 ≤ l)
include hl

/-- `τ/(1 + λτ)` lies below its tangent at `τ_u`. -/
lemma g_tangent {τu τv : ℝ} (hu : 0 ≤ τu) (h : τu ≤ τv) :
    τv / (1 + l * τv) - τu / (1 + l * τu) ≤ (τv - τu) / (1 + l * τu) ^ 2 := by
  have hA : 0 < 1 + l * τu := by have := mul_nonneg hl hu; linarith
  have hB : 0 < 1 + l * τv := by have := mul_nonneg hl (hu.trans h); linarith
  have key : τv / (1 + l * τv) - τu / (1 + l * τu) = (τv - τu) / ((1 + l * τv) * (1 + l * τu)) := by
    rw [div_sub_div _ _ hB.ne' hA.ne']
    ring
  have e : 1 + l * τu ≤ 1 + l * τv := by nlinarith [mul_le_mul_of_nonneg_left h hl]
  have hden : (1 + l * τu) ^ 2 ≤ (1 + l * τv) * (1 + l * τu) := by
    rw [sq]
    exact mul_le_mul_of_nonneg_right e hA.le
  rw [key]
  exact div_le_div_of_nonneg_left (by linarith) (pow_pos hA 2) hden

/-- `1/(1 + λτ)²` is Lipschitz on `[0, ∞)` with constant `2λ`. -/
lemma dg_diff {w τu τv : ℝ} (hw : 0 ≤ w) (hu : 0 ≤ τu) (h : τu ≤ τv) :
    w / (1 + l * τu) ^ 2 - w / (1 + l * τv) ^ 2 ≤ 2 * (w * l) * (τv - τu) := by
  set a := l * τu with ha_def
  set b := l * τv with hb_def
  have ha : 0 ≤ a := mul_nonneg hl hu
  have hab : a ≤ b := mul_le_mul_of_nonneg_left h hl
  have hb : 0 ≤ b := ha.trans hab
  have hA : 0 < (1 + a) ^ 2 := pow_pos (by linarith) 2
  have hB : 0 < (1 + b) ^ 2 := pow_pos (by linarith) 2
  have key : 1 / (1 + a) ^ 2 - 1 / (1 + b) ^ 2
      = (b - a) * (2 + a + b) / ((1 + a) ^ 2 * (1 + b) ^ 2) := by
    rw [div_sub_div _ _ hA.ne' hB.ne']
    ring
  have hP : 1 + a + b ≤ (1 + a) * (1 + b) := by nlinarith [mul_nonneg ha hb]
  have hx1 : 1 ≤ (1 + a) * (1 + b) := by linarith
  have hP2 : (1 + a) * (1 + b) ≤ ((1 + a) * (1 + b)) ^ 2 := by nlinarith [hx1]
  have e : (1 + a) ^ 2 * (1 + b) ^ 2 = ((1 + a) * (1 + b)) ^ 2 := by ring
  have hq : 2 + a + b ≤ 2 * ((1 + a) ^ 2 * (1 + b) ^ 2) := by linarith
  have hbound : 1 / (1 + a) ^ 2 - 1 / (1 + b) ^ 2 ≤ 2 * (b - a) := by
    rw [key, div_le_iff₀ (mul_pos hA hB)]
    have := mul_le_mul_of_nonneg_left hq (sub_nonneg.2 hab)
    nlinarith [this]
  have e2 : w / (1 + a) ^ 2 - w / (1 + b) ^ 2 = w * (1 / (1 + a) ^ 2 - 1 / (1 + b) ^ 2) := by
    ring
  rw [e2]
  have := mul_le_mul_of_nonneg_left hbound hw
  have e3 : b - a = l * (τv - τu) := by rw [ha_def, hb_def]; ring
  rw [e3] at this
  linarith

end terms

namespace Data

variable (d : Data)

/-! ### Lemma 7 -/

/-- The chord of the concave `V`: for `u ≤ ψ ≤ v`,
`(ψ - u) V(v) + (v - ψ) V(u) ≤ (v - u) V(ψ)`. -/
theorem V_chord {u ψ v : ℝ} (h1 : u ≤ ψ) (h2 : ψ ≤ v) :
    (ψ - u) * d.V v + (v - ψ) * d.V u ≤ (v - u) * d.V ψ := by
  rcases eq_or_lt_of_le h1 with h1' | h1'
  · subst h1'
    linarith
  rcases eq_or_lt_of_le h2 with h2' | h2'
  · subst h2'
    linarith
  have hs := d.V_concave.slope_anti_adjacent (Set.mem_univ u) (Set.mem_univ v) h1' h2'
  rw [div_le_div_iff₀ (sub_pos.2 h2') (sub_pos.2 h1')] at hs
  linarith

/-- **Lemma 7, shape part.** On `[u, v]`,
`min(T_u, T_v) - V ≤ (V′(u) - V′(v)) (v - u)/4`. -/
theorem shape_loss {u ψ v : ℝ} (h1 : u ≤ ψ) (h2 : ψ ≤ v) :
    min (d.T u ψ) (d.T v ψ) - d.V ψ ≤ (d.dV u - d.dV v) * (v - u) / 4 := by
  rcases eq_or_lt_of_le (h1.trans h2) with huv | huv
  · have hψ : ψ = u := le_antisymm (by rw [huv]; exact h2) h1
    subst hψ
    subst huv
    simp [T_self]
  have hh : 0 < v - u := sub_pos.2 huv
  have hA' : 0 ≤ (v - u) * d.dV u - (d.V v - d.V u) := by
    have := d.V_le_T u v
    unfold T at this
    linarith
  have hB' : 0 ≤ (d.V v - d.V u) - (v - u) * d.dV v := by
    have := d.V_le_T v u
    unfold T at this
    linarith
  have hM1 : (v - u) * min (d.T u ψ) (d.T v ψ) - ((ψ - u) * d.V v + (v - ψ) * d.V u)
      ≤ (ψ - u) * ((v - u) * d.dV u - (d.V v - d.V u)) := by
    have := mul_le_mul_of_nonneg_left (min_le_left (d.T u ψ) (d.T v ψ)) hh.le
    have e : (v - u) * d.T u ψ - ((ψ - u) * d.V v + (v - ψ) * d.V u)
        = (ψ - u) * ((v - u) * d.dV u - (d.V v - d.V u)) := by
      unfold T
      ring
    linarith
  have hM2 : (v - u) * min (d.T u ψ) (d.T v ψ) - ((ψ - u) * d.V v + (v - ψ) * d.V u)
      ≤ (v - ψ) * ((d.V v - d.V u) - (v - u) * d.dV v) := by
    have := mul_le_mul_of_nonneg_left (min_le_right (d.T u ψ) (d.T v ψ)) hh.le
    have e : (v - u) * d.T v ψ - ((ψ - u) * d.V v + (v - ψ) * d.V u)
        = (v - ψ) * ((d.V v - d.V u) - (v - u) * d.dV v) := by
      unfold T
      ring
    linarith
  have tri := triangle_bound (sub_nonneg.2 h1) (sub_nonneg.2 h2) hA' hB' hM1 hM2
  have hc := d.V_chord h1 h2
  have e2 : (ψ - u + (v - ψ)) * ((v - u) * d.dV u - (d.V v - d.V u)
      + ((d.V v - d.V u) - (v - u) * d.dV v)) / 4
      = (v - u) * ((d.dV u - d.dV v) * (v - u) / 4) := by ring
  rw [e2] at tri
  have key : (v - u) * (min (d.T u ψ) (d.T v ψ) - d.V ψ)
      ≤ (v - u) * ((d.dV u - d.dV v) * (v - u) / 4) := by
    linarith
  exact le_of_mul_le_mul_left key hh

/-- **Lemma 7, conflict part.** On `[u, v]`, the gap of the conflict bound is
at most its value at `v`. -/
theorem conflict_loss {u ψ v : ℝ} (h2 : ψ ≤ v) :
    d.BCell u v ψ - d.D ψ
      ≤ 1 / 2 * (d.Splus (exp v) - d.Splus (exp u) - d.sCell v * (exp v - exp u)) := by
  have h := d.Splus_line (exp_pos ψ).le (exp_le_exp.2 h2) le_rfl (le_refl (d.dSplus (exp v)))
  simp only [BCell, DtCell, D, sCell]
  linarith

/-- The loss bound `Δ` of Lemma 7 for the cell `[u, v]`. -/
noncomputable def cellLoss (u v : ℝ) : ℝ :=
  (d.dV u - d.dV v) * (v - u) / 4
    + 1 / 2 * (d.Splus (exp v) - d.Splus (exp u) - d.sCell v * (exp v - exp u))

/-- **Lemma 7.** On the cell `[u, v]`, `U - ℓ ≤ Δ`. -/
theorem lemma7 {u ψ v : ℝ} (h1 : u ≤ ψ) (h2 : ψ ≤ v) :
    d.cellEnv u v ψ - d.ell ψ ≤ d.cellLoss u v := by
  have e := d.ell_sub_cellEnv u v ψ
  have a := d.shape_loss h1 h2
  have b := d.conflict_loss (u := u) h2
  unfold cellLoss
  linarith

/-! ### N1: the loss is of second order in the cell width -/

/-- `T₂ = Σ_{λⱼ>0} tⱼ²`, the constant of the conflict part. -/
noncomputable def tsq : ℝ := ∑ j, d.w j * d.lam j

theorem tsq_nonneg : 0 ≤ d.tsq :=
  Finset.sum_nonneg fun j _ => mul_nonneg (d.w_nonneg j) (d.lam_nonneg j)

/-- The effective number of coefficients grows by at most `r/4` per unit of
`ψ`. -/
theorem peff_lip {u v : ℝ} (huv : u ≤ v) :
    d.peff (exp v) - d.peff (exp u) ≤ d.r * (1 / 4 * (v - u)) := by
  rw [peff, peff, ← Finset.sum_sub_distrib, r, Finset.natCast_card_filter, Finset.sum_mul]
  apply Finset.sum_le_sum
  intro j _
  split_ifs with h
  · rw [one_mul]
    exact logistic_lip (d.lam_nonneg j) huv
  · have h0 : d.lam j = 0 := le_antisymm (not_lt.1 h) (d.lam_nonneg j)
    simp [h0]

/-- `V′` is Lipschitz with constant `r/8` (Core 05's `|V″| ≤ r/8`). -/
theorem dV_lip {u v : ℝ} (huv : u ≤ v) : d.dV u - d.dV v ≤ d.r / 8 * (v - u) := by
  unfold dV
  have := d.peff_lip huv
  linarith

/-- N1, shape part: `(V′(u) - V′(v))(v - u)/4 ≤ (r/32)(v - u)²`. -/
theorem shape_loss_sq {u v : ℝ} (huv : u ≤ v) :
    (d.dV u - d.dV v) * (v - u) / 4 ≤ d.r / 32 * (v - u) ^ 2 := by
  have := mul_le_mul_of_nonneg_right (d.dV_lip huv) (show 0 ≤ (v - u) / 4 by linarith)
  nlinarith [this]

/-- `S₊` lies below its tangent at `τ_u`. -/
theorem Splus_sub_le_tangent {τu τv : ℝ} (hu : 0 ≤ τu) (h : τu ≤ τv) :
    d.Splus τv - d.Splus τu ≤ d.dSplus τu * (τv - τu) := by
  rw [Splus, Splus, dSplus, Finset.sum_mul, ← Finset.sum_sub_distrib]
  apply Finset.sum_le_sum
  intro j _
  have hg := g_tangent (d.lam_nonneg j) hu h
  calc d.w j * (τv / (1 + d.lam j * τv)) - d.w j * (τu / (1 + d.lam j * τu))
      = d.w j * (τv / (1 + d.lam j * τv) - τu / (1 + d.lam j * τu)) := by ring
    _ ≤ d.w j * ((τv - τu) / (1 + d.lam j * τu) ^ 2) :=
        mul_le_mul_of_nonneg_left hg (d.w_nonneg j)
    _ = d.w j / (1 + d.lam j * τu) ^ 2 * (τv - τu) := by ring

/-- `S₊′` is Lipschitz on `[0, ∞)` with constant `2 T₂`. -/
theorem dSplus_sub_le {τu τv : ℝ} (hu : 0 ≤ τu) (h : τu ≤ τv) :
    d.dSplus τu - d.dSplus τv ≤ 2 * d.tsq * (τv - τu) := by
  rw [dSplus, dSplus, tsq, ← Finset.sum_sub_distrib, Finset.mul_sum, Finset.sum_mul]
  apply Finset.sum_le_sum
  intro j _
  exact dg_diff (d.lam_nonneg j) (d.w_nonneg j) hu h

/-- N1, conflict part, on the τ scale. -/
theorem conflict_gap_le {τu τv : ℝ} (hu : 0 ≤ τu) (h : τu ≤ τv) :
    1 / 2 * (d.Splus τv - d.Splus τu - d.dSplus τv * (τv - τu)) ≤ d.tsq * (τv - τu) ^ 2 := by
  have h1 := d.Splus_sub_le_tangent hu h
  have h2 := mul_le_mul_of_nonneg_right (d.dSplus_sub_le hu h) (sub_nonneg.2 h)
  nlinarith [h1, h2]

/-- N1, conflict part: at most `T₂ e^{2ψ_max} (v - u)²` for `u ≤ v ≤ ψ_max`. -/
theorem conflict_loss_sq {u v ψmax : ℝ} (huv : u ≤ v) (hv : v ≤ ψmax) :
    1 / 2 * (d.Splus (exp v) - d.Splus (exp u) - d.sCell v * (exp v - exp u))
      ≤ d.tsq * exp ψmax ^ 2 * (v - u) ^ 2 := by
  have h1 := d.conflict_gap_le (exp_pos u).le (exp_le_exp.2 huv)
  have hd0 : 0 ≤ exp v - exp u := sub_nonneg.2 (exp_le_exp.2 huv)
  have hd1 : exp v - exp u ≤ exp ψmax * (v - u) := by
    have := exp_sub_le u v
    have := mul_le_mul_of_nonneg_right (exp_le_exp.2 hv) (sub_nonneg.2 huv)
    linarith
  have hsq : (exp v - exp u) ^ 2 ≤ (exp ψmax * (v - u)) ^ 2 := pow_le_pow_left₀ hd0 hd1 2
  have h3 := mul_le_mul_of_nonneg_left hsq d.tsq_nonneg
  simp only [sCell]
  nlinarith [h1, h3]

/-- **N1.** For a cell `[u, v]` with `v ≤ ψ_max`, the Lemma 7 loss is of
second order in the width: `Δ ≤ (r/32 + T₂ e^{2ψ_max}) (v - u)²`. -/
theorem cellLoss_le_sq {u v ψmax : ℝ} (huv : u ≤ v) (hv : v ≤ ψmax) :
    d.cellLoss u v ≤ (d.r / 32 + d.tsq * exp ψmax ^ 2) * (v - u) ^ 2 := by
  have a := d.shape_loss_sq huv
  have b := d.conflict_loss_sq huv hv
  unfold cellLoss
  nlinarith [a, b]

/-- **N1, pointwise.** On a cell `[u, v]` with `v ≤ ψ_max`, the envelope
exceeds the log-marginal by at most `(r/32 + T₂ e^{2ψ_max}) (v - u)²`. -/
theorem cellEnv_sub_ell_le_sq {u ψ v ψmax : ℝ} (h1 : u ≤ ψ) (h2 : ψ ≤ v) (hv : v ≤ ψmax) :
    d.cellEnv u v ψ - d.ell ψ ≤ (d.r / 32 + d.tsq * exp ψmax ^ 2) * (v - u) ^ 2 :=
  (d.lemma7 h1 h2).trans (d.cellLoss_le_sq (h1.trans h2) hv)

end Data

end AcceptReject.IndepNormalGamma
