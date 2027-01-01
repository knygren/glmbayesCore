module

public import AcceptReject.IndepNormalGamma.Components
public import Mathlib.Tactic.LinearCombination

/-!
# Core 05, Section 3.3 and Lemmas 4–6: the envelope on each kind of segment

The envelope is built from anchors on the log-precision scale. Each segment
has its own bound; this file defines them and proves Lemmas 4–6. The grid
as a whole is assembled in `AcceptReject.IndepNormalGamma.Envelope`.

**Definitions (Section 3.3).**
* `T a ψ = V(a) + V′(a)(ψ - a)`: the tangent of `V` at the anchor `a`;
* `piece α κ ρ ψ = α + κ ψ - ρ e^ψ`: a truncated-gamma piece on the log
  scale (Section 3.2);
* interior cell `[u, v]`: slope `s = S₊′(e^v)` (`sCell`), constant
  `D̃ = -½(S₊(e^u) - s e^u)` (`DtCell`), conflict bound
  `B(ψ) = D̃ - (s/2) e^ψ` (`BCell`), envelope
  `min(T_u, T_v) - c e^ψ + B` (`cellEnv`);
* left tail `(-∞, a]`: chord slope `s_L = S₊(e^a)/e^a` (`sL`), conflict
  bound `-(s_L/2) e^ψ` (`BLeft`), envelope `T_a - c e^ψ + B` (`leftEnv`);
* right tail `[a, ∞)`: conflict bound the constant `D(a)`, envelope
  `T_a - c e^ψ + D(a)` (`rightEnv`).

**Lemma 4 (interior cell `[u, v]`).**
1. `V ≤ min(T_u, T_v)` (`V_le_min_tangent`), and the minimum switches from
   `T_u` to `T_v` at a crossing point `ψ* ∈ [u, v]` (`cell_crossing`; when
   `V′(u) = V′(v)` the two tangents coincide and any point will do).
2. `D ≤ B` on `[u, v]`, with equality at `u` (`D_le_BCell`, `D_eq_BCell`).
3. The two shapes are `V′(u)` and `V′(v)`, positive under Assumption A; the
   rate is `c + s/2 ≥ c > 0` (`cell_rho_pos`).
Hence `ℓ ≤ U` on the cell, with equality at `u` (`ell_le_cellEnv`,
`ell_eq_cellEnv`), and `U` is the smaller of two gamma pieces
(`cellEnv_eq_min_piece`).

**Lemma 5 (left tail).** `V ≤ T_a`; `D ≤ -(s_L/2) e^ψ` for `ψ ≤ a`, with
equality at `a`; shape `V′(a)`, rate `c + s_L/2 > 0`. Hence `ℓ ≤ U`
(`ell_le_leftEnv`), with equality at `a`.

**Lemma 6 (right tail).** `V ≤ T_a`; `D ≤ D(a)` for `ψ ≥ a`; shape `V′(a)`,
rate `c > 0`. Hence `ℓ ≤ U` (`ell_le_rightEnv`), with equality at `a`.

The inequalities `ℓ ≤ U` need neither Assumption A nor any ordering of the
anchors; Assumption A is used only for the positivity of the shapes.
Nothing is assumed.
-/

@[expose] public section

namespace AcceptReject.IndepNormalGamma

/-- A truncated-gamma piece on the log scale, `α + κ ψ - ρ e^ψ`
(Section 3.2). -/
noncomputable def piece (α κ ρ ψ : ℝ) : ℝ := α + κ * ψ - ρ * Real.exp ψ

namespace Data

variable (d : Data)

/-- The tangent of the shape term `V` at the anchor `a`. -/
noncomputable def T (a ψ : ℝ) : ℝ := d.V a + d.dV a * (ψ - a)

/-! ### Interior cells -/

/-- The slope `s = S₊′(e^v)` of the conflict bound on the cell `[u, v]`. -/
noncomputable def sCell (v : ℝ) : ℝ := d.dSplus (Real.exp v)

/-- The constant `D̃ = -½(S₊(e^u) - s e^u)` of the conflict bound. -/
noncomputable def DtCell (u v : ℝ) : ℝ := -(1 / 2) * (d.Splus (Real.exp u) - d.sCell v * Real.exp u)

/-- The conflict bound on the cell `[u, v]`, linear in `τ = e^ψ`. -/
noncomputable def BCell (u v ψ : ℝ) : ℝ := d.DtCell u v - d.sCell v / 2 * Real.exp ψ

/-- The envelope on the cell `[u, v]`. -/
noncomputable def cellEnv (u v ψ : ℝ) : ℝ :=
  min (d.T u ψ) (d.T v ψ) - d.c * Real.exp ψ + d.BCell u v ψ

/-! ### Tails -/

/-- The chord slope `s_L = S₊(e^a)/e^a` used in the left tail. -/
noncomputable def sL (a : ℝ) : ℝ := d.Splus (Real.exp a) / Real.exp a

/-- The conflict bound in the left tail, `-(s_L/2) e^ψ`. -/
noncomputable def BLeft (a ψ : ℝ) : ℝ := -(d.sL a / 2) * Real.exp ψ

/-- The envelope on the left tail `(-∞, a]`. -/
noncomputable def leftEnv (a ψ : ℝ) : ℝ := d.T a ψ - d.c * Real.exp ψ + d.BLeft a ψ

/-- The envelope on the right tail `[a, ∞)`. -/
noncomputable def rightEnv (a ψ : ℝ) : ℝ := d.T a ψ - d.c * Real.exp ψ + d.D a

/-! ### The shape term -/

theorem T_self (a : ℝ) : d.T a a = d.V a := by simp [T]

theorem V_le_T (a ψ : ℝ) : d.V ψ ≤ d.T a ψ := d.V_le_tangent a ψ

/-- **Lemma 4(1)**: `V` lies below both tangents of a cell. -/
theorem V_le_min_tangent (u v ψ : ℝ) : d.V ψ ≤ min (d.T u ψ) (d.T v ψ) :=
  le_min (d.V_le_T u ψ) (d.V_le_T v ψ)

/-- **Lemma 4(1), the crossing point**: on a cell `[u, v]` there is
`ψ* ∈ [u, v]` with `T_u ≤ T_v` to its left and `T_v ≤ T_u` to its right. -/
theorem cell_crossing {u v : ℝ} (huv : u ≤ v) :
    ∃ ψs ∈ Set.Icc u v, (∀ ψ, ψ ≤ ψs → d.T u ψ ≤ d.T v ψ) ∧
      (∀ ψ, ψs ≤ ψ → d.T v ψ ≤ d.T u ψ) := by
  set m := d.dV u - d.dV v with hm
  have hm0 : 0 ≤ m := by
    have := d.dV_antitone huv
    linarith
  have hlin : ∀ ψ, d.T u ψ - d.T v ψ = (d.T u u - d.T v u) + m * (ψ - u) := by
    intro ψ
    simp only [T, hm]
    ring
  have hu : d.T u u - d.T v u ≤ 0 := by
    have := d.V_le_T v u
    rw [T_self]
    linarith
  have hv : 0 ≤ d.T u v - d.T v v := by
    have := d.V_le_T u v
    rw [T_self]
    linarith
  rcases eq_or_lt_of_le hm0 with h0 | hpos
  · have hz : d.T u u - d.T v u = 0 := by
      have := hlin v
      rw [← h0] at this
      linarith
    refine ⟨u, ⟨le_rfl, huv⟩, fun ψ _ => ?_, fun ψ _ => ?_⟩
    · have := hlin ψ
      rw [← h0, hz] at this
      linarith
    · have := hlin ψ
      rw [← h0, hz] at this
      linarith
  · set ψs := u - (d.T u u - d.T v u) / m with hψs
    have e := div_mul_cancel₀ (d.T u u - d.T v u) hpos.ne'
    have key : ∀ ψ, d.T u ψ - d.T v ψ = m * (ψ - ψs) := by
      intro ψ
      rw [hlin ψ, hψs]
      linear_combination (-1 : ℝ) * e
    refine ⟨ψs, ⟨?_, ?_⟩, fun ψ hψ => ?_, fun ψ hψ => ?_⟩
    · nlinarith [key u, hu, hpos]
    · nlinarith [key v, hv, hpos]
    · nlinarith [key ψ, hpos, hψ]
    · nlinarith [key ψ, hpos, hψ]

/-! ### Lemma 4: interior cells -/

theorem sCell_nonneg (v : ℝ) : 0 ≤ d.sCell v := d.dSplus_nonneg _

/-- **Lemma 4(2)**: on `[u, v]` the conflict term lies below its bound. -/
theorem D_le_BCell {u v ψ : ℝ} (hu : u ≤ ψ) (hv : ψ ≤ v) : d.D ψ ≤ d.BCell u v ψ := by
  have h := d.Splus_line (Real.exp_pos u).le (Real.exp_le_exp.2 hu) (Real.exp_le_exp.2 hv)
    (le_refl (d.dSplus (Real.exp v)))
  simp only [D, BCell, DtCell, sCell]
  linarith

/-- **Lemma 4(2)**: equality at the left end of the cell. -/
theorem D_eq_BCell (u v : ℝ) : d.D u = d.BCell u v u := by
  simp only [D, BCell, DtCell]
  ring

/-- **Lemma 4(3)**: the common rate of the cell's pieces is positive. -/
theorem cell_rho_pos (v : ℝ) : 0 < d.c + d.sCell v / 2 := by
  have := d.sCell_nonneg v
  have := d.c_pos
  linarith

/-- **Lemma 4**: `ℓ ≤ U` on the cell `[u, v]`. -/
theorem ell_le_cellEnv {u v ψ : ℝ} (hu : u ≤ ψ) (hv : ψ ≤ v) : d.ell ψ ≤ d.cellEnv u v ψ := by
  have h1 := d.V_le_min_tangent u v ψ
  have h2 := d.D_le_BCell hu hv
  unfold ell cellEnv
  linarith

/-- **Lemma 4**: `ℓ = U` at the left end of the cell. -/
theorem ell_eq_cellEnv (u v : ℝ) : d.ell u = d.cellEnv u v u := by
  have h2 : d.T u u ≤ d.T v u := by
    rw [T_self]
    exact d.V_le_T v u
  unfold ell cellEnv
  rw [min_eq_left h2, T_self, ← D_eq_BCell]

/-- On a cell, the envelope is the smaller of the two gamma pieces of
Section 3.3 (tangent at `u` and at `v`, common rate `c + s/2`). -/
theorem cellEnv_eq_min_piece (u v ψ : ℝ) :
    d.cellEnv u v ψ =
      min (piece (d.V u - d.dV u * u + d.DtCell u v) (d.dV u) (d.c + d.sCell v / 2) ψ)
        (piece (d.V v - d.dV v * v + d.DtCell u v) (d.dV v) (d.c + d.sCell v / 2) ψ) := by
  have e1 : piece (d.V u - d.dV u * u + d.DtCell u v) (d.dV u) (d.c + d.sCell v / 2) ψ
      = d.T u ψ + (-(d.c * Real.exp ψ) + d.BCell u v ψ) := by
    simp only [piece, T, BCell]
    ring
  have e2 : piece (d.V v - d.dV v * v + d.DtCell u v) (d.dV v) (d.c + d.sCell v / 2) ψ
      = d.T v ψ + (-(d.c * Real.exp ψ) + d.BCell u v ψ) := by
    simp only [piece, T, BCell]
    ring
  rw [e1, e2, min_add_add_right]
  unfold cellEnv
  ring

/-! ### Lemma 5: the left tail -/

theorem sL_nonneg (a : ℝ) : 0 ≤ d.sL a :=
  div_nonneg (d.Splus_nonneg (Real.exp_pos a).le) (Real.exp_pos a).le

/-- **Lemma 5(2)**: for `ψ ≤ a`, the conflict term lies below the chord
bound. -/
theorem D_le_BLeft {a ψ : ℝ} (h : ψ ≤ a) : d.D ψ ≤ d.BLeft a ψ := by
  have hc := d.Splus_chord (Real.exp_pos ψ) (Real.exp_le_exp.2 h)
  have e : d.sL a * Real.exp ψ = Real.exp ψ / Real.exp a * d.Splus (Real.exp a) := by
    simp only [sL]
    ring
  simp only [D, BLeft]
  linarith

/-- **Lemma 5(2)**: equality at the anchor. -/
theorem D_eq_BLeft (a : ℝ) : d.D a = d.BLeft a a := by
  simp only [D, BLeft, sL]
  rw [show -(d.Splus (Real.exp a) / Real.exp a / 2) * Real.exp a
      = -(1 / 2) * (d.Splus (Real.exp a) / Real.exp a * Real.exp a) by ring,
    div_mul_cancel₀ _ (Real.exp_pos a).ne']

/-- **Lemma 5(3)**: the left tail's rate is positive. -/
theorem left_rho_pos (a : ℝ) : 0 < d.c + d.sL a / 2 := by
  have := d.sL_nonneg a
  have := d.c_pos
  linarith

/-- **Lemma 5**: `ℓ ≤ U` on the left tail. -/
theorem ell_le_leftEnv {a ψ : ℝ} (h : ψ ≤ a) : d.ell ψ ≤ d.leftEnv a ψ := by
  have h1 := d.V_le_T a ψ
  have h2 := d.D_le_BLeft h
  unfold ell leftEnv
  linarith

/-- **Lemma 5**: `ℓ = U` at the anchor. -/
theorem ell_eq_leftEnv (a : ℝ) : d.ell a = d.leftEnv a a := by
  unfold ell leftEnv
  rw [T_self, ← D_eq_BLeft]

/-- The left tail's envelope is the gamma piece of Section 3.3. -/
theorem leftEnv_eq_piece (a ψ : ℝ) :
    d.leftEnv a ψ = piece (d.V a - d.dV a * a) (d.dV a) (d.c + d.sL a / 2) ψ := by
  simp only [leftEnv, piece, T, BLeft]
  ring

/-! ### Lemma 6: the right tail -/

/-- **Lemma 6(2)**: for `ψ ≥ a`, `D(ψ) ≤ D(a)`. -/
theorem D_le_right {a ψ : ℝ} (h : a ≤ ψ) : d.D ψ ≤ d.D a := d.D_antitone h

/-- **Lemma 6**: `ℓ ≤ U` on the right tail. -/
theorem ell_le_rightEnv {a ψ : ℝ} (h : a ≤ ψ) : d.ell ψ ≤ d.rightEnv a ψ := by
  have h1 := d.V_le_T a ψ
  have h2 := d.D_le_right h
  unfold ell rightEnv
  linarith

/-- **Lemma 6**: `ℓ = U` at the anchor. -/
theorem ell_eq_rightEnv (a : ℝ) : d.ell a = d.rightEnv a a := by
  unfold ell rightEnv
  rw [T_self]

/-- The right tail's envelope is the gamma piece of Section 3.3. -/
theorem rightEnv_eq_piece (a ψ : ℝ) :
    d.rightEnv a ψ = piece (d.V a - d.dV a * a + d.D a) (d.dV a) d.c ψ := by
  simp only [rightEnv, piece, T]
  ring

/-! ### Positivity of the shapes (Lemmas 4(3), 5(3), 6(3)) -/

/-- Under Assumption A every piece's shape `V′(anchor)` is positive. -/
theorem shape_pos (hA : d.AssumptionA) (a : ℝ) : 0 < d.dV a := d.dV_pos hA a

end Data

end AcceptReject.IndepNormalGamma
