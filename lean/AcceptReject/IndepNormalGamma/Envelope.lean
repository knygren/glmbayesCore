module

public import AcceptReject.IndepNormalGamma.Segments
public import Mathlib.Analysis.Complex.Exponential

/-!
# Core 05, Propositions 3–4: the envelope lies above the target on any grid

**Proposition 3 (decomposition).** On every segment, the log-marginal minus
the envelope splits into a shape part and a conflict part:
`ℓ - U = (V - T) + (D - B)` (`ell_sub_leftEnv`, `ell_sub_cellEnv`,
`ell_sub_rightEnv`). Together with `U = log q̃ₖ + log Mₖ` (Lemma 3, in a later
file) this is Core 05's decomposition of the log posterior into the log
proposal, the log correction `log h̃ₖ = ℓ - Uₖ` and a constant.

**Proposition 4 (bounds on the correction).** Both parts are nonpositive on
their segment, so `h̃ₖ = exp(ℓ - Uₖ) ∈ (0, 1]` (`correction_le_one`).

**The envelope on any grid** (`ell_le_env_grid`). For any anchors
`a₀, a₁, …, a_K` (no ordering is needed for the inequality) every `ψ` lies
in the left tail `ψ ≤ a₀`, the right tail `ψ ≥ a_K`, or a cell
`[a_j, a_{j+1}]`, and on that segment `ℓ(ψ) ≤ U(ψ)`. This is the statement
that the grid affects only how tight the envelope is, never its validity
(Core 05, after Theorem 2).

Nothing is assumed.
-/

@[expose] public section

namespace AcceptReject.IndepNormalGamma

namespace Data

variable (d : Data)

/-! ### Proposition 3: the decomposition on each segment -/

theorem ell_sub_leftEnv (a ψ : ℝ) :
    d.ell ψ - d.leftEnv a ψ = (d.V ψ - d.T a ψ) + (d.D ψ - d.BLeft a ψ) := by
  unfold ell leftEnv
  ring

theorem ell_sub_cellEnv (u v ψ : ℝ) :
    d.ell ψ - d.cellEnv u v ψ = (d.V ψ - min (d.T u ψ) (d.T v ψ)) + (d.D ψ - d.BCell u v ψ) := by
  unfold ell cellEnv
  ring

theorem ell_sub_rightEnv (a ψ : ℝ) :
    d.ell ψ - d.rightEnv a ψ = (d.V ψ - d.T a ψ) + (d.D ψ - d.D a) := by
  unfold ell rightEnv
  ring

/-! ### Proposition 4: the correction is a probability -/

/-- **Proposition 4.** If `ℓ ≤ U` at `ψ`, the correction `exp(ℓ - U)` lies in
`(0, 1]`. -/
theorem correction_le_one {ℓψ Uψ : ℝ} (h : ℓψ ≤ Uψ) :
    0 < Real.exp (ℓψ - Uψ) ∧ Real.exp (ℓψ - Uψ) ≤ 1 :=
  ⟨Real.exp_pos _, Real.exp_le_one_iff.2 (by linarith)⟩

/-! ### The envelope on any grid -/

open Classical in
/-- **Propositions 3–4 on any grid.** For anchors `a : Fin (K+1) → ℝ`
(`K + 1 ≥ 1` anchors), every `ψ` lies in the left tail, the right tail or a
cell, and on that segment the log-marginal lies below the envelope. -/
theorem ell_le_env_grid {K : ℕ} (a : Fin (K + 1) → ℝ) (ψ : ℝ) :
    (ψ ≤ a 0 ∧ d.ell ψ ≤ d.leftEnv (a 0) ψ) ∨
    (a (Fin.last K) ≤ ψ ∧ d.ell ψ ≤ d.rightEnv (a (Fin.last K)) ψ) ∨
    ∃ j : Fin K, a j.castSucc ≤ ψ ∧ ψ ≤ a j.succ ∧
      d.ell ψ ≤ d.cellEnv (a j.castSucc) (a j.succ) ψ := by
  by_cases h0 : ψ ≤ a 0
  · exact Or.inl ⟨h0, d.ell_le_leftEnv h0⟩
  by_cases hK : a (Fin.last K) ≤ ψ
  · exact Or.inr (Or.inl ⟨hK, d.ell_le_rightEnv hK⟩)
  rw [not_le] at h0 hK
  -- the anchors as a sequence on ℕ
  let b : ℕ → ℝ := fun i => if h : i < K + 1 then a ⟨i, h⟩ else a (Fin.last K)
  have hb : ∀ i (h : i < K + 1), b i = a ⟨i, h⟩ := by
    intro i h
    show (if h : i < K + 1 then a ⟨i, h⟩ else a (Fin.last K)) = _
    simp [h]
  have hbK : ψ < b K := by
    rw [hb K (Nat.lt_succ_self K)]
    exact hK
  have hex : ∃ i, ψ < b i := ⟨K, hbK⟩
  have hmK : Nat.find hex ≤ K := Nat.find_min' hex hbK
  have hm0 : Nat.find hex ≠ 0 := by
    intro h
    have hs := Nat.find_spec hex
    rw [h, hb 0 (Nat.succ_pos K)] at hs
    exact absurd hs (not_lt.2 h0.le)
  obtain ⟨j, hj⟩ : ∃ j, Nat.find hex = j + 1 := ⟨Nat.find hex - 1, by omega⟩
  have hjK : j < K := by omega
  have hlow : b j ≤ ψ := not_lt.1 (Nat.find_min hex (by omega))
  have hup : ψ < b (j + 1) := by
    rw [← hj]
    exact Nat.find_spec hex
  rw [hb j (by omega)] at hlow
  rw [hb (j + 1) (by omega)] at hup
  exact Or.inr (Or.inr ⟨⟨j, hjK⟩, hlow, hup.le, d.ell_le_cellEnv hlow hup.le⟩)

end Data

end AcceptReject.IndepNormalGamma
