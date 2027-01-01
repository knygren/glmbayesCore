module

public import Mathlib

/-!
# Miscellaneous elementary facts

Small combinatorial lemmas used by several files.

* `card_block` (moved from `Core27/Lemma2.lean`, round 2c):
  `card {j : Fin n // a ≤ j} = n − a`.
* `runMax`, `runMax_mono`, `runMax_eq` (moved from `Core27/Lemma2Eigen.lean`,
  round 2d): the running maximum started at `1`, which is monotone and
  reproduces a sequence that is already ascending and `≥ 1`.
-/

@[expose] public section

namespace StatFoundations

/-- The block size `card {j : Fin n // a ≤ j} = n − a`. -/
lemma card_block (n a : ℕ) : Fintype.card {j : Fin n // a ≤ (j : ℕ)} = n - a := by
  rw [Fintype.card_subtype, ← Nat.card_Ico, ← Finset.card_map Fin.valEmbedding]
  congr 1
  ext x
  simp only [Finset.mem_map, Finset.mem_filter, Finset.mem_univ, true_and,
    Fin.valEmbedding_apply, Finset.mem_Ico]
  constructor
  · rintro ⟨j, hj, rfl⟩
    exact ⟨hj, j.2⟩
  · rintro ⟨h1, h2⟩
    exact ⟨⟨x, h2⟩, h1, rfl⟩

/-- The running maximum `k 0 = 1`, `k (i+1) = max (k i) (a i)`. -/
noncomputable def runMax (a : ℕ → ℝ) : ℕ → ℝ
  | 0 => 1
  | i + 1 => max (runMax a i) (a i)

lemma runMax_mono (a : ℕ → ℝ) : Monotone (runMax a) :=
  monotone_nat_of_le_succ fun _ => le_max_left _ _

lemma runMax_eq (a : ℕ → ℝ) (m : ℕ) (ha1 : ∀ i < m, 1 ≤ a i)
    (hmono : ∀ i j, i ≤ j → j < m → a i ≤ a j) : ∀ i < m, runMax a (i + 1) = a i := by
  intro i
  induction i with
  | zero =>
    intro h
    show max 1 (a 0) = a 0
    exact max_eq_right (ha1 0 h)
  | succ i ih =>
    intro h
    show max (runMax a (i + 1)) (a (i + 1)) = a (i + 1)
    rw [ih (by omega)]
    exact max_eq_right (hmono i (i + 1) (Nat.le_succ i) h)

end StatFoundations
