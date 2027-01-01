import Mathlib

/-!
# Miscellaneous elementary facts

Small combinatorial lemmas used by several files.

* `card_block` (moved from `Core27/Lemma2.lean`, round 2c):
  `card {j : Fin n // a ≤ j} = n − a`.
-/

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

end StatFoundations
