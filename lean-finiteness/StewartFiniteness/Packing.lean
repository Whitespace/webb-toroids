/-
Packing lemma: a finite point set whose open normal cones are all "fat"
has a bounded number of points.  No measure theory, only compactness of the unit ball.
-/
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.Normed.Module.FiniteDimension

open Set Metric
open scoped RealInnerProductSpace

namespace StewartFiniteness

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The open normal cone of the point set `X` at `v`: all directions `u` in which
`v` is strictly farther out than every other point of `X`. -/
def openNormalCone (X : Set E) (v : E) : Set E :=
  {u | ∀ w ∈ X, w ≠ v → ⟪u, w⟫ < ⟪u, v⟫}

/-- Open normal cones at two different points of `X` are disjoint. -/
theorem openNormalCone_disjoint {X : Set E} {v w : E} (hv : v ∈ X) (hw : w ∈ X) (hne : v ≠ w) :
    Disjoint (openNormalCone X v) (openNormalCone X w) := by
  rw [Set.disjoint_left]
  intro u hu hu'
  exact lt_asymm (hu w hw (Ne.symm hne)) (hu' v hv hne)

/-- **Packing lemma.** For every `r > 0` there is a number `N` such that every finite set `X`
whose open normal cones each contain a ball of radius `r` centred on the unit sphere
has at most `N` points. -/
theorem card_le_of_fat_normalCones [FiniteDimensional ℝ E] {r : ℝ} (hr : 0 < r) :
    ∃ N : ℕ, ∀ X : Finset E,
      (∀ v ∈ X, ∃ c : E, ‖c‖ = 1 ∧ ball c r ⊆ openNormalCone (X : Set E) v) → X.card ≤ N := by
  obtain ⟨t, -, htfin, hcov⟩ := (isCompact_closedBall (0 : E) 1).finite_cover_balls hr
  refine ⟨htfin.toFinset.card, fun X hX => ?_⟩
  choose! c hc1 hcb using hX
  have key : ∀ v ∈ X, ∃ x ∈ htfin.toFinset, x ∈ openNormalCone (X : Set E) v := by
    intro v hv
    have hmem : c v ∈ closedBall (0 : E) 1 := by simp [hc1 v hv]
    obtain ⟨x, hx, hxb⟩ := mem_iUnion₂.mp (hcov hmem)
    refine ⟨x, by simpa using hx, hcb v hv ?_⟩
    rw [mem_ball, dist_comm]
    exact hxb
  choose! f hf hfc using key
  apply Finset.card_le_card_of_injOn f (fun v hv => hf v hv)
  intro v hv w hw hfw
  by_contra hne
  have hd := openNormalCone_disjoint (X := (X : Set E)) hv hw hne
  exact Set.disjoint_left.mp hd (hfc v hv) (hfw ▸ hfc w hw)

end StewartFiniteness
