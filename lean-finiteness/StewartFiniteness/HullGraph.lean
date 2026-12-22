/-
Walking uphill along hull edges.  Consequence: a point set whose convex hull has at most `N`
vertices and hull edges of length at most `D` has diameter at most `2 * N * D`.
-/
import StewartFiniteness.TangentCone
import Mathlib.Analysis.InnerProductSpace.Dual
import Mathlib.Analysis.LocallyConvex.Separation

open Set
open scoped RealInnerProductSpace

namespace StewartFiniteness

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]
variable {X : Set E} {v : E}

/-- An extreme point of the convex hull of a finite set is a hull vertex in the sense of
`IsHullVertex` (it is exposed). -/
theorem isHullVertex_of_extreme (hX : X.Finite) (hv : v ∈ (convexHull ℝ X).extremePoints ℝ) :
    IsHullVertex X v := by
  have hvX : v ∈ X := extremePoints_convexHull_subset hv
  have hconv := ((convex_convexHull ℝ X).mem_extremePoints_iff_convex_diff.mp hv).2
  have hsub : convexHull ℝ (X \ {v}) ⊆ convexHull ℝ X \ {v} :=
    convexHull_min (fun w hw => ⟨subset_convexHull ℝ X hw.1, hw.2⟩) hconv
  have hnot : v ∉ convexHull ℝ (X \ {v}) := fun h => (hsub h).2 rfl
  obtain ⟨f, c, hf, hc⟩ := geometric_hahn_banach_closed_point (convex_convexHull ℝ _)
    ((hX.subset sdiff_subset).isClosed_convexHull ℝ) hnot
  refine ⟨hvX, (InnerProductSpace.toDual ℝ E).symm f, fun w hw hwv => ?_⟩
  rw [inner_sub_right, InnerProductSpace.toDual_symm_apply, InnerProductSpace.toDual_symm_apply]
  have := hf w (subset_convexHull ℝ _ ⟨hw, hwv⟩)
  linarith

omit [CompleteSpace E] in
/-- The far end of a hull edge is an extreme point of the hull. -/
theorem IsHullEdge.right_mem_extremePoints {a b : E} (h : IsHullEdge X a b) :
    b ∈ (convexHull ℝ X).extremePoints ℝ := by
  obtain ⟨-, -, hab, hext⟩ := h
  refine hext.extremePoints_subset_extremePoints ⟨right_mem_segment ℝ a b, ?_⟩
  intro x hx y hy hb
  rw [segment_eq_image'] at hx hy
  obtain ⟨θ₁, ⟨-, h1⟩, rfl⟩ := hx
  obtain ⟨θ₂, ⟨-, h2⟩, rfl⟩ := hy
  obtain ⟨p, q, hp, hq, hpq, hcomb⟩ := hb
  have hd : b - a ≠ 0 := sub_ne_zero.mpr (Ne.symm hab)
  have e : (p * θ₁ + q * θ₂ - 1) • (b - a) = 0 := by
    have : (p * θ₁ + q * θ₂ - 1) • (b - a)
        = p • (a + θ₁ • (b - a)) + q • (a + θ₂ • (b - a)) - b + ((1 - (p + q)) • a) := by module
    rw [this, hcomb, hpq, sub_self, sub_self, zero_smul, add_zero]
  have e' : p * θ₁ + q * θ₂ - 1 = 0 := (smul_eq_zero.mp e).resolve_right hd
  have hθ₁ : θ₁ = 1 := by nlinarith [mul_nonneg hq.le (sub_nonneg.mpr h2)]
  simp [hθ₁]

/-- From any extreme point `v`, no point of `X` is more than `N * D * ‖u‖` higher in direction
`u`, where `N` is the number of extreme points and `D` bounds the length of hull edges. -/
theorem inner_le_of_edge_bound (hX : X.Finite) {D : ℝ} (hD0 : 0 ≤ D)
    (hD : ∀ a b, IsHullEdge X a b → ‖b - a‖ ≤ D) (u : E) {N : ℕ}
    (hN : ∀ S : Finset E, (S : Set E) ⊆ (convexHull ℝ X).extremePoints ℝ → S.card ≤ N) :
    ∀ v ∈ (convexHull ℝ X).extremePoints ℝ, ∀ w ∈ X, ⟪u, w - v⟫ ≤ (N : ℝ) * (D * ‖u‖) := by
  classical
  have hextfin : ((convexHull ℝ X).extremePoints ℝ).Finite :=
    hX.subset extremePoints_convexHull_subset
  have hDu : 0 ≤ D * ‖u‖ := mul_nonneg hD0 (norm_nonneg _)
  let k : E → ℕ := fun v => (hextfin.toFinset.filter (fun e => ⟪u, v⟫ < ⟪u, e⟫)).card
  have main : ∀ n : ℕ, ∀ v ∈ (convexHull ℝ X).extremePoints ℝ, k v = n →
      ∀ w ∈ X, ⟪u, w - v⟫ ≤ (k v : ℝ) * (D * ‖u‖) := by
    intro n
    induction n using Nat.strong_induction_on with
    | _ n ih =>
      intro v hv hkv w hw
      have hV := isHullVertex_of_extreme hX hv
      by_cases hall : ∀ b, IsHullEdge X v b → ⟪u, b - v⟫ ≤ 0
      · have h0 : ⟪u, w - v⟫ ≤ 0 := by
          by_cases hwv : w = v
          · simp [hwv]
          · exact inner_nonpos_of_edges hX hV hall w hw hwv
        have : 0 ≤ (k v : ℝ) * (D * ‖u‖) := mul_nonneg (Nat.cast_nonneg _) hDu
        linarith
      · push_neg at hall
        obtain ⟨b, hb, hbpos⟩ := hall
        have hbext := hb.right_mem_extremePoints
        rw [inner_sub_right] at hbpos
        have hklt : k b < k v := by
          apply Finset.card_lt_card
          rw [Finset.ssubset_iff_of_subset]
          · refine ⟨b, ?_, ?_⟩
            · simp only [Finset.mem_filter, Set.Finite.mem_toFinset]
              exact ⟨hbext, by linarith⟩
            · simp
          · intro e he
            simp only [Finset.mem_filter] at he ⊢
            exact ⟨he.1, by linarith [he.2]⟩
        have ih' := ih (k b) (hkv ▸ hklt) b hbext rfl w hw
        have hedge : ⟪u, b - v⟫ ≤ D * ‖u‖ := by
          calc ⟪u, b - v⟫ ≤ ‖u‖ * ‖b - v‖ := real_inner_le_norm _ _
            _ ≤ ‖u‖ * D := mul_le_mul_of_nonneg_left (hD v b hb) (norm_nonneg _)
            _ = D * ‖u‖ := mul_comm _ _
        have hsplit : ⟪u, w - v⟫ = ⟪u, w - b⟫ + ⟪u, b - v⟫ := by
          rw [← inner_add_right]; congr 1; abel
        have hk : (k b : ℝ) + 1 ≤ k v := by exact_mod_cast hklt
        nlinarith
  intro v hv w hw
  have h1 := main (k v) v hv rfl w hw
  have h2 : (k v : ℝ) ≤ N := by
    exact_mod_cast hN _ (by
      intro e he
      have := (Finset.mem_filter.mp he).1
      exact hextfin.mem_toFinset.mp this)
  nlinarith

/-- **Diameter bound.** If the hull of the finite set `X` has at most `N` vertices and all hull
edges have length at most `D`, any two points of `X` are at most `2 * N * D` apart. -/
theorem norm_sub_le_of_edge_bound (hX : X.Finite) {D : ℝ} (hD0 : 0 ≤ D)
    (hD : ∀ a b, IsHullEdge X a b → ‖b - a‖ ≤ D) {N : ℕ}
    (hN : ∀ S : Finset E, (S : Set E) ⊆ (convexHull ℝ X).extremePoints ℝ → S.card ≤ N) :
    ∀ x ∈ X, ∀ y ∈ X, ‖y - x‖ ≤ 2 * N * D := by
  intro x hx y hy
  obtain ⟨v, hv⟩ := (hX.isCompact_convexHull ℝ).extremePoints_nonempty
    ⟨x, subset_convexHull ℝ X hx⟩
  have h1 := inner_le_of_edge_bound hX hD0 hD (y - x) hN v hv y hy
  have h2 := inner_le_of_edge_bound hX hD0 hD (-(y - x)) hN v hv x hx
  rw [norm_neg, inner_neg_left] at h2
  have hsq : ‖y - x‖ * ‖y - x‖ = ⟪y - x, y - v⟫ - ⟪y - x, x - v⟫ := by
    rw [← inner_sub_right, ← real_inner_self_eq_norm_mul_norm]; congr 1; abel
  by_cases h0 : ‖y - x‖ = 0
  · rw [h0]; positivity
  · have hpos : 0 < ‖y - x‖ := lt_of_le_of_ne (norm_nonneg _) (Ne.symm h0)
    have : ‖y - x‖ * ‖y - x‖ ≤ (2 * N * D) * ‖y - x‖ := by nlinarith
    exact le_of_mul_le_mul_right this hpos

end StewartFiniteness
