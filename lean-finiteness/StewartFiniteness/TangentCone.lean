/-
The corner of a convex polytope is spanned by its edges at that corner.

`X` is a finite point set, `v` a vertex of its convex hull.  Main result
(`inner_neg_of_edges`): a direction `u` that goes strictly downhill along every hull edge
at `v` goes strictly downhill towards every other point of `X`.  In other words the open
normal cone at `v` is cut out by the hull edges at `v` alone.
-/
import Mathlib.Analysis.Convex.KreinMilman
import Mathlib.Analysis.Convex.Topology
import Mathlib.Analysis.InnerProductSpace.Basic

open Set
open scoped RealInnerProductSpace

namespace StewartFiniteness

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- `v` is a vertex of the convex hull of `X`: some linear functional is strictly
largest at `v` among the points of `X`. -/
def IsHullVertex (X : Set E) (v : E) : Prop :=
  v ∈ X ∧ ∃ u : E, ∀ w ∈ X, w ≠ v → ⟪u, w - v⟫ < 0

/-- `[a, b]` is an edge of the convex hull of `X`: `a ≠ b` are points of `X` and the
segment is an extreme subset (a face) of the hull. -/
def IsHullEdge (X : Set E) (a b : E) : Prop :=
  a ∈ X ∧ b ∈ X ∧ a ≠ b ∧ IsExtreme ℝ (convexHull ℝ X) (segment ℝ a b)

/-- The cone with apex `0` over the set `B`, apex included. -/
def coneOver (B : Set E) : Set E := {y | y = 0 ∨ ∃ s : ℝ, 0 < s ∧ ∃ q ∈ B, y = s • q}

theorem coneOver_smul {B : Set E} {y : E} (hy : y ∈ coneOver B) {a : ℝ} (ha : 0 ≤ a) :
    a • y ∈ coneOver B := by
  rcases ha.eq_or_lt with rfl | ha
  · left; simp
  rcases hy with rfl | ⟨s, hs, q, hq, rfl⟩
  · left; simp
  · exact Or.inr ⟨a * s, mul_pos ha hs, q, hq, by rw [smul_smul]⟩

theorem coneOver_add {B : Set E} (hB : Convex ℝ B) {y₁ y₂ : E} (h₁ : y₁ ∈ coneOver B)
    (h₂ : y₂ ∈ coneOver B) : y₁ + y₂ ∈ coneOver B := by
  rcases h₁ with rfl | ⟨s₁, hs₁, q₁, hq₁, rfl⟩
  · simpa using h₂
  rcases h₂ with rfl | ⟨s₂, hs₂, q₂, hq₂, rfl⟩
  · rw [add_zero]; exact Or.inr ⟨s₁, hs₁, q₁, hq₁, rfl⟩
  have hT : 0 < s₁ + s₂ := add_pos hs₁ hs₂
  have e₁ : (s₁ + s₂) * (s₁ / (s₁ + s₂)) = s₁ := by field_simp
  have e₂ : (s₁ + s₂) * (s₂ / (s₁ + s₂)) = s₂ := by field_simp
  refine Or.inr ⟨s₁ + s₂, hT, (s₁ / (s₁ + s₂)) • q₁ + (s₂ / (s₁ + s₂)) • q₂,
    hB hq₁ hq₂ (div_nonneg hs₁.le hT.le) (div_nonneg hs₂.le hT.le) (by field_simp), ?_⟩
  rw [smul_add, smul_smul, smul_smul, e₁, e₂]

/-- If two points of the cone over `B` add up to a multiple of an extreme point `p` of `B`,
the first one lies on the ray through `p`. -/
theorem ray_of_add_eq {B : Set E} {u₀ p : E} (hu : ∀ q ∈ B, ⟪u₀, q⟫ = -1)
    (hp : p ∈ B.extremePoints ℝ) {y₁ y₂ : E} (h₁ : y₁ ∈ coneOver B) (h₂ : y₂ ∈ coneOver B)
    {T : ℝ} (h : y₁ + y₂ = T • p) : y₁ = 0 ∨ ∃ s : ℝ, 0 < s ∧ y₁ = s • p := by
  rcases h₁ with rfl | ⟨s₁, hs₁, q₁, hq₁, rfl⟩
  · left; rfl
  right
  refine ⟨s₁, hs₁, ?_⟩
  congr 1
  rcases h₂ with rfl | ⟨s₂, hs₂, q₂, hq₂, rfl⟩
  · rw [add_zero] at h
    have hT : s₁ = T := by
      have := congrArg (fun x => ⟪u₀, x⟫) h
      simp only [inner_smul_right, hu q₁ hq₁, hu p hp.1] at this
      linarith
    subst hT
    exact smul_right_injective E hs₁.ne' h
  · have hT : s₁ + s₂ = T := by
      have := congrArg (fun x => ⟪u₀, x⟫) h
      simp only [inner_add_right, inner_smul_right, hu q₁ hq₁, hu q₂ hq₂, hu p hp.1] at this
      linarith
    subst hT
    have hpos : 0 < s₁ + s₂ := add_pos hs₁ hs₂
    have hmem : p ∈ openSegment ℝ q₁ q₂ := by
      refine ⟨s₁ / (s₁ + s₂), s₂ / (s₁ + s₂), div_pos hs₁ hpos, div_pos hs₂ hpos,
        by field_simp, ?_⟩
      have hp' : (s₁ + s₂)⁻¹ • (s₁ • q₁ + s₂ • q₂) = p := by
        rw [h, smul_smul, inv_mul_cancel₀ hpos.ne', one_smul]
      rw [← hp', smul_add, smul_smul, smul_smul, div_eq_inv_mul, div_eq_inv_mul]
    exact hp.2 hq₁ hq₂ hmem

section Main

variable {X : Set E} {v u₀ : E}

/-- The directions from `v` to the other points of `X`, scaled to height `-1` under `u₀`,
and their convex hull: a cross-section of the corner at `v`. -/
noncomputable def baseSet (X : Set E) (v u₀ : E) : Set E :=
  convexHull ℝ ((fun w => (⟪u₀, v - w⟫)⁻¹ • (w - v)) '' (X \ {v}))

theorem pos_height (h₀ : ∀ w ∈ X, w ≠ v → ⟪u₀, w - v⟫ < 0) {w : E} (hw : w ∈ X)
    (hwv : w ≠ v) : 0 < ⟪u₀, v - w⟫ := by
  have := h₀ w hw hwv
  rw [← neg_sub, inner_neg_right] at this
  linarith

theorem inner_baseSet (h₀ : ∀ w ∈ X, w ≠ v → ⟪u₀, w - v⟫ < 0) :
    ∀ q ∈ baseSet X v u₀, ⟪u₀, q⟫ = -1 := by
  have hconv : Convex ℝ {q : E | ⟪u₀, q⟫ = -1} := by
    intro x hx y hy a b _ _ hab
    simp only [mem_ofPred_eq] at hx hy ⊢
    rw [inner_add_right, inner_smul_right, inner_smul_right, hx, hy]
    linarith
  refine convexHull_min ?_ hconv
  rintro _ ⟨w, ⟨hw, hwv⟩, rfl⟩
  have hpos := pos_height h₀ hw hwv
  have e : ⟪u₀, w - v⟫ = -⟪u₀, v - w⟫ := by rw [← inner_neg_right, neg_sub]
  simp only [mem_ofPred_eq, inner_smul_right, e]
  field_simp

theorem sub_combo (x y v : E) {a c : ℝ} (hac : a + c = 1) :
    a • x + c • y - v = a • (x - v) + c • (y - v) := by
  have : a • x + c • y - v = a • (x - v) + c • (y - v) + ((a + c) • v - v) := by module
  rw [this, hac, one_smul, sub_self, add_zero]

theorem sub_mem_coneOver (h₀ : ∀ w ∈ X, w ≠ v → ⟪u₀, w - v⟫ < 0) :
    ∀ x ∈ convexHull ℝ X, x - v ∈ coneOver (baseSet X v u₀) := by
  have hBc : Convex ℝ (baseSet X v u₀) := convex_convexHull ℝ _
  have hconv : Convex ℝ {x : E | x - v ∈ coneOver (baseSet X v u₀)} := by
    intro x hx y hy a b ha hb hab
    simp only [mem_ofPred_eq] at hx hy ⊢
    rw [sub_combo x y v hab]
    exact coneOver_add hBc (coneOver_smul hx ha) (coneOver_smul hy hb)
  refine convexHull_min ?_ hconv
  intro w hw
  by_cases hwv : w = v
  · left; simp [hwv]
  · have hpos := pos_height h₀ hw hwv
    refine Or.inr ⟨⟪u₀, v - w⟫, hpos, _, subset_convexHull ℝ _ ⟨w, ⟨hw, hwv⟩, rfl⟩, ?_⟩
    rw [smul_smul, mul_inv_cancel₀ hpos.ne', one_smul]

/-- Every extreme point of the cross-section is the direction of a hull edge at `v`. -/
theorem exists_edge_of_extreme (hX : X.Finite) (hv : v ∈ X)
    (h₀ : ∀ w ∈ X, w ≠ v → ⟪u₀, w - v⟫ < 0) {p : E}
    (hp : p ∈ (baseSet X v u₀).extremePoints ℝ) :
    ∃ b, IsHullEdge X v b ∧ ∃ s : ℝ, 0 < s ∧ b - v = s • p := by
  have hu := inner_baseSet h₀
  have hBc : Convex ℝ (baseSet X v u₀) := convex_convexHull ℝ _
  have hp0 : p ≠ 0 := by
    rintro rfl
    have := hu 0 hp.1
    simp at this
  have gval : ∀ (x : E) (s : ℝ), x - v = s • p → ⟪u₀, v - x⟫ = s := by
    intro x s hx
    rw [← neg_sub, inner_neg_right, hx, inner_smul_right, hu p hp.1]
    ring
  obtain ⟨w₀, ⟨hw₀, hw₀v⟩, hw₀p⟩ := extremePoints_convexHull_subset hp
  have hpos₀ := pos_height h₀ hw₀ hw₀v
  let R : Set E := {w | w ∈ X ∧ ∃ s : ℝ, 0 < s ∧ w - v = s • p}
  have hRfin : R.Finite := hX.subset (fun w hw => hw.1)
  have hw₀R : w₀ ∈ R :=
    ⟨hw₀, ⟪u₀, v - w₀⟫, hpos₀, by
      rw [← hw₀p]; simp only; rw [smul_smul, mul_inv_cancel₀ hpos₀.ne', one_smul]⟩
  obtain ⟨b, hbR, hbmax⟩ := Set.exists_max_image R (fun w => ⟪u₀, v - w⟫) hRfin ⟨w₀, hw₀R⟩
  obtain ⟨hbX, sb, hsb, hbp⟩ := hbR
  have hbv : v ≠ b := by
    rintro rfl
    rw [sub_self] at hbp
    exact (smul_ne_zero hsb.ne' hp0) hbp.symm
  -- one half of a convex combination that lands on the ray stays below `b`
  have aux : ∀ (x y : E) (a c : ℝ), 0 ≤ a → 0 ≤ c →
      x - v ∈ coneOver (baseSet X v u₀) → y - v ∈ coneOver (baseSet X v u₀) →
      ((∃ s : ℝ, 0 < s ∧ x - v = s • p) → ⟪u₀, v - x⟫ ≤ sb) →
      ∀ T : ℝ, a • (x - v) + c • (y - v) = T • p → a * ⟪u₀, v - x⟫ ≤ a * sb := by
    intro x y a c ha hc hxK hyK hxr T hT
    rcases ha.eq_or_lt with rfl | ha'
    · simp
    apply mul_le_mul_of_nonneg_left _ ha
    rcases ray_of_add_eq hu hp (coneOver_smul hxK ha) (coneOver_smul hyK hc) hT with
      h0 | ⟨s', hs', hs'x⟩
    · have h1 : x - v = 0 := by simpa [ha'.ne'] using h0
      rw [← neg_sub, h1, neg_zero, inner_zero_right]
      exact hsb.le
    · apply hxr
      refine ⟨s' / a, div_pos hs' ha', ?_⟩
      rw [div_eq_inv_mul, ← smul_smul, ← hs'x, smul_smul, inv_mul_cancel₀ ha'.ne', one_smul]
  have hF3 : ∀ x ∈ convexHull ℝ X, (∃ s : ℝ, 0 < s ∧ x - v = s • p) → ⟪u₀, v - x⟫ ≤ sb := by
    have hconv : Convex ℝ {x : E | x - v ∈ coneOver (baseSet X v u₀) ∧
        ((∃ s : ℝ, 0 < s ∧ x - v = s • p) → ⟪u₀, v - x⟫ ≤ sb)} := by
      intro x hx y hy a c ha hc hac
      obtain ⟨hxK, hxr⟩ := hx
      obtain ⟨hyK, hyr⟩ := hy
      have hdecomp := sub_combo x y v hac
      refine ⟨by rw [hdecomp]; exact coneOver_add hBc (coneOver_smul hxK ha) (coneOver_smul hyK hc),
        ?_⟩
      rintro ⟨s, hs, hsx⟩
      rw [hdecomp] at hsx
      have hg : ⟪u₀, v - (a • x + c • y)⟫ = a * ⟪u₀, v - x⟫ + c * ⟪u₀, v - y⟫ := by
        have : v - (a • x + c • y) = a • (v - x) + c • (v - y) + (v - (a + c) • v) := by module
        rw [this, hac, one_smul, sub_self, add_zero, inner_add_right, inner_smul_right,
          inner_smul_right]
      rw [hg]
      have hx' := aux x y a c ha hc hxK hyK hxr s hsx
      have hy' := aux y x c a hc ha hyK hxK hyr s (by rw [add_comm]; exact hsx)
      calc a * ⟪u₀, v - x⟫ + c * ⟪u₀, v - y⟫ ≤ a * sb + c * sb := add_le_add hx' hy'
        _ = sb := by rw [← add_mul, hac, one_mul]
    intro x hx
    refine (convexHull_min ?_ hconv hx).2
    intro w hw
    refine ⟨sub_mem_coneOver h₀ w (subset_convexHull ℝ X hw), ?_⟩
    rintro ⟨s, hs, hws⟩
    exact (hbmax w ⟨hw, s, hs, hws⟩).trans_eq (gval b sb hbp)
  refine ⟨b, ⟨hv, hbX, hbv, ?_⟩, sb, hsb, hbp⟩
  refine ⟨(convex_convexHull ℝ X).segment_subset (subset_convexHull ℝ X hv)
    (subset_convexHull ℝ X hbX), ?_⟩
  intro x hx y hy z hz hzxy
  obtain ⟨a, c, ha, hc, hac, rfl⟩ := hzxy
  obtain ⟨θ, hθ0, hθ1, hzθ⟩ : ∃ θ : ℝ, 0 ≤ θ ∧ θ ≤ 1 ∧ a • x + c • y - v = θ • (b - v) := by
    rw [segment_eq_image'] at hz
    obtain ⟨θ, ⟨h0, h1⟩, hθ⟩ := hz
    exact ⟨θ, h0, h1, by rw [← hθ]; simp⟩
  rw [sub_combo x y v hac, hbp, smul_smul] at hzθ
  rcases ray_of_add_eq hu hp (coneOver_smul (sub_mem_coneOver h₀ x hx) ha.le)
    (coneOver_smul (sub_mem_coneOver h₀ y hy) hc.le) hzθ with h0 | ⟨s', hs', hs'x⟩
  · have h1 : x - v = 0 := by simpa [ha.ne'] using h0
    rw [sub_eq_zero.mp h1]
    exact left_mem_segment ℝ v b
  · have hxs : x - v = (s' / a) • p := by
      rw [div_eq_inv_mul, ← smul_smul, ← hs'x, smul_smul, inv_mul_cancel₀ ha.ne', one_smul]
    have hle : s' / a ≤ sb := by
      have := hF3 x hx ⟨s' / a, div_pos hs' ha, hxs⟩
      rwa [gval x _ hxs] at this
    rw [segment_eq_image']
    refine ⟨(s' / a) / sb, ⟨div_nonneg (div_pos hs' ha).le hsb.le, (div_le_one hsb).mpr hle⟩, ?_⟩
    simp only
    rw [hbp, smul_smul, div_mul_cancel₀ _ hsb.ne', ← hxs]
    abel

/-- **The corner is spanned by its edges.** Let `C` be a convex set closed under positive
scaling.  If `C` contains the direction of every hull edge at the hull vertex `v`, it contains
the direction from `v` to every other point of `X`. -/
theorem sub_mem_of_edges (hX : X.Finite) (hv : IsHullVertex X v) {C : Set E} (hC : Convex ℝ C)
    (hCs : ∀ x ∈ C, ∀ s : ℝ, 0 < s → s • x ∈ C) (h : ∀ b, IsHullEdge X v b → b - v ∈ C) :
    ∀ w ∈ X, w ≠ v → w - v ∈ C := by
  obtain ⟨hvX, u₀, h₀⟩ := hv
  intro w hw hwv
  have hPfin : ((fun w => (⟪u₀, v - w⟫)⁻¹ • (w - v)) '' (X \ {v})).Finite :=
    (hX.subset sdiff_subset).image _
  have hBcomp : IsCompact (baseSet X v u₀) := hPfin.isCompact_convexHull ℝ
  have hext : (baseSet X v u₀).extremePoints ℝ ⊆ C := by
    intro p hp
    obtain ⟨b, hb, s, hs, hbp⟩ := exists_edge_of_extreme hX hvX h₀ hp
    have h1 := hCs _ (h b hb) s⁻¹ (inv_pos.mpr hs)
    rwa [hbp, smul_smul, inv_mul_cancel₀ hs.ne', one_smul] at h1
  have hKM := closure_convexHull_extremePoints hBcomp (convex_convexHull ℝ _)
  have hextfin : ((baseSet X v u₀).extremePoints ℝ).Finite :=
    hPfin.subset extremePoints_convexHull_subset
  have hBsub : baseSet X v u₀ ⊆ C := by
    rw [← hKM, (hextfin.isClosed_convexHull ℝ).closure_eq]
    exact convexHull_min hext hC
  have hpos := pos_height h₀ hw hwv
  have hq := hCs _ (hBsub (subset_convexHull ℝ _ ⟨w, ⟨hw, hwv⟩, rfl⟩)) _ hpos
  simp only at hq
  rwa [smul_smul, mul_inv_cancel₀ hpos.ne', one_smul] at hq

/-- If `u` is strictly decreasing along every hull edge at the hull vertex `v`, then `v` is the
unique point of `X` farthest in direction `u`. -/
theorem inner_neg_of_edges (hX : X.Finite) (hv : IsHullVertex X v) {u : E}
    (hu : ∀ b, IsHullEdge X v b → ⟪u, b - v⟫ < 0) : ∀ w ∈ X, w ≠ v → ⟪u, w - v⟫ < 0 := by
  have hC : Convex ℝ {q : E | ⟪u, q⟫ < 0} := by
    intro x hx y hy a b ha hb hab
    simp only [mem_ofPred_eq] at hx hy ⊢
    rw [inner_add_right, inner_smul_right, inner_smul_right]
    rcases ha.eq_or_lt with rfl | ha'
    · have hb1 : b = 1 := by linarith
      simp [hb1, hy]
    · nlinarith [mul_neg_of_pos_of_neg ha' hx, mul_nonpos_of_nonneg_of_nonpos hb hy.le]
  refine sub_mem_of_edges hX hv hC ?_ hu
  intro x hx s hs
  simp only [mem_ofPred_eq, inner_smul_right] at hx ⊢
  exact mul_neg_of_pos_of_neg hs hx

/-- If `u` does not increase along any hull edge at the hull vertex `v`, then `v` is a point
of `X` farthest in direction `u`. -/
theorem inner_nonpos_of_edges (hX : X.Finite) (hv : IsHullVertex X v) {u : E}
    (hu : ∀ b, IsHullEdge X v b → ⟪u, b - v⟫ ≤ 0) : ∀ w ∈ X, w ≠ v → ⟪u, w - v⟫ ≤ 0 := by
  have hC : Convex ℝ {q : E | ⟪u, q⟫ ≤ 0} := by
    intro x hx y hy a b ha hb hab
    simp only [mem_ofPred_eq] at hx hy ⊢
    rw [inner_add_right, inner_smul_right, inner_smul_right]
    nlinarith [mul_nonpos_of_nonneg_of_nonpos ha hx, mul_nonpos_of_nonneg_of_nonpos hb hy]
  refine sub_mem_of_edges hX hv hC ?_ hu
  intro x hx s hs
  simp only [mem_ofPred_eq, inner_smul_right] at hx ⊢
  exact mul_nonpos_of_nonneg_of_nonpos hs.le hx

end Main

end StewartFiniteness
