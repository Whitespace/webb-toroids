/-
Rigidity in 3-space: a point is determined, up to two choices, by its distances to three
non-collinear points.  Used to show that a piece glued onto a face has finitely many positions.
-/
import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional
import Mathlib.LinearAlgebra.Dimension.Constructions
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas

open Set
open scoped RealInnerProductSpace

namespace StewartFiniteness

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem inner_sub_eq_zero_of_dist_eq {a b x y : E} (ha : dist x a = dist y a)
    (hb : dist x b = dist y b) : ⟪x - y, b - a⟫ = 0 := by
  have h1 : ‖x - a‖ ^ 2 = ‖y - a‖ ^ 2 := by rw [← dist_eq_norm, ← dist_eq_norm, ha]
  have h2 : ‖(x - a) - (b - a)‖ ^ 2 = ‖(y - a) - (b - a)‖ ^ 2 := by
    rw [sub_sub_sub_cancel_right, sub_sub_sub_cancel_right, ← dist_eq_norm, ← dist_eq_norm, hb]
  rw [norm_sub_sq_real, norm_sub_sq_real] at h2
  have e : x - y = (x - a) - (y - a) := by abel
  rw [e, inner_sub_left]
  linarith

variable [FiniteDimensional ℝ E]

/-- In 3-space, if `x ≠ y` have the same distances to three non-collinear points `a b c`,
any third point `z` with those distances is `x` or `y`. -/
theorem eq_or_eq_of_dist_eq (h3 : Module.finrank ℝ E = 3) {a b c : E}
    (hlin : LinearIndependent ℝ ![b - a, c - a]) {x y z : E}
    (hya : dist x a = dist y a) (hyb : dist x b = dist y b) (hyc : dist x c = dist y c)
    (hza : dist x a = dist z a) (hzb : dist x b = dist z b) (hzc : dist x c = dist z c)
    (hne : x ≠ y) : z = x ∨ z = y := by
  set W : Submodule ℝ E := Submodule.span ℝ (Set.range ![b - a, c - a]) with hW
  have hWrank : Module.finrank ℝ W = 2 := by
    rw [hW, finrank_span_eq_card hlin]; simp
  have hperp : Module.finrank ℝ Wᗮ = 1 := by
    have := Submodule.finrank_add_finrank_orthogonal W
    omega
  have mem : ∀ d : E, ⟪d, b - a⟫ = 0 → ⟪d, c - a⟫ = 0 → d ∈ Wᗮ := by
    intro d h1 h2
    have hle : W ≤ LinearMap.ker (innerₛₗ ℝ d) := by
      rw [hW, Submodule.span_le]
      rintro _ ⟨i, rfl⟩
      fin_cases i <;> simp [h1, h2]
    rw [Submodule.mem_orthogonal']
    intro u hu
    have := hle hu
    simpa using this
  have hd := mem (x - y) (inner_sub_eq_zero_of_dist_eq hya hyb)
    (inner_sub_eq_zero_of_dist_eq hya hyc)
  have he := mem (x - z) (inner_sub_eq_zero_of_dist_eq hza hzb)
    (inner_sub_eq_zero_of_dist_eq hza hzc)
  have hd0 : (⟨x - y, hd⟩ : Wᗮ) ≠ 0 := by
    intro h
    apply hne
    have := congrArg Subtype.val h
    simpa [sub_eq_zero] using this
  obtain ⟨l, hl⟩ := (finrank_eq_one_iff_of_nonzero' _ hd0).mp hperp ⟨x - z, he⟩
  have hl' : l • (x - y) = x - z := congrArg Subtype.val hl
  have h1 : ‖x - a‖ ^ 2 = ‖y - a‖ ^ 2 := by rw [← dist_eq_norm, ← dist_eq_norm, hya]
  have h2 : ‖x - a‖ ^ 2 = ‖z - a‖ ^ 2 := by rw [← dist_eq_norm, ← dist_eq_norm, hza]
  have ey : y - a = (x - a) - (x - y) := by abel
  have ez : z - a = (x - a) - l • (x - y) := by rw [hl']; abel
  rw [ey, norm_sub_sq_real] at h1
  rw [ez, norm_sub_sq_real, inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs] at h2
  have hpos : 0 < ‖x - y‖ ^ 2 := pow_pos (norm_pos_iff.mpr (sub_ne_zero.mpr hne)) 2
  have hll : l * (l - 1) = 0 := by
    have : (l * (l - 1)) * ‖x - y‖ ^ 2 = 0 := by linear_combination l * h1 - h2
    rcases mul_eq_zero.mp this with h | h
    · exact h
    · exact absurd h hpos.ne'
  rcases mul_eq_zero.mp hll with h | h
  · left
    rw [h, zero_smul] at hl'
    exact (sub_eq_zero.mp hl'.symm).symm
  · right
    have h1' : l = 1 := by linarith
    rw [h1', one_smul] at hl'
    exact (sub_right_injective hl').symm

/-- In 3-space the set of points with prescribed distances to three non-collinear points is
finite (it has at most two elements). -/
theorem finite_dist_fiber (h3 : Module.finrank ℝ E = 3) {a b c : E}
    (hlin : LinearIndependent ℝ ![b - a, c - a]) (r₁ r₂ r₃ : ℝ) :
    {x : E | dist x a = r₁ ∧ dist x b = r₂ ∧ dist x c = r₃}.Finite := by
  by_cases h : ∃ x ∈ {x : E | dist x a = r₁ ∧ dist x b = r₂ ∧ dist x c = r₃},
      ∃ y ∈ {x : E | dist x a = r₁ ∧ dist x b = r₂ ∧ dist x c = r₃}, x ≠ y
  · obtain ⟨x, hx, y, hy, hne⟩ := h
    refine (Set.toFinite {x, y}).subset ?_
    intro z hz
    rcases eq_or_eq_of_dist_eq h3 hlin (hx.1.trans hy.1.symm) (hx.2.1.trans hy.2.1.symm)
      (hx.2.2.trans hy.2.2.symm) (hx.1.trans hz.1.symm) (hx.2.1.trans hz.2.1.symm)
      (hx.2.2.trans hz.2.2.symm) hne with h | h <;> simp [h]
  · push_neg at h
    exact Set.Subsingleton.finite (fun x hx y hy => h x hx y hy)

end StewartFiniteness
