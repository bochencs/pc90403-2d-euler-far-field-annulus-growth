import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith

/-!
Finite real algebra in the annular Euler argument.
No assertion about analytic continuation or the nonlinear flow is formalized here.
-/
namespace RemoteEuler

/-- Imaginary-time matrix derivatives from the two row equations. -/
theorem evolution (a b c d g k : ℝ) :
    let A := -g*c
    let B := g*d
    let C := k*a
    let D := -k*b
    A*d+a*D+B*c+b*C=0 ∧
    2*a*A+2*b*B=2*g*(b*d-a*c) ∧
    2*c*C+2*d*D=2*k*(a*c-b*d) ∧
    B*d+b*D-A*c-a*C=g*(c^2+d^2)-k*(a^2+b^2) ∧
    B*a-b*A=g*(a*d+b*c) := by
  dsimp
  refine ⟨?_,?_,?_,?_,?_⟩ <;> ring

/-- First variation of h' = g(c²+d²) − k(a²+b²) at unit row lengths. -/
theorem variation (D Y : ℝ) :
    D*1+1*(-Y)-((-D)*1+1*Y)=2*(D-Y) := by ring

/-- A quotient identity used to square the direct and image separation. -/
theorem reciprocal_difference (A B : ℝ) (hA : A ≠ 0) (hB : B ≠ 0) :
    1/A^2-1/B^2=(B-A)*(B+A)/(A^2*B^2) := by
  field_simp
  ring

/-- The scale weight is min(1, source mass scale / target mass scale);
here each scale is the fourth power of a radius. -/
noncomputable def weight (x y : ℝ) := min 1 (y/x)

theorem transfer (x y z : ℝ) (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    weight x y * weight y z ≤ weight x z := by
  have p : 0 ≤ weight x y := le_min (by norm_num) (div_pos hy hx).le
  have q : 0 ≤ weight y z := le_min (by norm_num) (div_pos hz hy).le
  apply le_min
  · have bound := mul_le_mul (show weight x y ≤ 1 from min_le_left _ _)
      (show weight y z ≤ 1 from min_le_left _ _) q (by norm_num : (0:ℝ) ≤ 1)
    simpa using bound
  · have bound := mul_le_mul (show weight x y ≤ y/x from min_le_right _ _)
      (show weight y z ≤ z/y from min_le_right _ _) q (div_pos hy hx).le
    refine bound.trans_eq ?_
    field_simp

theorem chain_identity (x y z : ℝ) (hx : 0 < x) (hy : 0 < y)
    (h : z ≤ y) (g : y ≤ x) :
    weight x y * weight y z = weight x z := by
  unfold weight
  rw [min_eq_right ((div_le_one hx).mpr g), min_eq_right ((div_le_one hy).mpr h),
      min_eq_right ((div_le_one hx).mpr (h.trans g))]
  field_simp

/-- Squared length of two vectors with angle cosine c after subtraction. -/
theorem vector_lower (u v c : ℝ) (hu : 0 < u) (hv : 0 < v) (hc : c ≤ 1) :
    (u-v)^2 ≤ u^2+v^2-2*u*v*c := by
  have h := mul_nonneg (mul_pos hu hv).le (sub_nonneg.mpr hc)
  linarith

theorem annulus_gap (x : ℝ) (h : 0 < x) (g : x ≤ 3/4) :
    1 < 1/x^3-x := by
  have p : 0 < x^3 := pow_pos h 3
  have r : x^3 ≤ (3/4:ℝ)^3 := pow_le_pow_left₀ h.le g 3
  have s : (1+x)*x^3 ≤ (1+3/4:ℝ)*(3/4)^3 :=
    mul_le_mul (by linarith) r p.le (by norm_num)
  rw [lt_sub_iff_add_lt, lt_div_iff₀ p]
  linarith

#print axioms evolution
#print axioms variation
#print axioms reciprocal_difference
#print axioms transfer
#print axioms chain_identity
#print axioms vector_lower
#print axioms annulus_gap

end RemoteEuler

