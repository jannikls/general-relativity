import Mathlib
namespace Frame

/-- At the optimal constant frame the square of the norm bound is (D+u)/2.
Here u + iv is the mean potential and S bounds the nonconstant mean square. -/
theorem balanced {u v S D : ℝ} (hd : 0 < D) (hs : D^2 = u^2 + v^2 + S) :
    ((D+u)^2 + v^2 + S)/(4*D) = (D+u)/2 := by
  rw [div_eq_iff (by positivity)]
  linarith

theorem optimal {u v S D A : ℝ} (h : 0 < A) (hs : D^2 = u^2 + v^2 + S) :
    (D+u)/2 ≤ ((A+u)^2 + v^2 + S)/(4*A) := by
  rw [le_div_iff₀ (by positivity)]
  linarith [sq_nonneg (D-A)]

theorem increasing {x y s : ℝ} (h : x ≤ y) (hs : 0 ≤ s) :
    Real.sqrt (x^2+s) + x ≤ Real.sqrt (y^2+s) + y := by
  have a := Real.sq_sqrt (add_nonneg (sq_nonneg x) hs)
  have b := Real.sq_sqrt (add_nonneg (sq_nonneg y) hs)
  have z : 0 ≤ Real.sqrt (y^2+s) + y := by
    have q : |y| ≤ Real.sqrt (y^2+s) := by
      rw [← Real.sqrt_sq_eq_abs]
      exact Real.sqrt_le_sqrt (by linarith)
    linarith [neg_le_abs y]
  have w := mul_nonneg (sub_nonneg.mpr h) z
  have t : Real.sqrt (x^2+s) ≤ Real.sqrt (y^2+s) + y - x := by
    nlinarith [Real.sqrt_nonneg (y^2+s)]
  linarith

theorem twoPoles {u : ℝ} (hm : u ≠ 1) (hp : u ≠ -1) (hu : u ≠ 0) :
    -1/(2*(1-(u+1/u)/2)) = u/(u-1)^2 ∧
    -1/(2*(1+(u+1/u)/2)) = -u/(u+1)^2 := by
  have a : u-1 ≠ 0 := sub_ne_zero.mpr hm
  have b : u+1 ≠ 0 := by intro e; apply hp; linarith
  have p : 1-(u+1/u)/2 = -(u-1)^2/(2*u) := by field_simp; ring
  have q : 1+(u+1/u)/2 = (u+1)^2/(2*u) := by field_simp; ring
  rw [p,q]
  constructor <;> field_simp

/-- For the negative t half-line both signs in the scaled fermion identity reverse. -/
theorem fermiAdverse {t u z b Γ : ℝ} (ht : t ≤ 0) (hz : 0 ≤ z)
    (hb : 0 ≤ b) (hg : 0 ≤ Γ) (h1 : Γ ≤ 1) (h : u ≤ b) :
    t*b ≤ t*Γ*(u-z) := by
  have hr : Γ*(u-z) ≤ b := by
    calc
      _ ≤ Γ*b := mul_le_mul_of_nonneg_left (by linarith) hg
      _ ≤ b := by linarith [mul_nonneg (sub_nonneg.mpr h1) hb]
  nlinarith [mul_nonneg (neg_nonneg.mpr ht) (sub_nonneg.mpr hr)]

#print axioms balanced
#print axioms optimal
#print axioms increasing
#print axioms twoPoles
#print axioms fermiAdverse
end Frame
