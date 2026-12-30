import Certificates
namespace DSZ
/-- Difference of the affine endpoint field between q and q + d. -/
noncomputable def F6 (h p q : ℝ) : ℝ :=
  (27*p/192 - 27*q/16 + (315*p/64/(3*h+6*p) - 4*h+12*p) *
    (2*h-12*p+36*q))*32/15

theorem lam6 (h p q d : ℝ) (ht : h+2*p ≠ 0) :
    F6 h p (q+d) - F6 h p q =
    d*6*(-256*h^2+256*h*p-3*h+1536*p^2+99*p)/(5*(h+2*p)) := by
  have he : 3*h+6*p = 3*(h+2*p) := by ring
  unfold F6
  rw [he]
  simp only [div_eq_mul_inv, mul_inv_rev]
  linear_combination (6*d/5)*(256*h-768*p+3) * (mul_inv_cancel₀ ht)

#print axioms lam6
end DSZ
