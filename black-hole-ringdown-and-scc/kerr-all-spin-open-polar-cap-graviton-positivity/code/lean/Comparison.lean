import Barrier
open Set
namespace BarrierPanels
set_option maxHeartbeats 1500000

/-- For A=(i+j)(1-C²), B=4(1+C), the transfer loss per index step is B²/(2A). -/
theorem transfer {x A B : ℝ} (hx : x^2 < 1) (ha : 0 < A) (hb : B^2 ≤ A^2) :
    -(B^2/(2*A)) ≤ (A*x^2 - B*x)/(1-x^2) := by
  rw [le_div_iff₀ (by linarith : 0 < 1-x^2)]
  field_simp
  nlinarith only [sq_nonneg (A*x-B), mul_le_mul_of_nonneg_right hb (sq_nonneg x)]

/-- The nonnegative angular remainder after dropping the reciprocal weight
    on a square. The extra 4u² is slack in the kinetic estimate. -/
theorem kinetic {x u c : ℝ} (hc : 0 ≤ c) (hu : c < 1) :
    -(4*(1+c)/(1-c))*u^2 ≤ (x+2*u)^2+4*c*u*x-c^2*x^2 := by
  have hh : 0 < 1+c := by linarith
  have hd : 0 < 1-c := by linarith
  field_simp
  nlinarith only [mul_nonneg hh.le (sq_nonneg ((1-c)*x+2*u)),
    mul_nonneg hd.le (sq_nonneg (2*u))]

/-- At fixed normalized frequency y, putting s=m|y| gives
    f(s)=2s/(1-exp(-2πs)). This comparison controls its scale factor. -/
theorem thermalScale {x y t : ℝ} (hx : 0 < x) (hxy : x ≤ y) (ht : 0 < t) :
    2*y / (1 - Real.exp (-t*y)) ≤ (y/x) * (2*x / (1 - Real.exp (-t*x))) := by
  have hp : 0 < 1 - Real.exp (-t*x) := by
    rw [sub_pos, Real.exp_lt_one_iff]
    nlinarith
  have h : 1 - Real.exp (-t*x) ≤ 1 - Real.exp (-t*y) := by
    apply sub_le_sub_left
    apply Real.exp_le_exp.mpr
    nlinarith
  calc
    _ ≤ 2*y/(1-Real.exp (-t*x)) := div_le_div_of_nonneg_left (by linarith) hp h
    _ = _ := by field_simp

end BarrierPanels
#print axioms BarrierPanels.transfer
#print axioms BarrierPanels.kinetic
#print axioms BarrierPanels.thermalScale
