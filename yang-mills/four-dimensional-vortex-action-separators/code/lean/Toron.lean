import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

namespace Wall
open Real
-- r = n-1, volume r N^4. Both planes have the same Wilson defect.
theorem toron (r N : ℝ) (hr : 0 < r) (hN : 0 < N) :
    let x := 2*π/(r*(r+1)*N^2)
    2*r*N^4 * ((1-cos (r*x)) + r*(1-cos x))/(r+1) < 4*π^2/(r+1)^2 := by
  let x := 2*π/(r*(r+1)*N^2)
  have hx : 0 < x := by unfold x; positivity
  have a := Real.one_sub_sq_div_two_lt_cos hx.ne'
  have b := Real.one_sub_sq_div_two_lt_cos (mul_pos hr hx).ne'
  have c : (1-cos (r*x)) + r*(1-cos x) < (r*x)^2/2 + r*(x^2/2) := by
    linarith [mul_lt_mul_of_pos_left a hr]
  have d := div_lt_div_of_pos_right (mul_lt_mul_of_pos_left c
    (show 0 < 2*r*N^4 by positivity)) (show 0 < r+1 by positivity)
  refine lt_of_lt_of_eq d ?_
  unfold x
  field_simp
  ring
end Wall
#print axioms Wall.toron
