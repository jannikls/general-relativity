import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Basic.Real.Basic
set_option maxHeartbeats 6000000
set_option linter.unusedVariables false
set_option linter.unusedSimpArgs false
namespace Audit
theorem cap_w1 (r b s L P J : ℝ) :
    -12*J*L*b*r^3*s + 12*J*L*b*r^2*s^2 + 12*J*L*r^4*s - 12*J*L*r^3*s^2 - 12*J*b^2*r^3 + 24*J*b^2*r^2*s - 12*J*b^2*r*s^2 + 12*J*b*r^4 - 12*J*b*r^3*s - 12*J*b*r^2*s^2 + 12*J*b*r*s^3 - 12*J*r^4*s + 24*J*r^3*s^2 - 12*J*r^2*s^3 - 12*L*P*b*r^3 + 24*L*P*b*r^2*s - 12*L*P*b*r*s^2 + 12*L*P*r^3*s - 12*L*P*r^2*s^2 = 12*r*(r - s)*(-J*L*b*r*s + J*L*r^2*s - J*b^2*r + J*b^2*s + J*b*r^2 - J*b*s^2 - J*r^2*s + J*r*s^2 - L*P*b*r + L*P*b*s + L*P*r*s) := by
  ring

theorem cap_v1 (r b s L P J : ℝ) :
    9*J*L*b^2*r^2*s - 9*J*L*b^2*r*s^2 - 9*J*L*b*r^3*s + 9*J*L*b*r*s^3 + 9*J*L*r^3*s^2 - 9*J*L*r^2*s^3 + 3*L^2*P*b*r^2*s - 3*L^2*P*b*r*s^2 = 3*L*r*s*(r - s)*(3*J*b^2 - 3*J*b*r - 3*J*b*s + 3*J*r*s + L*P*b) := by
  ring

theorem cap_z1 (r b s L P J : ℝ) :
    6*J*L*b^2*r^3*s - 6*J*L*b^2*r^2*s^2 - 6*J*L*b*r^4*s + 6*J*L*b*r^3*s^2 - 12*J*b^3*r^2*s + 12*J*b^3*r*s^2 + 24*J*b^2*r^3*s - 12*J*b^2*r^2*s^2 - 12*J*b^2*r*s^3 - 12*J*b*r^4*s - 12*J*b*r^3*s^2 + 24*J*b*r^2*s^3 + 12*J*r^4*s^2 - 12*J*r^3*s^3 - 12*L*P*b^2*r^2*s + 6*L*P*b^2*r*s^2 + 12*L*P*b*r^3*s + 6*L*P*b*r^2*s^2 - 12*L*P*r^3*s^2 = 6*r*s*(-b + r)*(-J*L*b*r^2 + J*L*b*r*s + 2*J*b^2*r - 2*J*b^2*s - 2*J*b*r^2 + 2*J*b*s^2 + 2*J*r^2*s - 2*J*r*s^2 + 2*L*P*b*r - L*P*b*s - 2*L*P*r*s) := by
  ring

theorem cap_q1 (r b s L P J : ℝ) :
    2*L^2*P*b*r*s - 2*L^2*P*r^2*s = -2*L^2*P*r*s*(-b + r) := by
  ring

theorem cap_w2 (r b s L P J : ℝ) :
    -12*J*b^2*r^3 + 24*J*b^2*r^2*s - 12*J*b^2*r*s^2 + 12*J*b*r^4 - 24*J*b*r^3*s + 12*J*b*r^2*s^2 = 12*J*b*r*(-b + r)*(r - s)^2 := by
  ring

theorem cap_v2 (r b s L P J : ℝ) :
    3*L*P*b^2*r^2 - 12*L*P*b^2*r*s + 9*L*P*b^2*s^2 + 6*L*P*b*r^2*s - 6*L*P*b*r*s^2 = 3*L*P*b*(r - s)*(b*r - 3*b*s + 2*r*s) := by
  ring

theorem cap_z2 (r b s L P J : ℝ) :
    6*J*b^3*r^2*s - 6*J*b^3*r*s^2 - 12*J*b^2*r^3*s + 12*J*b^2*r^2*s^2 + 6*J*b*r^4*s - 6*J*b*r^3*s^2 = 6*J*b*r*s*(-b + r)^2*(r - s) := by
  ring

theorem cap_q2 (r b s L P J : ℝ) :
    -4*L*P*b^2*r + 6*L*P*b^2*s + 4*L*P*b*r^2 - 8*L*P*b*r*s + 2*L*P*r^2*s = 2*L*P*(-b + r)*(2*b*r - 3*b*s + r*s) := by
  ring

theorem cap_w3 (r b s L P J : ℝ) :
    -12*J*b*r^3 + 24*J*b*r^2*s - 12*J*b*r*s^2 + 12*J*r^4 - 24*J*r^3*s + 12*J*r^2*s^2 - 12*L*P*r^3 + 12*L*P*r^2*s = 12*r*(r - s)*(-J*b*r + J*b*s + J*r^2 - J*r*s - L*P*r) := by
  ring

theorem cap_v3 (r b s L P J : ℝ) :
    3*J*L*b*r^2*s - 3*J*L*b*r*s^2 - 3*J*L*r^3*s + 3*J*L*r^2*s^2 = -3*J*L*r*s*(-b + r)*(r - s) := by
  ring

theorem cap_z3 (r b s L P J : ℝ) :
    -6*J*b^2*r^2*s + 6*J*b^2*r*s^2 + 12*J*b*r^3*s - 12*J*b*r^2*s^2 - 6*J*r^4*s + 6*J*r^3*s^2 - 6*L*P*b*r^2*s + 6*L*P*r^3*s = -6*r*s*(-b + r)*(-J*b*r + J*b*s + J*r^2 - J*r*s - L*P*r) := by
  ring

theorem cap_q3 (r b s L P J : ℝ) :
    -2*J*L*b*r^2 + 2*J*L*b*r*s + 2*J*L*r^3 - 2*J*L*r^2*s = 2*J*L*r*(-b + r)*(r - s) := by
  ring

theorem cap_w4 (r b s L P J : ℝ) :
    -12*J*b^2*r^3 + 24*J*b^2*r^2*s - 12*J*b^2*r*s^2 + 12*J*b*r^4 - 36*J*b*r^3*s + 36*J*b*r^2*s^2 - 12*J*b*r*s^3 + 12*J*r^4*s - 24*J*r^3*s^2 + 12*J*r^2*s^3 - 12*L*P*b*r^3 + 24*L*P*b*r^2*s - 12*L*P*b*r*s^2 - 12*L*P*r^3*s + 12*L*P*r^2*s^2 = 12*r*(r - s)*(-J*b^2*r + J*b^2*s + J*b*r^2 - 2*J*b*r*s + J*b*s^2 + J*r^2*s - J*r*s^2 - L*P*b*r + L*P*b*s - L*P*r*s) := by
  ring

theorem cap_v4 (r b s L P J : ℝ) :
    9*J*L*b^2*r^2*s - 18*J*L*b^2*r*s^2 + 9*J*L*b^2*s^3 - 9*J*L*b*r^3*s + 21*J*L*b*r^2*s^2 - 12*J*L*b*r*s^3 - 3*J*L*r^3*s^2 + 3*J*L*r^2*s^3 = -3*J*L*s*(-b + r)*(r - s)*(3*b*r - 3*b*s + r*s) := by
  ring

theorem cap_z4 (r b s L P J : ℝ) :
    -6*L*P*b^2*r*s^2 + 6*L*P*b*r^2*s^2 = 6*L*P*b*r*s^2*(-b + r) := by
  ring

theorem cap_q4 (r b s L P J : ℝ) :
    -6*J*L*b^2*r*s + 6*J*L*b^2*s^2 + 10*J*L*b*r^2*s - 10*J*L*b*r*s^2 - 4*J*L*r^3*s + 4*J*L*r^2*s^2 = -2*J*L*s*(-3*b + 2*r)*(-b + r)*(r - s) := by
  ring
#print axioms cap_w1
#print axioms cap_v1
#print axioms cap_z1
#print axioms cap_q1
#print axioms cap_w2
#print axioms cap_v2
#print axioms cap_z2
#print axioms cap_q2
#print axioms cap_w3
#print axioms cap_v3
#print axioms cap_z3
#print axioms cap_q3
#print axioms cap_w4
#print axioms cap_v4
#print axioms cap_z4
#print axioms cap_q4
end Audit
