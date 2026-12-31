import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Basic.Real.Basic
set_option maxHeartbeats 6000000
set_option linter.unusedVariables false
set_option linter.unusedSimpArgs false
namespace Audit
theorem source_w1 (r b s L l : ℝ) :
    12*r*(r - s)*(-L*b*l*r*s - L*b*r^2 + L*b*r*s + L*l*r^2*s + L*r^2*s - b^2*l*r + b^2*l*s + b*l*r^2 - b*l*s^2 - l*r^2*s + l*r*s^2) = 12*r^4*(-L*b + L*l*s + L*s + b*l - l*s) + r^3*(-12*L*b*l*s + 24*L*b*s - 12*L*l*s^2 - 12*L*s^2 - 12*b^2*l - 12*b*l*s + 24*l*s^2) + r^2*(12*L*b*l*s^2 - 12*L*b*s^2 + 24*b^2*l*s - 12*b*l*s^2 - 12*l*s^3) + r*(-12*b^2*l*s^2 + 12*b*l*s^3) := by
  ring

theorem source_v1 (r b s L l : ℝ) :
    3*L*r*s*(r - s)*(L*b*r + 3*b^2*l - 3*b*l*r - 3*b*l*s + 3*l*r*s) = 3*L*r^3*s*(L*b - 3*b*l + 3*l*s) + r^2*(-3*L^2*b*s^2 + 9*L*b^2*l*s - 9*L*l*s^3) + r*(-9*L*b^2*l*s^2 + 9*L*b*l*s^3) := by
  ring

theorem source_z1 (r b s L l : ℝ) :
    6*r*s*(-b + r)*(-L*b*l*r^2 + L*b*l*r*s + 2*L*b*r^2 - L*b*r*s - 2*L*r^2*s + 2*b^2*l*r - 2*b^2*l*s - 2*b*l*r^2 + 2*b*l*s^2 + 2*l*r^2*s - 2*l*r*s^2) = 6*r^4*s*(-L*b*l + 2*L*b - 2*L*s - 2*b*l + 2*l*s) + r^3*(6*L*b^2*l*s - 12*L*b^2*s + 6*L*b*l*s^2 + 6*L*b*s^2 + 24*b^2*l*s - 12*b*l*s^2 - 12*l*s^3) + r^2*(-6*L*b^2*l*s^2 + 6*L*b^2*s^2 - 12*b^3*l*s - 12*b^2*l*s^2 + 24*b*l*s^3) + r*(12*b^3*l*s^2 - 12*b^2*l*s^3) := by
  ring

theorem source_q1 (r b s L l : ℝ) :
    -2*L^2*r^2*s*(-b + r) = 2*L^2*b*r^2*s - 2*L^2*r^3*s := by
  ring

theorem source_w2 (r b s L l : ℝ) :
    12*b*l*r*(-b + r)*(r - s)^2 = -12*b^2*l*r*s^2 + 12*b*l*r^4 + r^3*(-12*b^2*l - 24*b*l*s) + r^2*(24*b^2*l*s + 12*b*l*s^2) := by
  ring

theorem source_v2 (r b s L l : ℝ) :
    3*L*b*r*(r - s)*(b*r - 3*b*s + 2*r*s) = 9*L*b^2*r*s^2 + 3*L*b*r^3*(b + 2*s) + r^2*(-12*L*b^2*s - 6*L*b*s^2) := by
  ring

theorem source_z2 (r b s L l : ℝ) :
    6*b*l*r*s*(-b + r)^2*(r - s) = -6*b^3*l*r*s^2 + 6*b*l*r^4*s + r^3*(-12*b^2*l*s - 6*b*l*s^2) + r^2*(6*b^3*l*s + 12*b^2*l*s^2) := by
  ring

theorem source_q2 (r b s L l : ℝ) :
    2*L*r*(-b + r)*(2*b*r - 3*b*s + r*s) = 6*L*b^2*r*s + 2*L*r^3*(2*b + s) + r^2*(-4*L*b^2 - 8*L*b*s) := by
  ring

theorem source_w3 (r b s L l : ℝ) :
    12*r*(r - s)*(-L*r^2 - b*l*r + b*l*s + l*r^2 - l*r*s) = -12*b*l*r*s^2 + 12*r^4*(-L + l) + r^3*(12*L*s - 12*b*l - 24*l*s) + r^2*(24*b*l*s + 12*l*s^2) := by
  ring

theorem source_v3 (r b s L l : ℝ) :
    -3*L*l*r*s*(-b + r)*(r - s) = -3*L*b*l*r*s^2 - 3*L*l*r^3*s + r^2*(3*L*b*l*s + 3*L*l*s^2) := by
  ring

theorem source_z3 (r b s L l : ℝ) :
    -6*r*s*(-b + r)*(-L*r^2 - b*l*r + b*l*s + l*r^2 - l*r*s) = 6*b^2*l*r*s^2 - 6*r^4*s*(-L + l) + r^3*(-6*L*b*s + 12*b*l*s + 6*l*s^2) + r^2*(-6*b^2*l*s - 12*b*l*s^2) := by
  ring

theorem source_q3 (r b s L l : ℝ) :
    2*L*l*r*(-b + r)*(r - s) = 2*L*b*l*r*s + 2*L*l*r^3 + r^2*(-2*L*b*l - 2*L*l*s) := by
  ring

theorem source_w4 (r b s L l : ℝ) :
    12*r*(r - s)*(-L*b*r^2 + L*b*r*s - L*r^2*s - b^2*l*r + b^2*l*s + b*l*r^2 - 2*b*l*r*s + b*l*s^2 + l*r^2*s - l*r*s^2) = 12*r^4*(-L + l)*(b + s) + r^3*(24*L*b*s + 12*L*s^2 - 12*b^2*l - 36*b*l*s - 24*l*s^2) + r^2*(-12*L*b*s^2 + 24*b^2*l*s + 36*b*l*s^2 + 12*l*s^3) + r*(-12*b^2*l*s^2 - 12*b*l*s^3) := by
  ring

theorem source_v4 (r b s L l : ℝ) :
    -3*L*l*s*(-b + r)*(r - s)*(3*b*r - 3*b*s + r*s) = 9*L*b^2*l*s^3 - 3*L*l*r^3*s*(3*b + s) + r^2*(9*L*b^2*l*s + 21*L*b*l*s^2 + 3*L*l*s^3) + r*(-18*L*b^2*l*s^2 - 12*L*b*l*s^3) := by
  ring

theorem source_z4 (r b s L l : ℝ) :
    6*L*b*r^2*s^2*(-b + r) = -6*L*b^2*r^2*s^2 + 6*L*b*r^3*s^2 := by
  ring

theorem source_q4 (r b s L l : ℝ) :
    -2*L*l*s*(-3*b + 2*r)*(-b + r)*(r - s) = 6*L*b^2*l*s^2 - 4*L*l*r^3*s + r^2*(10*L*b*l*s + 4*L*l*s^2) + r*(-6*L*b^2*l*s - 10*L*b*l*s^2) := by
  ring
#print axioms source_w1
#print axioms source_v1
#print axioms source_z1
#print axioms source_q1
#print axioms source_w2
#print axioms source_v2
#print axioms source_z2
#print axioms source_q2
#print axioms source_w3
#print axioms source_v3
#print axioms source_z3
#print axioms source_q3
#print axioms source_w4
#print axioms source_v4
#print axioms source_z4
#print axioms source_q4
end Audit
