import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Basic.Real.Basic
set_option maxHeartbeats 6000000
set_option linter.unusedVariables false
set_option linter.unusedSimpArgs false
namespace Audit
theorem minor001 (b s l : ℝ) :
    -36*b*s*(l + 1)*(b*l - 2*b + 3*s) + 36*b*(b + 2*s)*(l + 1)*(-b + l*s + 2*s) = 36*b*(l + 1)*(-b^2 + 2*b*s + 2*l*s^2 + s^2) := by
  ring

theorem minor223 (b s l : ℝ) :
    -24*l^2*s^2*(l + 1) = -24*l^2*s^2*(l + 1) := by
  ring

theorem minor002 (b s l : ℝ) :
    72*b*s*(-b + l*s + 2*s) + 72*b*s*(b*l - b + 2*s) = 72*b*s*(b*l - 2*b + l*s + 4*s) := by
  ring

theorem minor213 (b s l : ℝ) :
    12*l^2*s^2*(l + 1)^2 + 6*l^2*s*(3*b + s)*(l + 1)^2 = 18*l^2*s*(b + s)*(l + 1)^2 := by
  ring

theorem minor003 (b s l : ℝ) :
    24*b*s*(l + 1)^2 + 24*(2*b + s)*(l + 1)*(-b + l*s + 2*s) = 24*(l + 1)*(-2*b^2 + 3*b*l*s + 4*b*s + l*s^2 + 2*s^2) := by
  ring

theorem minor212 (b s l : ℝ) :
    18*l^2*s^2*(3*b + s)*(l + 1) = 18*l^2*s^2*(3*b + s)*(l + 1) := by
  ring

theorem minor012 (b s l : ℝ) :
    18*b*s^2*(l + 1)*(b*l - 2*b + 3*s) + 18*b*s*(b + 2*s)*(l + 1)*(b*l - b + 2*s) = 18*b*s*(l + 1)*(b^2*l - b^2 + 3*b*l*s - 2*b*s + 7*s^2) := by
  ring

theorem minor203 (b s l : ℝ) :
    48*l^2*s*(l + 1) + 24*l^2*(b + s)*(l + 1) = 24*l^2*(b + 3*s)*(l + 1) := by
  ring

theorem minor013 (b s l : ℝ) :
    6*b*s*(b + 2*s)*(l + 1)^3 + 6*s*(2*b + s)*(l + 1)^2*(b*l - 2*b + 3*s) = 18*s*(l + 1)^2*(b^2*l - b^2 + b*l*s + 2*b*s + s^2) := by
  ring

theorem minor202 (b s l : ℝ) :
    72*l^2*s*(b + s) = 72*l^2*s*(b + s) := by
  ring

theorem minor023 (b s l : ℝ) :
    12*b*s^2*(l + 1)^2 - 12*s*(2*b + s)*(l + 1)*(b*l - b + 2*s) = -24*s*(l + 1)*(b^2*l - b^2 + b*s + s^2) := by
  ring

theorem minor201 (b s l : ℝ) :
    -36*l^2*s*(b + s)*(l + 1) + 36*l^2*s*(3*b + s)*(l + 1) = 72*b*l^2*s*(l + 1) := by
  ring

theorem laplace_sum (b s l : ℝ) :
    -1296*b*l^2*s^2*(b + s)*(l + 1)^2*(b*l - 2*b + l*s + 4*s) - 864*b*l^2*s^2*(l + 1)^2*(-b^2 + 2*b*s + 2*l*s^2 + s^2) - 1728*b*l^2*s^2*(l + 1)^2*(b^2*l - b^2 + b*s + s^2) + 432*b*l^2*s*(b + 3*s)*(l + 1)^2*(b^2*l - b^2 + 3*b*l*s - 2*b*s + 7*s^2) - 1296*l^2*s^2*(b + s)*(l + 1)^2*(b^2*l - b^2 + b*l*s + 2*b*s + s^2) + 432*l^2*s^2*(3*b + s)*(l + 1)^2*(-2*b^2 + 3*b*l*s + 4*b*s + l*s^2 + 2*s^2) = 432*l^2*s*(-b + s)^4*(l - 1)*(l + 1)^2 := by
  ring
#print axioms minor001
#print axioms minor223
#print axioms minor002
#print axioms minor213
#print axioms minor003
#print axioms minor212
#print axioms minor012
#print axioms minor203
#print axioms minor013
#print axioms minor202
#print axioms minor023
#print axioms minor201
#print axioms laplace_sum
end Audit
