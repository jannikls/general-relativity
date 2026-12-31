import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Basic.Real.Basic
set_option maxHeartbeats 6000000
set_option linter.unusedVariables false
set_option linter.unusedSimpArgs false
namespace Audit
theorem residual_3_1 (r b s L P J K T : ℝ)
    (hu : J*(-b + 2*r - s) + K*(-b + r)*(r - s) - L*P = 0) (hv : J*(2 - L) + K*(-2*b + 4*r - 2*s) + T*(-b + r)*(r - s) = 0) :
    let w0 := 12*r*(r - s)*(-J*b*r + J*b*s + J*r^2 - J*r*s - L*P*r);
    let w1 := 12*r*(-J*L*r^3 + J*L*r^2*s - J*b*r^2 + J*b*s^2 + 2*J*r^3 - 2*J*r^2*s - K*b*r^3 + 2*K*b*r^2*s - K*b*r*s^2 + K*r^4 - 2*K*r^3*s + K*r^2*s^2 - L*P*r^2);
    let w2 := 12*r*(-2*J*L*r^3 - 2*J*b*s^2 + 2*J*r^3 - K*L*r^4 + K*L*r^3*s - 2*K*b*r^3 + 2*K*b*r*s^2 + 4*K*r^4 - 4*K*r^3*s - T*b*r^4 + 2*T*b*r^3*s - T*b*r^2*s^2 + T*r^5 - 2*T*r^4*s + T*r^3*s^2);
    let v0 := -3*J*L*r*s*(-b + r)*(r - s);
    -b*w1*(r - s) + 4*r^2*v0 + w0*(L*r^2 + 3*b*s - 2*r*s) - w2*(-b + r)*(r - s) = 0 := by
  intro w0 w1 w2 v0
  simp only [w0, w1, w2, v0]
  linear_combination (12*r^2*(r - s)*(L*r^2 - b*r + 3*b*s - 2*r*s))*hu + (-12*r^3*(-b + r)*(r - s)^2)*hv

theorem residual_3_2 (r b s L P J K T : ℝ)
    (hu : J*(-b + 2*r - s) + K*(-b + r)*(r - s) - L*P = 0) (hv : J*(2 - L) + K*(-2*b + 4*r - 2*s) + T*(-b + r)*(r - s) = 0) :
    let z0 := -6*r*s*(-b + r)*(-J*b*r + J*b*s + J*r^2 - J*r*s - L*P*r);
    let z1 := -6*r*s*(J*L*b*r^2 - J*L*r^3 + J*b^2*s - 2*J*b*r^2 + 2*J*r^3 - J*r^2*s + K*b^2*r^2 - K*b^2*r*s - 2*K*b*r^3 + 2*K*b*r^2*s + K*r^4 - K*r^3*s - L*P*r^2);
    let z2 := -6*r*s*(-2*J*L*r^3 - 2*J*b^2*s + 2*J*r^3 + K*L*b*r^3 - K*L*r^4 + 2*K*b^2*r*s - 4*K*b*r^3 + 4*K*r^4 - 2*K*r^3*s + T*b^2*r^3 - T*b^2*r^2*s - 2*T*b*r^4 + 2*T*b*r^3*s + T*r^5 - T*r^4*s);
    let q0 := 2*J*L*r*(-b + r)*(r - s);
    3*b*q0*r^2*s - s*z1*(-b + r) + z0*(L*r^2 - 2*b*r + 3*b*s) - z2*(-b + r)*(r - s) = 0 := by
  intro z0 z1 z2 q0
  simp only [z0, z1, z2, q0]
  linear_combination (-6*r^2*s*(-b + r)*(L*r^2 - 2*b*r + 3*b*s - r*s))*hu + (6*r^3*s*(-b + r)^2*(r - s))*hv

theorem residual_3_3 (r b s L P J K T : ℝ)
    (hu : J*(-b + 2*r - s) + K*(-b + r)*(r - s) - L*P = 0) (hv : J*(2 - L) + K*(-2*b + 4*r - 2*s) + T*(-b + r)*(r - s) = 0) :
    let w0 := 12*r*(r - s)*(-J*b*r + J*b*s + J*r^2 - J*r*s - L*P*r);
    let v0 := -3*J*L*r*s*(-b + r)*(r - s);
    let v1 := -3*L*r*s*(-J*b*s + J*r^2 - K*b*r^2 + K*b*r*s + K*r^3 - K*r^2*s);
    let v2 := -3*L*r*s*(2*J*b*s - 2*K*b*r*s + 2*K*r^3 - T*b*r^3 + T*b*r^2*s + T*r^4 - T*r^3*s);
    let q1 := 2*L*r*(-J*b*s + J*r^2 - K*b*r^2 + K*b*r*s + K*r^3 - K*r^2*s);
    L*(3*b*s*w0 + 4*r^2*v0) + (r - s)*(12*b*q1*s + v1*(4*b - 8*r) - v2*(-4*b + 4*r)) = 0 := by
  intro w0 v0 v1 v2 q1
  simp only [w0, v0, v1, v2, q1]
  linear_combination (36*L*b*r^2*s*(r - s))*hu + (12*L*r^3*s*(-b + r)*(r - s))*hv

theorem residual_3_4 (r b s L P J K T : ℝ)
    (hu : J*(-b + 2*r - s) + K*(-b + r)*(r - s) - L*P = 0) (hv : J*(2 - L) + K*(-2*b + 4*r - 2*s) + T*(-b + r)*(r - s) = 0) :
    let v1 := -3*L*r*s*(-J*b*s + J*r^2 - K*b*r^2 + K*b*r*s + K*r^3 - K*r^2*s);
    let z0 := -6*r*s*(-b + r)*(-J*b*r + J*b*s + J*r^2 - J*r*s - L*P*r);
    let q0 := 2*J*L*r*(-b + r)*(r - s);
    let q1 := 2*L*r*(-J*b*s + J*r^2 - K*b*r^2 + K*b*r*s + K*r^3 - K*r^2*s);
    let q2 := 2*L*r*(2*J*b*s - 2*K*b*r*s + 2*K*r^3 - T*b*r^3 + T*b*r^2*s + T*r^4 - T*r^3*s);
    -3*L*(q0*r^2 + z0) + (-b + r)*(q1*(6*r - 3*s) + q2*(3*r - 3*s) - 4*v1) = 0 := by
  intro v1 z0 q0 q1 q2
  simp only [v1, z0, q0, q1, q2]
  linear_combination (18*L*r^2*s*(-b + r))*hu + (6*L*r^3*(-b + r)*(r - s))*hv
#print axioms residual_3_1
#print axioms residual_3_2
#print axioms residual_3_3
#print axioms residual_3_4
end Audit
