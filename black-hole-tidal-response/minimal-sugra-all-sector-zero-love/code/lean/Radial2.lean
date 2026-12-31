import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Basic.Real.Basic
set_option maxHeartbeats 6000000
set_option linter.unusedVariables false
set_option linter.unusedSimpArgs false
namespace Audit
theorem residual_2_1 (r b s L P J K T : ℝ)
    (hu : J*(-b + 2*r - s) + K*(-b + r)*(r - s) - L*P = 0) (hv : J*(2 - L) + K*(-2*b + 4*r - 2*s) + T*(-b + r)*(r - s) = 0) :
    let w0 := 12*J*b*r*(-b + r)*(r - s)^2;
    let w1 := 12*b*r*(r - s)*(-J*b*r - J*b*s + 2*J*r^2 - K*b*r^2 + K*b*r*s + K*r^3 - K*r^2*s);
    let w2 := 12*b*r*(-2*J*b*s^2 + 2*J*r^3 - 2*K*b*r^3 + 2*K*b*r*s^2 + 4*K*r^4 - 4*K*r^3*s - T*b*r^4 + 2*T*b*r^3*s - T*b*r^2*s^2 + T*r^5 - 2*T*r^4*s + T*r^3*s^2);
    let v0 := 3*L*P*b*(r - s)*(b*r - 3*b*s + 2*r*s);
    -b*w1*(r - s) + 4*r^2*v0 + w0*(L*r^2 + 3*b*s - 2*r*s) - w2*(-b + r)*(r - s) = 0 := by
  intro w0 w1 w2 v0
  simp only [w0, w1, w2, v0]
  linear_combination (-12*b*r^2*(r - s)*(b*r - 3*b*s + 2*r*s))*hu + (-12*b*r^3*(-b + r)*(r - s)^2)*hv

theorem residual_2_2 (r b s L P J K T : ℝ)
    (hu : J*(-b + 2*r - s) + K*(-b + r)*(r - s) - L*P = 0) (hv : J*(2 - L) + K*(-2*b + 4*r - 2*s) + T*(-b + r)*(r - s) = 0) :
    let z0 := 6*J*b*r*s*(-b + r)^2*(r - s);
    let z1 := 6*b*r*s*(-b + r)*(-J*b*s + 2*J*r^2 - J*r*s - K*b*r^2 + K*b*r*s + K*r^3 - K*r^2*s);
    let z2 := 6*b*r*s*(-2*J*b^2*s + 2*J*r^3 + 2*K*b^2*r*s - 4*K*b*r^3 + 4*K*r^4 - 2*K*r^3*s + T*b^2*r^3 - T*b^2*r^2*s - 2*T*b*r^4 + 2*T*b*r^3*s + T*r^5 - T*r^4*s);
    let q0 := 2*L*P*(-b + r)*(2*b*r - 3*b*s + r*s);
    3*b*q0*r^2*s - s*z1*(-b + r) + z0*(L*r^2 - 2*b*r + 3*b*s) - z2*(-b + r)*(r - s) = 0 := by
  intro z0 z1 z2 q0
  simp only [z0, z1, z2, q0]
  linear_combination (-6*b*r^2*s*(-b + r)*(2*b*r - 3*b*s + r*s))*hu + (-6*b*r^3*s*(-b + r)^2*(r - s))*hv

theorem residual_2_3 (r b s L P J K T : ℝ)
    (hu : J*(-b + 2*r - s) + K*(-b + r)*(r - s) - L*P = 0) (hv : J*(2 - L) + K*(-2*b + 4*r - 2*s) + T*(-b + r)*(r - s) = 0) :
    let w0 := 12*J*b*r*(-b + r)*(r - s)^2;
    let v0 := 3*L*P*b*(r - s)*(b*r - 3*b*s + 2*r*s);
    let v1 := 3*L*b*(J*b*r^3 - 4*J*b*r^2*s + 3*J*b*r*s^2 + 2*J*r^3*s - 2*J*r^2*s^2 + 4*P*b*r*s - 6*P*b*s^2 + 2*P*r*s^2);
    let v2 := 3*L*b*(8*J*b*r^2*s - 12*J*b*r*s^2 + 4*J*r^2*s^2 + K*b*r^4 - 4*K*b*r^3*s + 3*K*b*r^2*s^2 + 2*K*r^4*s - 2*K*r^3*s^2 - 8*P*b*r*s + 18*P*b*s^2 - 4*P*r*s^2);
    let q1 := 2*L*(-2*J*b^2*r^2 + 3*J*b^2*r*s + 2*J*b*r^3 - 4*J*b*r^2*s + J*r^3*s + 2*P*b^2*r - 6*P*b^2*s + 4*P*b*r*s);
    L*(3*b*s*w0 + 4*r^2*v0) + (r - s)*(12*b*q1*s + v1*(4*b - 8*r) - v2*(-4*b + 4*r)) = 0 := by
  intro w0 v0 v1 v2 q1
  simp only [w0, v0, v1, v2, q1]
  linear_combination (-12*L*b*r^2*(r - s)*(b*r - 3*b*s + 2*r*s))*hu + (0)*hv

theorem residual_2_4 (r b s L P J K T : ℝ)
    (hu : J*(-b + 2*r - s) + K*(-b + r)*(r - s) - L*P = 0) (hv : J*(2 - L) + K*(-2*b + 4*r - 2*s) + T*(-b + r)*(r - s) = 0) :
    let v1 := 3*L*b*(J*b*r^3 - 4*J*b*r^2*s + 3*J*b*r*s^2 + 2*J*r^3*s - 2*J*r^2*s^2 + 4*P*b*r*s - 6*P*b*s^2 + 2*P*r*s^2);
    let z0 := 6*J*b*r*s*(-b + r)^2*(r - s);
    let q0 := 2*L*P*(-b + r)*(2*b*r - 3*b*s + r*s);
    let q1 := 2*L*(-2*J*b^2*r^2 + 3*J*b^2*r*s + 2*J*b*r^3 - 4*J*b*r^2*s + J*r^3*s + 2*P*b^2*r - 6*P*b^2*s + 4*P*b*r*s);
    let q2 := 2*L*(4*J*b^2*r^2 - 12*J*b^2*r*s + 8*J*b*r^2*s - 2*K*b^2*r^3 + 3*K*b^2*r^2*s + 2*K*b*r^4 - 4*K*b*r^3*s + K*r^4*s - 4*P*b^2*r + 18*P*b^2*s - 8*P*b*r*s);
    -3*L*(q0*r^2 + z0) + (-b + r)*(q1*(6*r - 3*s) + q2*(3*r - 3*s) - 4*v1) = 0 := by
  intro v1 z0 q0 q1 q2
  simp only [v1, z0, q0, q1, q2]
  linear_combination (6*L*r^2*(-b + r)*(2*b*r - 3*b*s + r*s))*hu + (0)*hv
#print axioms residual_2_1
#print axioms residual_2_2
#print axioms residual_2_3
#print axioms residual_2_4
end Audit
