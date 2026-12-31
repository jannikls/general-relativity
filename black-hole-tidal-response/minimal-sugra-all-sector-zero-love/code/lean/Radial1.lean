import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Basic.Real.Basic
set_option maxHeartbeats 6000000
set_option linter.unusedVariables false
set_option linter.unusedSimpArgs false
namespace Audit
theorem residual_1_1 (r b s L P J K T : ℝ)
    (hu : J*(-b + 2*r - s) + K*(-b + r)*(r - s) - L*P = 0) (hv : J*(2 - L) + K*(-2*b + 4*r - 2*s) + T*(-b + r)*(r - s) = 0) :
    let w0 := 12*r*(r - s)*(-J*L*b*r*s + J*L*r^2*s - J*b^2*r + J*b^2*s + J*b*r^2 - J*b*s^2 - J*r^2*s + J*r*s^2 - L*P*b*r + L*P*b*s + L*P*r*s);
    let w1 := 12*r*(-J*L*b*r^3 + J*L*b*r^2*s - J*L*b*r*s^2 + 3*J*L*r^3*s - 2*J*L*r^2*s^2 - J*b^2*r^2 + J*b^2*s^2 + 2*J*b*r^3 - J*b*r^2*s - J*b*s^3 - 2*J*r^3*s + 2*J*r^2*s^2 - K*L*b*r^3*s + K*L*b*r^2*s^2 + K*L*r^4*s - K*L*r^3*s^2 - K*b^2*r^3 + 2*K*b^2*r^2*s - K*b^2*r*s^2 + K*b*r^4 - K*b*r^3*s - K*b*r^2*s^2 + K*b*r*s^3 - K*r^4*s + 2*K*r^3*s^2 - K*r^2*s^3 - L*P*b*r^2 + L*P*b*s^2 + L*P*r^2*s);
    let w2 := 12*r*(-2*J*L*b*r^3 + 2*J*L*b*r*s^2 + 4*J*L*r^3*s - 2*J*b^2*s^2 + 2*J*b*r^3 + 2*J*b*s^3 - 2*J*r^3*s - K*L*b*r^4 - K*L*b*r^2*s^2 + 5*K*L*r^4*s - 3*K*L*r^3*s^2 - 2*K*b^2*r^3 + 2*K*b^2*r*s^2 + 4*K*b*r^4 - 2*K*b*r^3*s - 2*K*b*r*s^3 - 4*K*r^4*s + 4*K*r^3*s^2 - 2*L*P*b*s^2 - L*T*b*r^4*s + L*T*b*r^3*s^2 + L*T*r^5*s - L*T*r^4*s^2 - T*b^2*r^4 + 2*T*b^2*r^3*s - T*b^2*r^2*s^2 + T*b*r^5 - T*b*r^4*s - T*b*r^3*s^2 + T*b*r^2*s^3 - T*r^5*s + 2*T*r^4*s^2 - T*r^3*s^3);
    let v0 := 3*L*r*s*(r - s)*(3*J*b^2 - 3*J*b*r - 3*J*b*s + 3*J*r*s + L*P*b);
    -b*w1*(r - s) + 4*r^2*v0 + w0*(L*r^2 + 3*b*s - 2*r*s) - w2*(-b + r)*(r - s) = 0 := by
  intro w0 w1 w2 v0
  simp only [w0, w1, w2, v0]
  linear_combination (-12*r^2*(r - s)*(-L*b*r^2 + 2*L*b*r*s + L*r^2*s + b^2*r - 3*b^2*s + b*r*s + 3*b*s^2 - 2*r*s^2))*hu + (-12*r^3*(-b + r)*(r - s)*(L*r*s + b*r - b*s - r*s + s^2))*hv

theorem residual_1_2 (r b s L P J K T : ℝ)
    (hu : J*(-b + 2*r - s) + K*(-b + r)*(r - s) - L*P = 0) (hv : J*(2 - L) + K*(-2*b + 4*r - 2*s) + T*(-b + r)*(r - s) = 0) :
    let z0 := 6*r*s*(-b + r)*(-J*L*b*r^2 + J*L*b*r*s + 2*J*b^2*r - 2*J*b^2*s - 2*J*b*r^2 + 2*J*b*s^2 + 2*J*r^2*s - 2*J*r*s^2 + 2*L*P*b*r - L*P*b*s - 2*L*P*r*s);
    let z1 := 6*r*s*(-J*L*b^2*r^2 + J*L*b^2*r*s + 2*J*L*b*r^2*s - 2*J*L*r^3*s - 2*J*b^3*s + 4*J*b^2*r^2 + 2*J*b^2*s^2 - 4*J*b*r^3 - 2*J*b*r^2*s + 4*J*r^3*s - 2*J*r^2*s^2 + K*L*b^2*r^3 - K*L*b^2*r^2*s - K*L*b*r^4 + K*L*b*r^3*s - 2*K*b^3*r^2 + 2*K*b^3*r*s + 4*K*b^2*r^3 - 2*K*b^2*r^2*s - 2*K*b^2*r*s^2 - 2*K*b*r^4 - 2*K*b*r^3*s + 4*K*b*r^2*s^2 + 2*K*r^4*s - 2*K*r^3*s^2 - L*P*b^2*s + 2*L*P*b*r^2 - 2*L*P*r^2*s);
    let z2 := 6*r*s*(-2*J*L*b^2*r*s + 2*J*L*b*r^3 - 4*J*L*r^3*s + 4*J*b^3*s - 4*J*b^2*s^2 - 4*J*b*r^3 + 4*J*r^3*s + K*L*b^2*r^2*s - 2*K*L*b*r^4 + 3*K*L*b*r^3*s - 2*K*L*r^4*s - 4*K*b^3*r*s + 8*K*b^2*r^3 + 4*K*b^2*r*s^2 - 8*K*b*r^4 - 4*K*b*r^3*s + 8*K*r^4*s - 4*K*r^3*s^2 + 2*L*P*b^2*s + L*T*b^2*r^4 - L*T*b^2*r^3*s - L*T*b*r^5 + L*T*b*r^4*s - 2*T*b^3*r^3 + 2*T*b^3*r^2*s + 4*T*b^2*r^4 - 2*T*b^2*r^3*s - 2*T*b^2*r^2*s^2 - 2*T*b*r^5 - 2*T*b*r^4*s + 4*T*b*r^3*s^2 + 2*T*r^5*s - 2*T*r^4*s^2);
    let q0 := -2*L^2*P*r*s*(-b + r);
    3*b*q0*r^2*s - s*z1*(-b + r) + z0*(L*r^2 - 2*b*r + 3*b*s) - z2*(-b + r)*(r - s) = 0 := by
  intro z0 z1 z2 q0
  simp only [z0, z1, z2, q0]
  linear_combination (12*r^2*s*(-b + r)*(-L*b*r^2 + L*b*r*s + L*r^2*s + 2*b^2*r - 3*b^2*s - b*r*s + 3*b*s^2 - r*s^2))*hu + (-6*r^3*s*(-b + r)*(r - s)*(-L*b*r + 2*b^2 - 2*b*r - 2*b*s + 2*r*s))*hv

theorem residual_1_3 (r b s L P J K T : ℝ)
    (hu : J*(-b + 2*r - s) + K*(-b + r)*(r - s) - L*P = 0) (hv : J*(2 - L) + K*(-2*b + 4*r - 2*s) + T*(-b + r)*(r - s) = 0) :
    let w0 := 12*r*(r - s)*(-J*L*b*r*s + J*L*r^2*s - J*b^2*r + J*b^2*s + J*b*r^2 - J*b*s^2 - J*r^2*s + J*r*s^2 - L*P*b*r + L*P*b*s + L*P*r*s);
    let v0 := 3*L*r*s*(r - s)*(3*J*b^2 - 3*J*b*r - 3*J*b*s + 3*J*r*s + L*P*b);
    let v1 := 3*L*r*s*(J*L*b*r^2 - J*L*b*r*s + 3*J*b^2*s - 3*J*b*r^2 - 3*J*b*s^2 + 3*J*r^2*s + 3*K*b^2*r^2 - 3*K*b^2*r*s - 3*K*b*r^3 + 3*K*b*r*s^2 + 3*K*r^3*s - 3*K*r^2*s^2 + L*P*b*s);
    let v2 := 3*L*r*s*(2*J*L*b*r*s - 6*J*b^2*s + 6*J*b*s^2 + K*L*b*r^3 - K*L*b*r^2*s + 6*K*b^2*r*s - 6*K*b*r^3 - 6*K*b*r*s^2 + 6*K*r^3*s - 2*L*P*b*s + 3*T*b^2*r^3 - 3*T*b^2*r^2*s - 3*T*b*r^4 + 3*T*b*r^2*s^2 + 3*T*r^4*s - 3*T*r^3*s^2);
    let q1 := -2*L^2*r*s*(-J*b*r + J*r^2 + P*b);
    L*(3*b*s*w0 + 4*r^2*v0) + (r - s)*(12*b*q1*s + v1*(4*b - 8*r) - v2*(-4*b + 4*r)) = 0 := by
  intro w0 v0 v1 v2 q1
  simp only [w0, v0, v1, v2, q1]
  linear_combination (-12*L*b*r^2*s*(r - s)*(L*r - 3*b + 3*s))*hu + (-36*L*r^3*s*(-b + r)*(-b + s)*(r - s))*hv

theorem residual_1_4 (r b s L P J K T : ℝ)
    (hu : J*(-b + 2*r - s) + K*(-b + r)*(r - s) - L*P = 0) (hv : J*(2 - L) + K*(-2*b + 4*r - 2*s) + T*(-b + r)*(r - s) = 0) :
    let v1 := 3*L*r*s*(J*L*b*r^2 - J*L*b*r*s + 3*J*b^2*s - 3*J*b*r^2 - 3*J*b*s^2 + 3*J*r^2*s + 3*K*b^2*r^2 - 3*K*b^2*r*s - 3*K*b*r^3 + 3*K*b*r*s^2 + 3*K*r^3*s - 3*K*r^2*s^2 + L*P*b*s);
    let z0 := 6*r*s*(-b + r)*(-J*L*b*r^2 + J*L*b*r*s + 2*J*b^2*r - 2*J*b^2*s - 2*J*b*r^2 + 2*J*b*s^2 + 2*J*r^2*s - 2*J*r*s^2 + 2*L*P*b*r - L*P*b*s - 2*L*P*r*s);
    let q0 := -2*L^2*P*r*s*(-b + r);
    let q1 := -2*L^2*r*s*(-J*b*r + J*r^2 + P*b);
    let q2 := -2*L^2*r*s*(2*J*b*r - K*b*r^2 + K*r^3 - 2*P*b);
    -3*L*(q0*r^2 + z0) + (-b + r)*(q1*(6*r - 3*s) + q2*(3*r - 3*s) - 4*v1) = 0 := by
  intro v1 z0 q0 q1 q2
  simp only [v1, z0, q0, q1, q2]
  linear_combination (-6*L*r^2*s*(-b + r)*(L*r - 6*b + 6*s))*hu + (0)*hv
#print axioms residual_1_1
#print axioms residual_1_2
#print axioms residual_1_3
#print axioms residual_1_4
end Audit
