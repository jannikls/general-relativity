import Mathlib
namespace Audit
set_option maxHeartbeats 1500000
theorem frobenius_1_w (b s g : ℝ) :
  4*(-(3*b + 4*s)/4) + (3*b + 4*s) = 0 := by ring
theorem frobenius_1_v (b s g : ℝ) :
  4*(-9*b*s/8) + (9*b*s/2) = 0 := by ring
theorem frobenius_2_w (b s g : ℝ) :
  6*(3*b*s/4) + (-9*b*s/2) = 0 := by ring
theorem frobenius_2_v (b s g : ℝ) :
  6*(3*b*s*(2*b + 3*s)/8) + (-9*b*s*(b + 2*s)/8 - 9*b*s*(3*b + 4*s)/8) = 0 := by ring
theorem frobenius_2_q (b s g : ℝ) :
  6*(b*g*s/4) + (-3*b*g*s/2) = 0 := by ring
theorem frobenius_3_w (b s g : ℝ) :
  6*(0) + (3*b*s*(-b - 2*s)/4 + 3*b*s*(2*b + 3*s)/2 - 3*b*s*(3*b + 4*s)/4) = 0 := by ring
theorem frobenius_3_v (b s g : ℝ) :
  6*(-3*b^2*s^2/4) + (9*b^2*s^2/2) = 0 := by ring
theorem frobenius_3_z (b s g : ℝ) :
  6*(-b^2*g*s^2/8) + (3*b^2*g*s^2/4) = 0 := by ring
theorem frobenius_3_q (b s g : ℝ) :
  6*(-b^2*g*s/4) + (3*b^2*g*s/2) = 0 := by ring
theorem frobenius_4_v (b s g : ℝ) :
  4*(-3*b^3*s^2*(g - 1)*(g + 1)/16) + (3*b^3*g^2*s^2/4 - 3*b^3*s^2/4) = 0 := by ring
theorem frobenius_4_z (b s g : ℝ) :
  4*(b^3*g*s^2/8) + (-b^3*g*s^2/2) = 0 := by ring
theorem frobenius_5_w (b s g : ℝ) :
  5*(3*b^3*s^2*(g - 1)*(g + 1)/20) + (-3*b^3*s^2*(g - 1)*(g + 1)/4) = 0 := by ring
theorem frobenius_5_v (b s g : ℝ) :
  5*(3*b^3*s^2*(2*b + 3*s)*(g - 1)*(g + 1)/40) + (-3*b^3*g^2*s^3/4 + 3*b^3*s^3/4 - 3*b^3*s^2*(4*b + 2*s)*(g - 1)*(g + 1)/16) = 0 := by ring
theorem frobenius_5_q (b s g : ℝ) :
  5*(-b^3*g*s^2*(g - 1)*(g + 1)/10) + (b^3*g*s^2*(g - 1)*(g + 1)/2) = 0 := by ring
theorem broken_0 (b s : ℝ) (hb : b>0) (hs : s>0) : -(3:ℝ)/20*b^3*s^2*(1-(0)^2) < 0 := by
  have h : (0:ℝ) < 1-(0)^2 := by norm_num
  have k : (0:ℝ) < 3/20*b^3*s^2*(1-(0)^2) := by positivity
  linarith
theorem broken_1_2 (b s : ℝ) (hb : b>0) (hs : s>0) : -(3:ℝ)/20*b^3*s^2*(1-(1/2)^2) < 0 := by
  have h : (0:ℝ) < 1-(1/2)^2 := by norm_num
  have k : (0:ℝ) < 3/20*b^3*s^2*(1-(1/2)^2) := by positivity
  linarith
#print axioms frobenius_1_w
#print axioms frobenius_1_v
#print axioms frobenius_2_w
#print axioms frobenius_2_v
#print axioms frobenius_2_q
#print axioms frobenius_3_w
#print axioms frobenius_3_v
#print axioms frobenius_3_z
#print axioms frobenius_3_q
#print axioms frobenius_4_v
#print axioms frobenius_4_z
#print axioms frobenius_5_w
#print axioms frobenius_5_v
#print axioms frobenius_5_q
#print axioms broken_0
#print axioms broken_1_2
end Audit
