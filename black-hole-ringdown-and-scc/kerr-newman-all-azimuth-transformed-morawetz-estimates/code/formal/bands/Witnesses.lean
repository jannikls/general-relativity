import Bands
open KN
example : (2-1)*(2*(1:ℝ)*2-2*2/4^2) - P 1 0 2 2 ≠ -P 1 0 2 1+(1+2/(4^2*3))*(2-1)^2 := by
  unfold P; norm_num
example : (2:ℝ)*(0+1*1)*(0-1*1+0*1+1*0)-2*1*(0+1*1)^2+2*1*1*1^2+2*1*1*0 ≠ 2*(0+1*1)*(0+0*1) := by norm_num
-- Only u and ddg are nonzero.
example : (0:ℝ)-1*1^2/2 ≠ (0-1)*1^2 := by norm_num
example : (1:ℝ)*1^3+3*1^2=4 ∧ optical 1 3 2 - optical 1 3 1 ≠ (2-1)^2*(1+4/(2*1^2)) := by
  unfold optical; norm_num
-- Bound the normalized drift loss for arbitrary 0 < delta <= 1.
example (d a b t : ℝ) (hd : 0 < d) (hd' : d ≤ 1) (ha : a ≤ 2^22) (hb : b ≤ 2^22)
    (ht : d*t ≤ 2^22) (ht' : 0 ≤ t) :
    d*((1+t)*a+b+(1+27*t)/16) < 2^55 := by
  have ha' := mul_le_mul_of_nonneg_left ha (show 0 ≤ d*(1+t) by positivity)
  have hb' := mul_le_mul_of_nonneg_left hb hd.le
  linarith
