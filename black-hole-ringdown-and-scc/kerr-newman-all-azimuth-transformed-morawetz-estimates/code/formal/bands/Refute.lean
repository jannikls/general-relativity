import Mathlib
-- Deliberately false statements about actual positive points, different from generator.
example : (4 : ℝ) - 2*2 < 0 := by norm_num
example : (3 : ℝ) * 2^2 ≤ 11 := by norm_num
example : (1 : ℝ) - 1/4 - 4/16 > 1/2 := by norm_num
example : (1 : ℝ) / 8 + 27/8 = 28/16 := by norm_num
example : (4 : ℝ) / (1 + 1)^2 < 1 := by norm_num
example : (3 : ℝ) - 2*2 - 2*(1/2)^2 = -1 := by norm_num
