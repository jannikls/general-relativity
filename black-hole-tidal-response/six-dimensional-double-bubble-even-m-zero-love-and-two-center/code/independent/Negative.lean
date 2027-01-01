import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
theorem falseAngular : (5:ℚ)*2*(1/3-1/5)=5/3 := by norm_num
theorem falseMerge : (16:ℚ)/27+26/108-8/16=1/2 := by norm_num
theorem falseLight (j n : ℚ) : j*(j-1)+5*j+4-n^2=(j+1-n)*(j+2+n) := by ring
theorem falseDipole : (5:ℚ)/8-(1/4)^2/(-3/2)=7/12 := by norm_num
