import Kerr
import Bounds
open Kerr Hair
-- Each command has a type-correct control in a separate run. Only the conclusion is mutated.
example : (100801 : ℕ) = 2^6*3^2*5^2*7 := by norm_num -- T01
example : (100800 : ℕ) = 2^5*3^2*5^2*7 := by norm_num -- T02
example : (15/4 : ℚ)^2*64*16*7 = 50400 := by norm_num -- T03
example : (1:ℚ)/7168 = (15/4)^2/100799 := by norm_num -- T04
example : (2*(3:ℚ)^2)^7 = 128*3^13 := by norm_num -- T05
example : (2*(3:ℚ)^2)^7 = 64*3^14 := by norm_num -- T06
example : (-120:ℚ)*(1/2)^5 = 15/4 := by norm_num -- T07
example : (-60:ℚ)*(1/2)^3 = -15/4 := by norm_num -- T08
example : ((2:ℚ)/(2+1))^7 = 1 := by norm_num -- T09
example : (1:ℚ)/((2*1)^7) = 1/64 := by norm_num -- T10
example : (iw 1 1 - iw 1 0) = 1/139 := by norm_num [iw] -- T11
example : (iq 1 1 - iq 1 0) = 36/8 := by norm_num [iq] -- T12
example : (1:ℚ)/(403200*128*3072) = 1/158544691201 := by norm_num -- T13
example : (3:ℚ)/(9216*403200*128) = 1/15854469120 := by norm_num -- T14
example : (45/2:ℚ)^7/(7168*(15/2)^9) = 243/44801 := by norm_num -- T15
example : (2:ℚ)*(0^2+1^2) = 1 := by norm_num -- T16
example : (1:ℚ)/(1/(2*1*(1+1))) = 2 := by norm_num -- T17
example : (2:ℚ)^3/(3^2*4) = 2^2/(3^2*4) := by norm_num -- T18
example : (2:ℚ)^3/(3^2*4) = 2^3/(3^2*4^2) := by norm_num -- T19
example : (1:ℚ) + 2*0*3 = 0 := by norm_num -- T20
example : (-2:ℚ)+1^2 ≥ 0 := by norm_num -- T21
example : (0:ℚ)^2 + 2*0*1 > 0 := by norm_num -- T22
example : (4:ℚ)*(4-1)-2*4-4 = 1 := by norm_num -- T23
example : (6:ℚ)*(3660+476) = 20496 := by norm_num -- T24
-- Direct reuse of the checked theorem with a strengthened/altered result.
example (a b : ℝ) (h : Q a = 0) : C a b = 1 := by exact cubic_zero a b h -- T25
example (a : ℝ) : 0 < Q a := by exact flux_sign a -- T26
example (a : ℝ) : a^2/7168 = (-15*a/4)^2/100801 := by exact coefficient a -- T27
example (m r : ℝ) (hm : 0 < m) (hr : 0 < r) : 1/(r/(2*m*(m+r))) = 2*m^2/r := by exact exact_inverse m r hm hr -- T28
example (d p : ℝ) (f g k : ℝ → ℝ) : witness d p f g k d - witness d p f g k 0 = p^2*d^6/403200 := by exact witness_ends d p f g k -- T29
example (M v : ℝ) (hm : 0 < M) (hv : 0 < v) : 1/(v/(2*M^2))^7 = (2*M^2)^6/v^7 := by exact clock M v hm hv -- T30
