import Mathlib
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
set_option linter.unusedSimpArgs false
set_option linter.unusedTactic false
set_option linter.unnecessarySeqFocus false
namespace Radial
theorem q0 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (-r^2/90 + r/270) / (1)) (((-6*r^2 + 13*r - 2) / (270*r)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (1 : ℝ) ≠ 0 := by positivity
  convert ((((hasDerivAt_const r (-1/90 : ℝ)).mul ((hasDerivAt_id' r).pow 2)).add ((hasDerivAt_const r (1/270 : ℝ)).mul (hasDerivAt_id' r))).div (hasDerivAt_const r (1 : ℝ)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q0

theorem qx0 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (-6*r^2 + 13*r - 2) / (270*r)) (((-3*r^3 + 6*r^2 + r - 2) / (135*r^3)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (270*r : ℝ) ≠ 0 := by positivity
  convert ((((hasDerivAt_const r (-2 : ℝ)).add ((hasDerivAt_const r (-6 : ℝ)).mul ((hasDerivAt_id' r).pow 2))).add ((hasDerivAt_const r (13 : ℝ)).mul (hasDerivAt_id' r))).div ((hasDerivAt_const r (270 : ℝ)).mul (hasDerivAt_id' r)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx0

theorem q1 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (10 - 7*r^2) / (210*r)) (((-7*r^3 + 14*r^2 - 10*r + 20) / (210*r^3)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (210*r : ℝ) ≠ 0 := by positivity
  convert (((hasDerivAt_const r (10 : ℝ)).add ((hasDerivAt_const r (-7 : ℝ)).mul ((hasDerivAt_id' r).pow 2))).div ((hasDerivAt_const r (210 : ℝ)).mul (hasDerivAt_id' r)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q1

theorem qx1 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (-7*r^3 + 14*r^2 - 10*r + 20) / (210*r^3)) (((-7*r^3 + 24*r^2 - 50*r + 60) / (105*r^5)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (210*r^3 : ℝ) ≠ 0 := by positivity
  convert (((((hasDerivAt_const r (20 : ℝ)).add ((hasDerivAt_const r (-10 : ℝ)).mul (hasDerivAt_id' r))).add ((hasDerivAt_const r (-7 : ℝ)).mul ((hasDerivAt_id' r).pow 3))).add ((hasDerivAt_const r (14 : ℝ)).mul ((hasDerivAt_id' r).pow 2))).div ((hasDerivAt_const r (210 : ℝ)).mul ((hasDerivAt_id' r).pow 3)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx1

theorem q2 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (7*r^4 - 14*r^3 + 304*r - 416) / (315*r*(r - 2))) (((14*r^5 - 56*r^4 + 56*r^3 - 304*r^2 + 832*r - 832) / (315*r^3*(r - 2))) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (315*r*(r - 2) : ℝ) ≠ 0 := by positivity
  convert (((((hasDerivAt_const r (-416 : ℝ)).add ((hasDerivAt_const r (-14 : ℝ)).mul ((hasDerivAt_id' r).pow 3))).add ((hasDerivAt_const r (7 : ℝ)).mul ((hasDerivAt_id' r).pow 4))).add ((hasDerivAt_const r (304 : ℝ)).mul (hasDerivAt_id' r))).div (((hasDerivAt_const r (315 : ℝ)).mul (hasDerivAt_id' r)).mul ((hasDerivAt_id' r).sub_const 2)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q2

theorem qx2 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (14*r^5 - 56*r^4 + 56*r^3 - 304*r^2 + 832*r - 832) / (315*r^3*(r - 2))) (((14*r^6 - 56*r^5 + 56*r^4 + 608*r^3 - 3104*r^2 + 6656*r - 4992) / (315*r^5*(r - 2))) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (315*r^3*(r - 2) : ℝ) ≠ 0 := by positivity
  convert (((((((hasDerivAt_const r (-832 : ℝ)).add ((hasDerivAt_const r (-304 : ℝ)).mul ((hasDerivAt_id' r).pow 2))).add ((hasDerivAt_const r (-56 : ℝ)).mul ((hasDerivAt_id' r).pow 4))).add ((hasDerivAt_const r (14 : ℝ)).mul ((hasDerivAt_id' r).pow 5))).add ((hasDerivAt_const r (56 : ℝ)).mul ((hasDerivAt_id' r).pow 3))).add ((hasDerivAt_const r (832 : ℝ)).mul (hasDerivAt_id' r))).div (((hasDerivAt_const r (315 : ℝ)).mul ((hasDerivAt_id' r).pow 3)).mul ((hasDerivAt_id' r).sub_const 2)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx2

theorem q3 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (49*r^5 - 98*r^4 + 2672*r - 4000) / (4410*r*(r - 2))) (((147*r^6 - 588*r^5 + 588*r^4 - 2672*r^2 + 8000*r - 8000) / (4410*r^3*(r - 2))) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (4410*r*(r - 2) : ℝ) ≠ 0 := by positivity
  convert (((((hasDerivAt_const r (-4000 : ℝ)).add ((hasDerivAt_const r (-98 : ℝ)).mul ((hasDerivAt_id' r).pow 4))).add ((hasDerivAt_const r (49 : ℝ)).mul ((hasDerivAt_id' r).pow 5))).add ((hasDerivAt_const r (2672 : ℝ)).mul (hasDerivAt_id' r))).div (((hasDerivAt_const r (4410 : ℝ)).mul (hasDerivAt_id' r)).mul ((hasDerivAt_id' r).sub_const 2)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q3

theorem qx3 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (147*r^6 - 588*r^5 + 588*r^4 - 2672*r^2 + 8000*r - 8000) / (4410*r^3*(r - 2))) (((147*r^7 - 735*r^6 + 1176*r^5 - 588*r^4 + 2672*r^3 - 14672*r^2 + 32000*r - 24000) / (2205*r^5*(r - 2))) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (4410*r^3*(r - 2) : ℝ) ≠ 0 := by positivity
  convert (((((((hasDerivAt_const r (-8000 : ℝ)).add ((hasDerivAt_const r (-2672 : ℝ)).mul ((hasDerivAt_id' r).pow 2))).add ((hasDerivAt_const r (-588 : ℝ)).mul ((hasDerivAt_id' r).pow 5))).add ((hasDerivAt_const r (147 : ℝ)).mul ((hasDerivAt_id' r).pow 6))).add ((hasDerivAt_const r (588 : ℝ)).mul ((hasDerivAt_id' r).pow 4))).add ((hasDerivAt_const r (8000 : ℝ)).mul (hasDerivAt_id' r))).div (((hasDerivAt_const r (4410 : ℝ)).mul ((hasDerivAt_id' r).pow 3)).mul ((hasDerivAt_id' r).sub_const 2)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx3

theorem q4 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (2*r) / (45)) (((2*r - 4) / (45*r)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (45 : ℝ) ≠ 0 := by positivity
  convert (((hasDerivAt_const r (2 : ℝ)).mul (hasDerivAt_id' r)).div (hasDerivAt_const r (45 : ℝ)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q4

theorem qx4 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (2*r - 4) / (45*r)) (((4*r - 8) / (45*r^3)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (45*r : ℝ) ≠ 0 := by positivity
  convert (((hasDerivAt_const r (-4 : ℝ)).add ((hasDerivAt_const r (2 : ℝ)).mul (hasDerivAt_id' r))).div ((hasDerivAt_const r (45 : ℝ)).mul (hasDerivAt_id' r)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx4

theorem q5 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (43) / (105*r)) (((86 - 43*r) / (105*r^3)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (105*r : ℝ) ≠ 0 := by positivity
  convert ((hasDerivAt_const r (43 : ℝ)).div ((hasDerivAt_const r (105 : ℝ)).mul (hasDerivAt_id' r)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q5

theorem qx5 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (86 - 43*r) / (105*r^3)) (((86*r^2 - 430*r + 516) / (105*r^5)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (105*r^3 : ℝ) ≠ 0 := by positivity
  convert (((hasDerivAt_const r (86 : ℝ)).add ((hasDerivAt_const r (-43 : ℝ)).mul (hasDerivAt_id' r))).div ((hasDerivAt_const r (105 : ℝ)).mul ((hasDerivAt_id' r).pow 3)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx5

theorem q6 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (5738 - 4493*r) / (735*r*(r - 2))) (((4493*r^2 - 11476*r + 11476) / (735*r^3*(r - 2))) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (735*r*(r - 2) : ℝ) ≠ 0 := by positivity
  convert (((hasDerivAt_const r (5738 : ℝ)).add ((hasDerivAt_const r (-4493 : ℝ)).mul (hasDerivAt_id' r))).div (((hasDerivAt_const r (735 : ℝ)).mul (hasDerivAt_id' r)).mul ((hasDerivAt_id' r).sub_const 2)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q6

theorem qx6 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (4493*r^2 - 11476*r + 11476) / (735*r^3*(r - 2))) (((-8986*r^3 + 43414*r^2 - 91808*r + 68856) / (735*r^5*(r - 2))) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (735*r^3*(r - 2) : ℝ) ≠ 0 := by positivity
  convert ((((hasDerivAt_const r (11476 : ℝ)).add ((hasDerivAt_const r (-11476 : ℝ)).mul (hasDerivAt_id' r))).add ((hasDerivAt_const r (4493 : ℝ)).mul ((hasDerivAt_id' r).pow 2))).div (((hasDerivAt_const r (735 : ℝ)).mul ((hasDerivAt_id' r).pow 3)).mul ((hasDerivAt_id' r).sub_const 2)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx6

theorem q7 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (-7*r^4 + 14*r^3 - 304*r + 416) / (315*r*(r - 2))) (((-14*r^5 + 56*r^4 - 56*r^3 + 304*r^2 - 832*r + 832) / (315*r^3*(r - 2))) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (315*r*(r - 2) : ℝ) ≠ 0 := by positivity
  convert (((((hasDerivAt_const r (416 : ℝ)).add ((hasDerivAt_const r (-304 : ℝ)).mul (hasDerivAt_id' r))).add ((hasDerivAt_const r (-7 : ℝ)).mul ((hasDerivAt_id' r).pow 4))).add ((hasDerivAt_const r (14 : ℝ)).mul ((hasDerivAt_id' r).pow 3))).div (((hasDerivAt_const r (315 : ℝ)).mul (hasDerivAt_id' r)).mul ((hasDerivAt_id' r).sub_const 2)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q7

theorem qx7 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (-14*r^5 + 56*r^4 - 56*r^3 + 304*r^2 - 832*r + 832) / (315*r^3*(r - 2))) (((-14*r^6 + 56*r^5 - 56*r^4 - 608*r^3 + 3104*r^2 - 6656*r + 4992) / (315*r^5*(r - 2))) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (315*r^3*(r - 2) : ℝ) ≠ 0 := by positivity
  convert (((((((hasDerivAt_const r (832 : ℝ)).add ((hasDerivAt_const r (-832 : ℝ)).mul (hasDerivAt_id' r))).add ((hasDerivAt_const r (-56 : ℝ)).mul ((hasDerivAt_id' r).pow 3))).add ((hasDerivAt_const r (-14 : ℝ)).mul ((hasDerivAt_id' r).pow 5))).add ((hasDerivAt_const r (56 : ℝ)).mul ((hasDerivAt_id' r).pow 4))).add ((hasDerivAt_const r (304 : ℝ)).mul ((hasDerivAt_id' r).pow 2))).div (((hasDerivAt_const r (315 : ℝ)).mul ((hasDerivAt_id' r).pow 3)).mul ((hasDerivAt_id' r).sub_const 2)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx7

theorem q8 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (11) / (12*r)) (((22 - 11*r) / (12*r^3)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (12*r : ℝ) ≠ 0 := by positivity
  convert ((hasDerivAt_const r (11 : ℝ)).div ((hasDerivAt_const r (12 : ℝ)).mul (hasDerivAt_id' r)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q8

theorem qx8 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (22 - 11*r) / (12*r^3)) (((11*r^2 - 55*r + 66) / (6*r^5)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (12*r^3 : ℝ) ≠ 0 := by positivity
  convert (((hasDerivAt_const r (22 : ℝ)).add ((hasDerivAt_const r (-11 : ℝ)).mul (hasDerivAt_id' r))).div ((hasDerivAt_const r (12 : ℝ)).mul ((hasDerivAt_id' r).pow 3)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx8

theorem q9 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (-43) / (105*r)) (((43*r - 86) / (105*r^3)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (105*r : ℝ) ≠ 0 := by positivity
  convert ((hasDerivAt_const r (-43 : ℝ)).div ((hasDerivAt_const r (105 : ℝ)).mul (hasDerivAt_id' r)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q9

theorem qx9 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (43*r - 86) / (105*r^3)) (((-86*r^2 + 430*r - 516) / (105*r^5)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (105*r^3 : ℝ) ≠ 0 := by positivity
  convert (((hasDerivAt_const r (-86 : ℝ)).add ((hasDerivAt_const r (43 : ℝ)).mul (hasDerivAt_id' r))).div ((hasDerivAt_const r (105 : ℝ)).mul ((hasDerivAt_id' r).pow 3)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx9

theorem q10 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (10 - 7*r^2) / (210*r)) (((-7*r^3 + 14*r^2 - 10*r + 20) / (210*r^3)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (210*r : ℝ) ≠ 0 := by positivity
  convert (((hasDerivAt_const r (10 : ℝ)).add ((hasDerivAt_const r (-7 : ℝ)).mul ((hasDerivAt_id' r).pow 2))).div ((hasDerivAt_const r (210 : ℝ)).mul (hasDerivAt_id' r)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q10

theorem qx10 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (-7*r^3 + 14*r^2 - 10*r + 20) / (210*r^3)) (((-7*r^3 + 24*r^2 - 50*r + 60) / (105*r^5)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (210*r^3 : ℝ) ≠ 0 := by positivity
  convert (((((hasDerivAt_const r (20 : ℝ)).add ((hasDerivAt_const r (-10 : ℝ)).mul (hasDerivAt_id' r))).add ((hasDerivAt_const r (-7 : ℝ)).mul ((hasDerivAt_id' r).pow 3))).add ((hasDerivAt_const r (14 : ℝ)).mul ((hasDerivAt_id' r).pow 2))).div ((hasDerivAt_const r (210 : ℝ)).mul ((hasDerivAt_id' r).pow 3)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx10

theorem q11 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (2*r) / (45)) (((2*r - 4) / (45*r)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (45 : ℝ) ≠ 0 := by positivity
  convert (((hasDerivAt_const r (2 : ℝ)).mul (hasDerivAt_id' r)).div (hasDerivAt_const r (45 : ℝ)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q11

theorem qx11 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (2*r - 4) / (45*r)) (((4*r - 8) / (45*r^3)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (45*r : ℝ) ≠ 0 := by positivity
  convert (((hasDerivAt_const r (-4 : ℝ)).add ((hasDerivAt_const r (2 : ℝ)).mul (hasDerivAt_id' r))).div ((hasDerivAt_const r (45 : ℝ)).mul (hasDerivAt_id' r)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx11

theorem q12 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (r^2/90 - r/270) / (1)) (((6*r^2 - 13*r + 2) / (270*r)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (1 : ℝ) ≠ 0 := by positivity
  convert ((((hasDerivAt_const r (-1/270 : ℝ)).mul (hasDerivAt_id' r)).add ((hasDerivAt_const r (1/90 : ℝ)).mul ((hasDerivAt_id' r).pow 2))).div (hasDerivAt_const r (1 : ℝ)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q12

theorem qx12 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (6*r^2 - 13*r + 2) / (270*r)) (((3*r^3 - 6*r^2 - r + 2) / (135*r^3)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (270*r : ℝ) ≠ 0 := by positivity
  convert ((((hasDerivAt_const r (2 : ℝ)).add ((hasDerivAt_const r (-13 : ℝ)).mul (hasDerivAt_id' r))).add ((hasDerivAt_const r (6 : ℝ)).mul ((hasDerivAt_id' r).pow 2))).div ((hasDerivAt_const r (270 : ℝ)).mul (hasDerivAt_id' r)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx12

theorem q13 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (24*r^4 - 24*r^3 - 12*r^2 - 54*r - 36) / (r^4*(2*r + 3)^2)) (((-96*r^6 + 336*r^5 - 120*r^4 + 276*r^3 - 306*r^2 - 1404*r - 864) / (r^6*(2*r + 3)^3)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (r^4*(2*r + 3)^2 : ℝ) ≠ 0 := by positivity
  convert ((((((hasDerivAt_const r (-36 : ℝ)).add ((hasDerivAt_const r (-54 : ℝ)).mul (hasDerivAt_id' r))).add ((hasDerivAt_const r (-24 : ℝ)).mul ((hasDerivAt_id' r).pow 3))).add ((hasDerivAt_const r (-12 : ℝ)).mul ((hasDerivAt_id' r).pow 2))).add ((hasDerivAt_const r (24 : ℝ)).mul ((hasDerivAt_id' r).pow 4))).div (((hasDerivAt_id' r).pow 4).mul ((((hasDerivAt_id' r).const_mul 2).add_const 3).pow 2)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms q13

theorem qx13 (r : ℝ) (hr : 2 < r) :
    HasDerivAt (fun r : ℝ => (-96*r^6 + 336*r^5 - 120*r^4 + 276*r^3 - 306*r^2 - 1404*r - 864) / (r^6*(2*r + 3)^3)) (((576*r^8 - 3840*r^7 + 5568*r^6 - 2976*r^5 + 6984*r^4 + 22536*r^3 - 15660*r^2 - 57672*r - 31104) / (r^8*(2*r + 3)^4)) / ((r-2)/r)) r := by
  have hp : 0 < r := by linarith
  have hj : 0 < r - 2 := by linarith
  have hn : (r^6*(2*r + 3)^3 : ℝ) ≠ 0 := by positivity
  convert ((((((((hasDerivAt_const r (-864 : ℝ)).add ((hasDerivAt_const r (-1404 : ℝ)).mul (hasDerivAt_id' r))).add ((hasDerivAt_const r (-306 : ℝ)).mul ((hasDerivAt_id' r).pow 2))).add ((hasDerivAt_const r (-120 : ℝ)).mul ((hasDerivAt_id' r).pow 4))).add ((hasDerivAt_const r (-96 : ℝ)).mul ((hasDerivAt_id' r).pow 6))).add ((hasDerivAt_const r (276 : ℝ)).mul ((hasDerivAt_id' r).pow 3))).add ((hasDerivAt_const r (336 : ℝ)).mul ((hasDerivAt_id' r).pow 5))).div (((hasDerivAt_id' r).pow 6).mul ((((hasDerivAt_id' r).const_mul 2).add_const 3).pow 3)) hn) using 1
  all_goals try funext x
  all_goals simp only [Pi.div_apply, Pi.mul_apply, Pi.add_apply, Pi.pow_apply, Pi.sub_apply, Nat.cast_ofNat, Nat.reduceSub]
  all_goals field_simp <;> ring
#print axioms qx13

end Radial
