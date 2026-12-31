import Mathlib
namespace Checks

def phase (k e f : ℚ) : ℚ := 40*(e-f)/((k-5)*(k-8))
def flux (r z g : ℚ) : ℚ := 4*r+g*z
def love (x : ℚ) := x/(2*25^5)
def response (a b c : ℚ) := -96*a+24*b-16*c
def test22 (g : ℚ) := phase 10 (-171) (flux (19/2) 9 g)
def test23 (g : ℚ) := phase 11 (-195) (flux 12 9 g)
def test33 (g : ℚ) := phase 12 (-231/4) (flux (15/4) (9/4) g)

theorem slope22 (g : ℚ) : test22 g = -836-36*g := by unfold test22 phase flux; ring
theorem slope23 (g : ℚ) : test23 g = -540-20*g := by unfold test23 phase flux; ring
theorem slope33 (g : ℚ) : test33 g = -1455/14-45*g/14 := by unfold test33 phase flux; ring
theorem sign_forced (g : ℚ) (h : test23 g = -580) : test22 g = -908 := by
  rw [slope23] at h
  rw [slope22]
  linarith
theorem incompatible (g : ℚ) (h : test22 g = 908) : test33 g ≠ -1545/14 := by
  rw [slope22] at h
  rw [slope33]
  intro k
  linarith
theorem cylindrical (a b : ℚ) : 5*a^2+15*a*b/2+21*b^2/8+(3*a+3*b/2)^2/2 =
    19*a^2/2+12*a*b+15*b^2/4 := by ring
theorem sideband (a b : ℚ) : (3*a+3*b/2+2*a/3)^2/16 =
    121*a^2/144+11*a*b/16+9*b^2/64 := by ring
theorem total (a b : ℚ) : 4*(5*a^2+15*a*b/2+21*b^2/8)+(3*a+3*b/2+2*a/3)^2/16+a^2/504 =
    7003*a^2/336+491*a*b/16+681*b^2/64 := by ring
theorem mass : ((5+9*(1+2/3+10/3))/2 : ℚ) = 25 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem angular : (4*3*5*9*(1+2/3)*(1+10/3) : ℚ) = 3900 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem smooth : (5*9 : ℚ) = 45 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem kappa : ((4*(5-45)^2-50^2)/(4*3*5*9*(1+2/3)*(1+10/3)) : ℚ) = 1 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem cm : (80/25 : ℚ) = 16/5 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem quadrupole : (4*25-80^2/25 : ℚ) = -156 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem uniform : (156^2/3900 : ℚ) = 156/25 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem acceleration : (4*3900/25^2 : ℚ) = 624/25 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem project_sum : (325-1540+1216 : ℚ) = 1 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem project_mixed : (200/3-800/3+200 : ℚ) = 0 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem quadratic_response : (response 325 (-1540) 1216 : ℚ) = -87616 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem cross_response : (response (200/3) (-800/3) 200 : ℚ) = -16000 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem diagonal2 : (love (-87616) : ℚ) = -44859392/10000000000 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem cm_raw_to_E : (-2256-240*(79936/750)-300*(-68240/750) : ℚ) = -13488/25 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem cm_raw_to_cross : (128-30*(79936/750) : ℚ) = -76736/25 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem diagonal1 : (love (-13488/25) : ℚ) = -27623424/1000000000000 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem axis_E : (love (45457776/4075) : ℚ) = 45457776/79589843750 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem axis_B : (love (-183205152/815) : ℚ) = -183205152/15917968750 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem cone_rank : (64-60 : ℚ) = 4 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem nullity : (63-60 : ℚ) = 3 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem weyl_skew : (-52796672/4075+183065216/12225 : ℚ) = 987008/489 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem double_skew : (-52796672/4075+207740416/12225 : ℚ) = 1974016/489 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem printed22 : (test22 0 : ℚ) = -836 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem printed23 : (test23 0 : ℚ) = -540 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem printed33 : (test33 0 : ℚ) = -1455/14 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem reverse22 : (test22 2 : ℚ) = -908 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem reverse23 : (test23 2 : ℚ) = -580 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem reverse33 : (test33 2 : ℚ) = -1545/14 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem orbital22 : (test22 (-31/16) : ℚ) = -3065/4 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem orbital23 : (test23 (-31/16) : ℚ) = -2005/4 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem orbital33 : (test33 (-31/16) : ℚ) = -21885/224 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem octupole : ((5/32)*(1/84)*(16/15) : ℚ) = 1/504 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem kerr : ((5/32)*(16/45)*(3/2)^2/2 : ℚ) = 1/16 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem flux22 : (20+121/144+1/504 : ℚ) = 7003/336 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem flux23 : (30+11/16 : ℚ) = 491/16 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem flux33 : (21/2+9/64 : ℚ) = 681/64 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem full22 : (phase 10 (-171) (7003/336) : ℚ) = -64459/84 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem full23 : (phase 11 (-195) (491/16) : ℚ) = -18055/36 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem full33 : (phase 12 (-231/4) (681/64) : ℚ) = -21885/224 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem convention : (phase 4 3 (-2) : ℚ) = 50 := by norm_num [love, response, test22, test23, test33, phase, flux]
theorem recoil_gap : (-64459/84+3065/4 : ℚ) = -47/42 := by norm_num [love, response, test22, test23, test33, phase, flux]
end Checks

-- Axiom inventory
#print axioms Checks.slope22
#print axioms Checks.slope23
#print axioms Checks.slope33
#print axioms Checks.sign_forced
#print axioms Checks.incompatible
#print axioms Checks.cylindrical
#print axioms Checks.sideband
#print axioms Checks.total
#print axioms Checks.mass
#print axioms Checks.angular
#print axioms Checks.smooth
#print axioms Checks.kappa
#print axioms Checks.cm
#print axioms Checks.quadrupole
#print axioms Checks.uniform
#print axioms Checks.acceleration
#print axioms Checks.project_sum
#print axioms Checks.project_mixed
#print axioms Checks.quadratic_response
#print axioms Checks.cross_response
#print axioms Checks.diagonal2
#print axioms Checks.cm_raw_to_E
#print axioms Checks.cm_raw_to_cross
#print axioms Checks.diagonal1
#print axioms Checks.axis_E
#print axioms Checks.axis_B
#print axioms Checks.cone_rank
#print axioms Checks.nullity
#print axioms Checks.weyl_skew
#print axioms Checks.double_skew
#print axioms Checks.printed22
#print axioms Checks.printed23
#print axioms Checks.printed33
#print axioms Checks.reverse22
#print axioms Checks.reverse23
#print axioms Checks.reverse33
#print axioms Checks.orbital22
#print axioms Checks.orbital23
#print axioms Checks.orbital33
#print axioms Checks.octupole
#print axioms Checks.kerr
#print axioms Checks.flux22
#print axioms Checks.flux23
#print axioms Checks.flux33
#print axioms Checks.full22
#print axioms Checks.full23
#print axioms Checks.full33
#print axioms Checks.convention
#print axioms Checks.recoil_gap
