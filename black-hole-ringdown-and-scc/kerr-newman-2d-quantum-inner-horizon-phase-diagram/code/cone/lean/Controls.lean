import Matching
import Bounds
open KNCone Audit Complex
namespace Trial
set_option maxHeartbeats 1500000
theorem m01_far_K1 (r : ℝ) (hr : r ≠ 0) : HasDerivAt (fun r : ℝ => (r-1)^4/r)
    (3*((r-1)^4/r)/r + 2*(2*(r-1)^3/r)/r) r := by
  have h := (((hasDerivAt_id' r).sub_const 1).fun_pow 4).fun_div (hasDerivAt_id' r) hr
  refine h.congr_deriv ?_
  simp only [Nat.cast_ofNat, Nat.reduceSub]; field_simp; ring
theorem m02_far_B1 (r : ℝ) (hr : r ≠ 0) (h1 : r - 1 ≠ 0) : HasDerivAt (fun r : ℝ => 2*(r-1)^3/r)
    (((6-4/r)*((r-1)^4/r) + 2*(r-1)*(2*(r-1)^3/r) - 3*(r-1)^2*(2*(r-1)^3/r)/r)/(r-1)^2) r := by
  have h := ((((hasDerivAt_id' r).sub_const 1).fun_pow 3).const_mul 2).fun_div (hasDerivAt_id' r) hr
  refine h.congr_deriv ?_
  simp only [Nat.cast_ofNat, Nat.reduceSub]; field_simp; ring
theorem m03_far_A2 (r : ℝ) (hr : r ≠ 0) :
    2*(2*(r-1)^2/r^2) + (6-8/r)*(2*(r-1)^2/r) - 6*(2*(r-1)^3/r)/r = 0 := by field_simp; ring
theorem m04_far_K2 (r : ℝ) (hr : r ≠ 0) : HasDerivAt (fun r : ℝ => (r-1)^4/r^2)
    (-2*(2*(r-1)^2/r) + 3*((r-1)^4/r^2)/r + 2*(2*(r-1)^2/r^2)/r + 3*((r-1)^4/r)/r^2 + 6*(2*(r-1)^3/r)/r^2) r := by
  have h := (((hasDerivAt_id' r).sub_const 1).fun_pow 4).fun_div ((hasDerivAt_id' r).fun_pow 2) (pow_ne_zero 2 hr)
  refine h.congr_deriv ?_
  simp only [Nat.cast_ofNat, Nat.reduceSub]; field_simp; ring
theorem m05_far_B2 (r : ℝ) (hr : r ≠ 0) (h1 : r - 1 ≠ 0) : HasDerivAt (fun r : ℝ => 2*(r-1)^2/r^2)
    (((6-4/r)*((r-1)^4/r^2) + 2*(r-1)*(2*(r-1)^2/r^2) - 3*(r-1)^2*(2*(r-1)^2/r^2)/r - 3*(r-1)^2*(2*(r-1)^3/r)/r^2)/(r-1)^2) r := by
  have h := ((((hasDerivAt_id' r).sub_const 1).fun_pow 2).const_mul 2).fun_div ((hasDerivAt_id' r).fun_pow 2) (pow_ne_zero 2 hr)
  refine h.congr_deriv ?_
  simp only [Nat.cast_ofNat, Nat.reduceSub]; field_simp; ring
theorem m06_far_Z2 (r : ℝ) (hr : r ≠ 0) (h1 : r - 1 ≠ 0) : HasDerivAt (fun r : ℝ => 2*(r-1)^2/r)
    ((-2*((r-1)^4/r^2) + 2*(r-1)*(2*(r-1)^2/r) - 3*(r-1)^2*(2*(r-1)^2/r)/r + 6*((r-1)^4/r)/r)/(r-1)^2) r := by
  have h := ((((hasDerivAt_id' r).sub_const 1).fun_pow 2).const_mul 2).fun_div (hasDerivAt_id' r) hr
  refine h.congr_deriv ?_
  simp only [Nat.cast_ofNat, Nat.reduceSub]; field_simp; ring
theorem m07_near_quadrupole (z x : ℂ) :
    (z^2-1)*(2*z - 2*I*x) = 2*(z+I*x)*(z^2-2*I*x*z-1-2*x^2) + 4*I*x*(1+x^2) := by
  linear_combination (4*z*x^2) * I_sq
theorem m08_near_dipole (c y : ℂ) :
    y*(1-y)*(24*(c+2)*(c+3) - 144*(c+3)*y + 288*y^2) + (c+2*y)*(-4*(c+1)*(c+2)*(c+3) + 24*(c+2)*(c+3)*y - 72*(c+3)*y^2 + 96*y^3)
      + 4*P c y = 0 := by unfold P; ring
theorem m09_dipole_phase (x : ℝ) : P (-1-I*x) 1 * (2-I*x) = -(2+I*x) * P (-1-I*x) 0 := by
  rw [(dipole_inner_value _).1, (dipole_inner_value _).2]; ring
theorem m10_dipole_modulus (x : ℝ) : normSq (I*x*(1+I*x)*(1-I*x)*(2-I*x)) = x^2*(1+x^2)^2*(4+x^2) := by
  simp only [normSq_apply]; simp; ring
theorem m11_four_ninths (m xi2 : ℝ) (h : xi2 = (4-m^2)/20) : (2/3:ℝ)^2 * (5 * (2^2*xi2)) = 4/9*(4-m^2) := by
  subst h; ring
theorem m12_interference (x al xi : ℝ) : 2*((starRingEnd ℂ (2+I*x))*(2*I*al*xi)).re = 4*x*al*xi := by
  simp; ring
theorem m13_dens_l1_m1 (c : ℝ) : (3/4*(1-c)^2+3/4*(1+c)^2)/2 = 1 + P2 c/2 := by unfold P2; ring
theorem m14_dens_l2_m0 (c : ℝ) : 4/5*(15/8*(1-c^2)^2) + 1/5*(15/2*(1-c^2)*c^2) = 1 - P2 c := by unfold P2; ring
theorem m15_dens_l2_m1 (c : ℝ) : (4/5*(5/4*(1+c)^2*(1-c^2)) + 1/5*(5/4*(1+c)^2*(2*c-1)^2)
    + 4/5*(5/4*(1-c)^2*(1-c^2)) + 1/5*(5/4*(1-c)^2*(-2*c-1)^2))/2 = 1 - P2 c/2 := by unfold P2; ring
theorem m16_dens_l2_m2 (c : ℝ) : (4/5*(5/16*(1+c)^4) + 1/5*(5/4*(1+c)^2*(1-c^2))
    + 4/5*(5/16*(1-c)^4) + 1/5*(5/4*(1-c)^2*(1-c^2)))/2 = 1 + P2 c := by unfold P2; ring
theorem m17_dens_cross (c x al s3 s5 : ℝ) (h3 : s3^2 = 3) (h5 : s5^2 = 5) (h : s5 ≠ 0) :
    4*x*al*(s3/(2*s5)) * (((s3/2*(1-c))*(s5/2*(1-c)*(1+2*c)) + (s3/2*(1+c))*(s5/2*(1+c)*(1-2*c)))/2) = -3*al*x*P2 c := by
  unfold P2; field_simp; ring_nf; rw [h3]; ring
theorem m18_pole_bracket (x al : ℝ) : (4+x^2)*(1+1/2) + (3*al^2+(x+al)^2)*(1-1/2) - 3*al*x*1
    = 3/2*(4+(x-al)^2) + (x+al)^2/2 := by ring
theorem m19_coeff_average : (List.range 11).map (coeffF 0) = [-59/5544,0,-223/3240,0,-1457/11340,0,1/135,0,671/3780,0,52/567] := by decide +kernel
theorem m20_coeff_pole : (List.range 11).map (coeffF 1) = [-59/5544,0,-2239/22680,0,-1271/5670,0,1/90,0,328/945,0,59/324] := by decide +kernel
theorem m21_coeff_equator : (List.range 11).map (coeffF (-1/2)) = [-59/5544,0,-611/11340,0,-1829/22680,0,1/180,0,701/7560,0,211/4536] := by decide +kernel
theorem m22_coeff_neutrino : (List.range 8).map coeffN = [-457/80640,0,-17/3840,0,1/768,0,1/3840,0] := by decide +kernel
theorem m23_equator_not_45 : Phi (-1/2) 1 < 0 ∧ 0 < Phi (-1/2) (1001/1000) := by constructor <;> (unfold Phi F0 F2; norm_num)
theorem m24_split_window : 0 < Phi 1 ((95/100)^2) ∧ Phi (-1/2) ((95/100)^2) < 0 := by constructor <;> (unfold Phi F0 F2; norm_num)
theorem m25_avg_bracket40 : Phi 0 (9011843951082821995473561641541509252916/10000000000000000000000000000000000000000) < 0 ∧ 0 < Phi 0 (9011843951082821995473561641541509252917/10000000000000000000000000000000000000000) := by constructor <;> (unfold Phi F0 F2; norm_num)
theorem m26_neutrino_bracket40 : Nu (30189221331788219386115275775192525361245/10000000000000000000000000000000000000000) < 0 ∧ 0 < Nu (30189221331788219386115275775192525361246/10000000000000000000000000000000000000000) := by constructor <;> (unfold Nu; norm_num)
theorem m27_dip_equation (u z : ℝ) : (z^2-1)*dipDD u z - 2*(z+u)*dipD u z = 4*dip u z := by
  unfold dipDD dipD dip; ring
theorem m28_dip_inner (u : ℝ) : dip u (-1) = innerK u*(2+u) := by unfold dip innerK; ring
theorem m29_quad_B (u z : ℝ) :
    (z^2-1)*(2*z-2*u)-2*(z+u)*quad u z = 2*(-4*innerK u)+2*innerK u := by
  unfold quad innerK; ring
theorem m30_throat_indices (v : ℝ) :
    (v*(v-3)-2)*(v*(v-3)-8)-16 = (v+2)*v*(v-3)*(v-5) := by ring
theorem m31_mixing_rational (m : ℚ) :
    (2/3:ℚ)^2 * ((-4)^2/4+1) * 2^2 * ((4-m^2)/20) = 4/9*(4-m^2) := by ring
theorem m32_quadrupole_normalization :
    (2/5:ℚ)^2 * (4*(1/2)^2+(-1/2)^2)*5 = 1 := by norm_num
theorem m33_dipole_wronskian (r : ℝ) (hr : r ≠ 0) (h : r-1 ≠ 0) :
    ((5*r-1)/(4*r*(r-1)))*(2*(r-1)^3/r) -
    (-(5*r^2-5*r+1)/(2*r*(r-1)^2))*((r-1)^4/r) = 5*(r-1)^2/2 := by field_simp; ring
theorem m34_radial_twist (r c a e : ℝ) (hr : r ≠ 0) :
    a*(1-c^2)*(-2/r^2-2/r^3-2*e^2) =
    2*(1-c^2)*((1+1/r+e*r*c)*(-a/r^2)-a*(e/r-c/r^2)*e*r) := by field_simp; ring
theorem m35_angular_twist (r c a e : ℝ) (hr : r ≠ 0) :
    -2*c*a*(2/r+1/r^2+2*e*c-2*e^2*r)+a*(1-c^2)*2*e =
    -2*r^2*((1+1/r+e*r*c)*a*(-e/r^2+2*c/r^3)-a*(e/r-c/r^2)*(-1/r^2+e*c)) := by
  field_simp; ring
theorem m36_weyl_weight (x : ℝ) : 1+(2*x)^2 = 4*(x^2+1/4) := by ring
theorem m37_flux_scaling (x s d g : ℝ) :
    d*(d*x)*((4/9)*d^8*s^3*x*(1+x^2)*g)/4 = d^10/9*s^3*x^2*(1+x^2)*g := by ring
theorem m38_equatorial_gap : Phi (-1/2) 1 = -23/62370 := by unfold Phi F0 F2; norm_num
theorem m39_all_slopes {p b e n : ℝ} (u : Root 1 p) (v : Root 0 b)
    (w : Root (-1/2) e) (h : WeylRoot n) :
    slope p < slope b ∧ slope b < slope e ∧ slope e < slope n :=
  ⟨slope_strict u.1 (pole_avg u v), slope_strict v.1 (avg_equator v w),
   slope_strict w.1 (equator_below_weyl w h)⟩
theorem m40_equator_above_diagonal {e : ℝ} (w : Root (-1/2) e) : 1 / Real.sqrt 2 < slope e := by
  rw [← diagonal]; exact slope_strict one_pos (root_lower le_rfl (by norm_num) w equator_not_45.1)
theorem m41_pole_lambda55 {y : ℝ} (h : Root 1 y) :
    6746365703881101537119002368308590742040195317660516562/10^55 < slope y ∧ slope y < 6746365703881101537119002368308590742040195317660516563/10^55 := by
  refine bracket (by norm_num) (by norm_num) (by norm_num) h.1 h.2
    (fun hi hij h => Phi_mono (by norm_num) (by norm_num) hi hij h) ?_ ?_ <;> (unfold back Phi F0 F2; norm_num)
theorem m42_avg_lambda55 {y : ℝ} (h : Root 0 y) :
    6884853618073002999486365536655762065911275701248491180/10^55 < slope y ∧ slope y < 6884853618073002999486365536655762065911275701248491181/10^55 := by
  refine bracket (by norm_num) (by norm_num) (by norm_num) h.1 h.2
    (fun hi hij h => Phi_mono (by norm_num) (by norm_num) hi hij h) ?_ ?_ <;> (unfold back Phi F0 F2; norm_num)
theorem m43_equator_lambda55 {y : ℝ} (h : Root (-1/2) y) :
    7072673132100274889371344234292800017110383651094165593/10^55 < slope y ∧ slope y < 7072673132100274889371344234292800017110383651094165594/10^55 := by
  refine bracket (by norm_num) (by norm_num) (by norm_num) h.1 h.2
    (fun hi hij h => Phi_mono (by norm_num) (by norm_num) hi hij h) ?_ ?_ <;> (unfold back Phi F0 F2; norm_num)
theorem m44_neutrino_lambda55 {y : ℝ} (h : WeylRoot y) :
    8667047162544250260990674696112002667124937568466256739/10^55 < slope y ∧ slope y < 8667047162544250260990674696112002667124937568466256740/10^55 := by
  refine bracket (by norm_num) (by norm_num) (by norm_num) h.1 h.2
    (fun hi hij h => Nu_mono hi hij h) ?_ ?_ <;> (unfold back Nu; norm_num)
end Trial
