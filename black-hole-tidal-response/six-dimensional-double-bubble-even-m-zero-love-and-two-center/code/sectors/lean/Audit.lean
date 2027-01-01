import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
set_option autoImplicit false
set_option maxHeartbeats 1500000
noncomputable section
namespace DoubleBubble
theorem drift_B (z a b : ℚ) :
    z*(z+b)+(z-a)*(z+b)+z*(z-a)+2*(-a*z/2 + b*z/2 + z^2) = -a*b - 3*a*z + 3*b*z + 5*z^2 := by ring

theorem potential_B (z a b q : ℚ) :
    z*(z-a)*(z+b)*((1-q)*z+(-a/2 + b/2 + 2*z))+(-a*z/2 + b*z/2 + z^2)^2-(a*z/2 + b*z/2)^2 = z*(z-a)*(z+b)*(-a/2 + b/2 - q*z + 4*z) := by ring

theorem drift_E1 (z a b : ℚ) :
    z*(z+b)+(z-a)*(z+b)+z*(z-a)+2*(-a*b/2 - a*z + b*z/2 + z^2) = -2*a*b - 4*a*z + 3*b*z + 5*z^2 := by ring

theorem potential_E1 (z a b q : ℚ) :
    z*(z-a)*(z+b)*((1-q)*z+(-a + b/2 + 2*z))+(-a*b/2 - a*z + b*z/2 + z^2)^2-(-a*b/2 + b*z/2)^2 = z*(z-a)*(z+b)*(-2*a + b/2 - q*z + 4*z) := by ring

theorem drift_E2 (z a b : ℚ) :
    z*(z+b)+(z-a)*(z+b)+z*(z-a)+2*(-a*b/2 - a*z/2 + b*z + z^2) = -2*a*b - 3*a*z + 4*b*z + 5*z^2 := by ring

theorem potential_E2 (z a b q : ℚ) :
    z*(z-a)*(z+b)*((1-q)*z+(-a/2 + b + 2*z))+(-a*b/2 - a*z/2 + b*z + z^2)^2-(a*b/2 + a*z/2)^2 = z*(z-a)*(z+b)*(-a/2 + 2*b - q*z + 4*z) := by ring

theorem drift_ax (z a b : ℚ) :
    z*(z+b)+(z-a)*(z+b)+z*(z-a)+2*(-a*b - 3*a*z/2 + 3*b*z/2 + 2*z^2) = -3*a*b - 5*a*z + 5*b*z + 7*z^2 := by ring

theorem potential_ax (z a b q : ℚ) :
    z*(z-a)*(z+b)*((1-q)*z+(-3*a/2 + 3*b/2 + 4*z))+(-a*b - 3*a*z/2 + 3*b*z/2 + 2*z^2)^2-(a*b + a*z/2 - b*z/2)^2 = z*(z-a)*(z+b)*(-7*a/2 + 7*b/2 - q*z + 9*z) := by ring

theorem drift_K1 (z a b : ℚ) :
    z*(z+b)+(z-a)*(z+b)+z*(z-a)+2*(-a*b/2 - 3*a*z/2 + b*z + 2*z^2) = -2*a*b - 5*a*z + 4*b*z + 7*z^2 := by ring

theorem potential_K1 (z a b q : ℚ) :
    z*(z-a)*(z+b)*((1-q)*z+(-3*a/2 + b + 4*z))+(-a*b/2 - 3*a*z/2 + b*z + 2*z^2)^2-(-a*b/2 + a*z/2 + b*z)^2 = z*(z-a)*(z+b)*(-7*a/2 + b - q*z + 9*z) := by ring

theorem drift_K2 (z a b : ℚ) :
    z*(z+b)+(z-a)*(z+b)+z*(z-a)+2*(-a*b/2 - a*z + 3*b*z/2 + 2*z^2) = -2*a*b - 4*a*z + 5*b*z + 7*z^2 := by ring

theorem potential_K2 (z a b q : ℚ) :
    z*(z-a)*(z+b)*((1-q)*z+(-a + 3*b/2 + 4*z))+(-a*b/2 - a*z + 3*b*z/2 + 2*z^2)^2-(-a*b/2 - a*z - b*z/2)^2 = z*(z-a)*(z+b)*(-a + 7*b/2 - q*z + 9*z) := by ring

theorem block_degree_0 (r n : ℚ) :
    r*(r-1)+3*r+1-n^2 = (r+1-n)*(r+1+n) := by ring

theorem block_top_0 (n : ℚ) :
    (n-1)*(n-2)+3*(n-1)+1-n^2 = 0 := by ring

theorem axis_index_0 (n : ℚ) :
    (-n-1)*(-n-2)+3*(-n-1)+1-n^2 = 0 := by ring

theorem block_degree_1 (r n : ℚ) :
    r*(r-1)+5*r+4-n^2 = (r+2-n)*(r+2+n) := by ring

theorem block_top_1 (n : ℚ) :
    (n-2)*(n-3)+5*(n-2)+4-n^2 = 0 := by ring

theorem axis_index_1 (n : ℚ) :
    (-n-2)*(-n-3)+5*(-n-2)+4-n^2 = 0 := by ring

theorem block_degree_2 (r n : ℚ) :
    r*(r-1)+7*r+9-n^2 = (r+3-n)*(r+3+n) := by ring

theorem block_top_2 (n : ℚ) :
    (n-3)*(n-4)+7*(n-3)+9-n^2 = 0 := by ring

theorem axis_index_2 (n : ℚ) :
    (-n-3)*(-n-4)+7*(-n-3)+9-n^2 = 0 := by ring

theorem lapse_source (t s a b q : ℚ) :
    2*(t*(t-a)*(t+b)-s*(s-a)*(s+b))-(3*t^2+2*(b-a)*t-a*b+3*s^2+2*(b-a)*s-a*b)*(t-s)+(1-q)*(t-s)^3 = -q*(t-s)^3 := by ring

theorem mag_diagonal (q : ℚ) :
    -2*q*(q-1)+8*(q^2-1)-2*(3*q^2+q+8) = -24 := by ring

theorem heavy_diagonal (q : ℚ) :
    -2*q*(q-1)^2*(q-4)+16*q^2*(q-1)*(q-4)-8*(q-4)*(q-1)*(7*q^2+5*q+36)+16*(q-4)*(7*q^3+q^2+64*q+288)-2*(35*q^4-130*q^3+347*q^2+900*q+10368) = -40320 := by ring

theorem heavy_exception (t a b : ℚ) :
    2*a*b-(a+b)*(t+t)+2*t*t = 2*(t-a)*(t-b) := by ring

theorem source_one (n : ℚ) :
    n^2*(n^2-1)^2 = (n*(n-1)*(n+1))^2 := by ring

theorem source_two (n : ℚ) :
    n^2*(n^2-1)^2*(n^2-4)^2 = (n*(n-1)*(n+1)*(n-2)*(n+2))^2 := by ring

theorem ladder_order (n s j : ℚ) :
    4*s+1+2*(2*(n-s)+j) = 4*n+2*j+1 := by ring

theorem ladder_power (n s j : ℚ) :
    2*s-1+2*(n-s)+j = 2*n+j-1 := by ring

theorem rod_indicial (c : ℚ) :
    c*(c-1)+c-c^2 = 0 := by ring

theorem operator_principal (z n : ℚ) :
    ((3*n-1)*(3*n+3)+4-n^2)*(z-1)^2-(6*n+3)*(4*n+1)*z*(z-1)+(4*n+1)*(4*n+2)*z^2 = (4*n+1)*(2*n+1)*(z+1) := by ring

theorem polar_minor (a b : ℚ) :
    a*b-(-2*a)*b = 3*a*b := by ring

theorem polar_split_left (x y : ℚ) :
    (x+2*y)/3-2*((y-x)/3) = x := by ring

theorem polar_split_right (x y : ℚ) :
    (x+2*y)/3+(y-x)/3 = y := by ring

theorem polar_drop (r n : ℚ) :
    (-(2*r+1)*(2*n-1))*((2*r^2*n^2+r^2+2*r*n^2+4*r*n+4*n^2+4*n-8)*(2*n-1))+(r+2)*(2*n-1)^2*(4*r^2*n^2+2*r^2+10*r*n^2+2*r*n-9*r+2*n^2+2*n-4) = 6*r*(r+1)*(n-1)*(2*n-1)^2*(2*n+1) := by ring

theorem rot_dipole (m : ℚ) :
    3/2*(m-1)+3/2 = 3*m/2 := by ring

theorem twist_ratio :
    ((3/2)^2*(1/3)*(1/5)*(5/3)^2 : ℚ) = 5/12 := by ring

theorem residue_rank (u v : ℚ) :
    u^2*v^2-(u*v)^2 = 0 := by ring

theorem torque_kernel (u v : ℚ) :
    u*(-v)+v*u = 0 := by ring

theorem flux_reciprocity (a b c d : ℚ) :
    (a*d-b*c)+(b*c-a*d) = 0 := by ring

theorem magnetic_weight (x : ℚ) :
    x*(1-x^2)*x*(1-x^2) = x^2*(1-x^2)^2 := by ring

theorem magnetic_drift (x : ℚ) :
    2*x*(1-x^2)^2-4*x^3*(1-x^2) = x*(1-x^2)*(2-6*x^2) := by ring

theorem magnetic_compact_second (u : ℚ) :
    (1-u^2)*u^2 = u^2-u^4 := by ring

theorem magnetic_compact_first (u : ℚ) :
    7*(1-u^2)-(5-u^2) = 2-6*u^2 := by ring

theorem magnetic_potential (u : ℚ) :
    35/4*(1-u^2)-5/2*(5-u^2)+15/4 = -25/4*u^2 := by ring

theorem magnetic_raise (r : ℚ) :
    r*(r-1)+6*r+25/4 = (r+5/2)^2 := by ring

theorem magnetic_lower (r : ℚ) :
    r*(r-1)+2*r = r*(r+1) := by ring

theorem denominator_jet (d p b c k : ℚ) :
    (c*d+b-k*b)*d-(k+1)*(b*d-k*p) = c*d^2-2*k*b*d+k*(k+1)*p := by ring

theorem angular_density (x : ℚ) :
    x*(1-x)*(2*x-1)^2 = -4*x^4+8*x^3-5*x^2+x := by ring

theorem angular_integral :
    (-4/5+8/4-5/3+1/2 : ℚ) = 1/30 := by ring

theorem normal_factor :
    (5*(1/30) : ℚ) = 1/6 := by ring

theorem flux_radial (a b r : ℚ) :
    (a+b*r^5)*(-4*a)-a*(-4*a+b*r^5) = -5*a*b*r^5 := by ring

theorem green_product (f g df dg ddf ddg p dp : ℚ) :
    df*p*dg+f*dp*dg+f*p*ddg-dg*p*df-g*dp*df-g*p*ddf = f*(dp*dg+p*ddg)-g*(dp*df+p*ddf) := by ring

theorem bound_square (x y v : ℚ) :
    v^2*y^2-2*v*x*y+x^2 = (v*y-x)^2 := by ring

theorem dual_units (k i e : ℚ) :
    16*(k+6*(i+e)) = 16*k+96*i+96*e := by ring

theorem enclosure_center (k i b : ℚ) :
    16*(k+6*i)+48*b+48*b = 16*(k+6*(i+b)) := by ring

theorem axis_B :
    (0-0/(-1) : ℚ) = 0 := by ring

theorem axis_E :
    (-1/8-(1/4)^2/(-1/2) : ℚ) = 0 := by ring

theorem axis_K :
    (5/8-(1/4)^2/(-3/2) : ℚ) = 2/3 := by ring

theorem axis_axion :
    (-1/2-0/(-1/2) : ℚ) = -1/2 := by ring

theorem axis_gravity_minor :
    ((-1)*(-1/90)-(-1/15)*(-1/6) : ℚ) = 0 := by ring

theorem axis_K_minor :
    ((-3/2)*(5/8)-(1/4)^2 : ℚ) = -1 := by ring

theorem axis_axion_minor :
    ((-1/2)*(-1/2) : ℚ) = 1/4 := by ring

theorem axis_E_minor :
    ((-1/2)*(-1/8)-(1/4)^2 : ℚ) = 0 := by ring

theorem two_mass (x y : ℚ) :
    (3*y^2-1)*x*(x^2-3)-(3*x^2-1)*y*(y^2-3) = (x-y)*(3*x^2*y^2-x^2+8*x*y-y^2+3) := by ring

theorem two_angle (x y : ℚ) :
    3*x^2*y^2-x^2+8*x*y-y^2+3+(x-y)^2 = 3*(1+x*y)^2 := by ring

theorem two_p (x y : ℚ) :
    3*(3*x^2-1)*(3*y^2-1)+(1+x*y)*(8*(x-y)^2-(3*x^2*y^2-x^2+8*x*y-y^2+3)) = -3*x*y*(x^2-3)*(y^2-3) := by ring

theorem two_com (x y : ℚ) :
    x*((x+y)-(x-y))+y*(-(x+y)-(x-y)) = 0 := by ring

theorem two_shift (x z : ℚ) :
    x^2-2*z*x+z^2 = (x-z)^2 := by ring

theorem two_displacement (x y : ℚ) :
    (x+y)^2-(x-y)^2 = 4*x*y := by ring

theorem cubic_subresultant (a b c d u : ℚ) :
    9*a*(a*u^3+b*u^2+c*u+d)-(3*a*u+b)*(3*a*u^2+2*b*u+c) = -2*(b^2-3*a*c)*u+(9*a*d-b*c) := by ring

theorem cubic_derivative (a b c d : ℚ) :
    3*a*(9*a*d-b*c)^2+4*b*(9*a*d-b*c)*(b^2-3*a*c)+4*c*(b^2-3*a*c)^2 = -9*a*(18*a*b*c*d-4*b^3*d+b^2*c^2-4*a*c^3-27*a^2*d^2) := by ring

theorem cubic_second (a b c u : ℚ) :
    (3*a*u+b)^2-3*a*(3*a*u^2+2*b*u+c) = b^2-3*a*c := by ring

theorem cubic_expansion (a b c d r h : ℚ) :
    a*(r+h)^3+b*(r+h)^2+c*(r+h)+d = (a*r^3+b*r^2+c*r+d)+h*(3*a*r^2+2*b*r+c)+h^2*(3*a*r+b)+a*h^3 := by ring

theorem cubic_factor (a u r v : ℚ) :
    a*(u-r)^2*(u-v) = a*u^3-a*(2*r+v)*u^2+a*(r^2+2*r*v)*u-a*r^2*v := by ring

theorem dipole_norm :
    (2*(1-1/3) : ℚ) = 4/3 := by ring

theorem quad_norm :
    (6*(2/3-2/5) : ℚ) = 8/5 := by ring

theorem rotation_dipole_flux :
    (3*2*(4/3) : ℚ) = 8 := by ring

theorem rotation_quad_flux :
    (5*6*(4/15) : ℚ) = 8 := by ring

theorem axis_first (s a : ℚ) :
    a^2/2+(4/3-a-2*a^2/3)*s+(2+a)*s^2+4*(a^2/6-1/3)*s = a^2/2-a*s+(2+a)*s^2 := by ring

theorem axis_second (s a : ℚ) :
    a/2+(2/3+a-4*a^2/3)*s+(1+2*a)*s^2+4*(a^2/3-1/6)*s = a/2+a*s+(1+2*a)*s^2 := by ring

theorem axis_spin (s c f : ℚ) :
    f-(f-2*s*c)-2*(s*c) = 0 := by ring

theorem axis_mixed (s b n : ℚ) :
    -2*(s-b)+(n+2)*(s-b) = n*(s-b) := by ring

theorem gauge_t (t s c : ℚ) :
    -c*((t-s)-(t+s))/4 = c*s/2 := by ring

theorem gauge_s (t s c : ℚ) :
    -c*((t-s)+(t+s))/4 = -c*t/2 := by ring

theorem rotation_raw (b e l : ℚ) :
    3*b/2-((3/2*e-l)+(3*e-l))-(3/2*e-l) = 3*b/2-6*e+3*l := by ring

theorem rot_tidal_lower (n : ℚ) :
    3/2+(2*n-5/2)-(1/2-n) = 3/2*(2*n-1) := by ring

theorem rot_angular (c : ℚ) :
    -(1-c^2)/16-(1+3*c^2)/24 = -5/48-c^2/16 := by ring

theorem rot_torque (d q : ℚ) :
    3*2*(4/3)*d/4-5*6*(4/15)*q/8 = 2*d-q := by ring

theorem antisymmetric_flux (x y : ℚ) :
    -(x-y) = y-x := by ring

theorem charge_poles (a b c d t : ℚ) :
    (a*t+b)*(c*t+d) = a*c*t^2+(a*d+b*c)*t+b*d := by ring

theorem gauge_axis_cover (x : ℚ) :
    x^2-(x-1)*(x+1) = 1 := by ring

theorem EL_gauge (x y u v : ℚ) :
    2*x*u+2*y*v+x*v+y*u = x*u+y*v+(x+y)*(u+v) := by ring

theorem EL_positive (x y : ℚ) :
    2*x^2+2*y^2+2*x*y = x^2+y^2+(x+y)^2 := by ring

theorem odd_divergence (u f g h : ℚ) :
    (2*u-8*u^3+6*u^5)*g+(u^2-2*u^4+u^6)*h-(25/4)*u^2*(1-u^2)*f = u*(1-u^2)*((2-6*u^2)*g+u*(1-u^2)*h-(25/4)*u*f) := by ring

theorem residual_split (x y z : ℚ) :
    (x+y)*z-x*z = y*z := by ring

theorem angle_coordinate (u v : ℚ) :
    (u-v)^2+4*u*v = (u+v)^2 := by ring

theorem energy_bound (e b : ℚ) (_he : 0 ≤ e) (h : e^2 ≤ e*b) (hb : 0 ≤ b) : e ≤ b := by
  by_contra h'
  have k : b < e := lt_of_not_ge h'
  nlinarith [mul_pos (lt_of_le_of_lt hb k) (sub_pos.mpr k)]
theorem energy_interval (e b i k : ℚ) (he : 0 ≤ e) (h : e^2 ≤ e*b) (hb : 0 ≤ b) :
    16*(k+6*i) ≤ 16*(k+6*(i+e)) ∧ 16*(k+6*(i+e)) ≤ 16*(k+6*i)+96*b := by
  have t := energy_bound e b he h hb
  constructor <;> linarith
theorem bottom_nonzero (n l : ℚ) (hn : 2 ≤ n) (hl : 0 < l) :
    0 < 3*l*(l+1)*(n-1)*(2*n-1)^2/(4*(4*n+1)) := by
  have : 0 < n-1 := by linarith
  have : 0 < 2*n-1 := by linarith
  have : 0 < n := by linarith
  positivity
theorem rotation_cancel (x y e : ℚ) (he : e ≠ 0) : x/e*(-y)+y/e*x = 0 := by
  field_simp
  ring
theorem simple_pole (m a : ℚ) (hm : m ≠ 1) : (m-1)*(a/(m-1)) = a := by
  have h := sub_ne_zero.mpr hm
  field_simp
theorem twist_condition (u v x y : ℚ) (hu : u ≠ 0) (h : u*x+v*y=0) :
    x = -v*y/u := by
  apply (eq_div_iff hu).2
  linarith
theorem angular_moment (j : ℚ) (h : 0 ≤ j) :
    1/(j+1)-1/(j+3)=2/((j+1)*(j+3)) := by
  have : 0 < j+1 := by linarith
  have : 0 < j+3 := by linarith
  field_simp
  ring
theorem merger (a b c d u : ℚ) (ha : a ≠ 0) (hn : b^2-3*a*c ≠ 0)
    (hd : 18*a*b*c*d-4*b^3*d+b^2*c^2-4*a*c^3-27*a^2*d^2=0)
    (hu : 2*(b^2-3*a*c)*u=9*a*d-b*c) :
    a*u^3+b*u^2+c*u+d=0 ∧ 3*a*u^2+2*b*u+c=0 ∧ 3*a*u+b ≠ 0 := by
  have e := cubic_derivative a b c d
  rw [hd, ← hu] at e
  have r : 3*a*u^2+2*b*u+c=0 := by
    apply (mul_eq_zero.mp (show (2*(b^2-3*a*c))^2*(3*a*u^2+2*b*u+c)=0 by
      linear_combination e)).resolve_left
    exact pow_ne_zero 2 (mul_ne_zero (by norm_num) hn)
  refine ⟨?_,r,?_⟩
  · have s := cubic_subresultant a b c d u
    rw [r, ← hu] at s
    apply (mul_eq_zero.mp (show (9*a)*(a*u^3+b*u^2+c*u+d)=0 by linarith)).resolve_left
    exact mul_ne_zero (by norm_num) ha
  · intro h
    have t := cubic_second a b c u
    rw [h,r] at t
    apply hn
    linarith

end DoubleBubble
#print axioms DoubleBubble.drift_B
#print axioms DoubleBubble.potential_B
#print axioms DoubleBubble.drift_E1
#print axioms DoubleBubble.potential_E1
#print axioms DoubleBubble.drift_E2
#print axioms DoubleBubble.potential_E2
#print axioms DoubleBubble.drift_ax
#print axioms DoubleBubble.potential_ax
#print axioms DoubleBubble.drift_K1
#print axioms DoubleBubble.potential_K1
#print axioms DoubleBubble.drift_K2
#print axioms DoubleBubble.potential_K2
#print axioms DoubleBubble.block_degree_0
#print axioms DoubleBubble.block_top_0
#print axioms DoubleBubble.axis_index_0
#print axioms DoubleBubble.block_degree_1
#print axioms DoubleBubble.block_top_1
#print axioms DoubleBubble.axis_index_1
#print axioms DoubleBubble.block_degree_2
#print axioms DoubleBubble.block_top_2
#print axioms DoubleBubble.axis_index_2
#print axioms DoubleBubble.lapse_source
#print axioms DoubleBubble.mag_diagonal
#print axioms DoubleBubble.heavy_diagonal
#print axioms DoubleBubble.heavy_exception
#print axioms DoubleBubble.source_one
#print axioms DoubleBubble.source_two
#print axioms DoubleBubble.ladder_order
#print axioms DoubleBubble.ladder_power
#print axioms DoubleBubble.rod_indicial
#print axioms DoubleBubble.operator_principal
#print axioms DoubleBubble.polar_minor
#print axioms DoubleBubble.polar_split_left
#print axioms DoubleBubble.polar_split_right
#print axioms DoubleBubble.polar_drop
#print axioms DoubleBubble.rot_dipole
#print axioms DoubleBubble.twist_ratio
#print axioms DoubleBubble.residue_rank
#print axioms DoubleBubble.torque_kernel
#print axioms DoubleBubble.flux_reciprocity
#print axioms DoubleBubble.magnetic_weight
#print axioms DoubleBubble.magnetic_drift
#print axioms DoubleBubble.magnetic_compact_second
#print axioms DoubleBubble.magnetic_compact_first
#print axioms DoubleBubble.magnetic_potential
#print axioms DoubleBubble.magnetic_raise
#print axioms DoubleBubble.magnetic_lower
#print axioms DoubleBubble.denominator_jet
#print axioms DoubleBubble.angular_density
#print axioms DoubleBubble.angular_integral
#print axioms DoubleBubble.normal_factor
#print axioms DoubleBubble.flux_radial
#print axioms DoubleBubble.green_product
#print axioms DoubleBubble.bound_square
#print axioms DoubleBubble.dual_units
#print axioms DoubleBubble.enclosure_center
#print axioms DoubleBubble.axis_B
#print axioms DoubleBubble.axis_E
#print axioms DoubleBubble.axis_K
#print axioms DoubleBubble.axis_axion
#print axioms DoubleBubble.axis_gravity_minor
#print axioms DoubleBubble.axis_K_minor
#print axioms DoubleBubble.axis_axion_minor
#print axioms DoubleBubble.axis_E_minor
#print axioms DoubleBubble.two_mass
#print axioms DoubleBubble.two_angle
#print axioms DoubleBubble.two_p
#print axioms DoubleBubble.two_com
#print axioms DoubleBubble.two_shift
#print axioms DoubleBubble.two_displacement
#print axioms DoubleBubble.cubic_subresultant
#print axioms DoubleBubble.cubic_derivative
#print axioms DoubleBubble.cubic_second
#print axioms DoubleBubble.cubic_expansion
#print axioms DoubleBubble.cubic_factor
#print axioms DoubleBubble.dipole_norm
#print axioms DoubleBubble.quad_norm
#print axioms DoubleBubble.rotation_dipole_flux
#print axioms DoubleBubble.rotation_quad_flux
#print axioms DoubleBubble.axis_first
#print axioms DoubleBubble.axis_second
#print axioms DoubleBubble.axis_spin
#print axioms DoubleBubble.axis_mixed
#print axioms DoubleBubble.gauge_t
#print axioms DoubleBubble.gauge_s
#print axioms DoubleBubble.rotation_raw
#print axioms DoubleBubble.rot_tidal_lower
#print axioms DoubleBubble.rot_angular
#print axioms DoubleBubble.rot_torque
#print axioms DoubleBubble.antisymmetric_flux
#print axioms DoubleBubble.charge_poles
#print axioms DoubleBubble.gauge_axis_cover
#print axioms DoubleBubble.EL_gauge
#print axioms DoubleBubble.EL_positive
#print axioms DoubleBubble.odd_divergence
#print axioms DoubleBubble.residual_split
#print axioms DoubleBubble.angle_coordinate
#print axioms DoubleBubble.energy_bound
#print axioms DoubleBubble.energy_interval
#print axioms DoubleBubble.bottom_nonzero
#print axioms DoubleBubble.rotation_cancel
#print axioms DoubleBubble.simple_pole
#print axioms DoubleBubble.twist_condition
#print axioms DoubleBubble.angular_moment
#print axioms DoubleBubble.merger
