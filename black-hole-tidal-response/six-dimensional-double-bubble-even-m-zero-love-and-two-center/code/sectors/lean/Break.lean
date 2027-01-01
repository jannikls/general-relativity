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
theorem mut_drift_B (z a b : ℚ) :
    z*(z+b)+(z-a)*(z+b)+z*(z-a)+2*(-a*z/2 + b*z/2 + z^2) = -a*b - 3*a*z + 3*b*z + 4*z^2 := by ring

theorem mut_potential_B (z a b q : ℚ) :
    z*(z-a)*(z+b)*((1-q)*z+(-a/2 + b/2 + 2*z))+(-a*z/2 + b*z/2 + z^2)^2-(a*z/2 + b*z/2)^2 = z*(z-a)*(z+b)*(-a/2 + b/2 - q*z + 5*z) := by ring

theorem mut_drift_E1 (z a b : ℚ) :
    z*(z+b)+(z-a)*(z+b)+z*(z-a)+2*(-a*b/2 - a*z + b*z/2 + z^2) = -2*a*b - 4*a*z + 3*b*z + 4*z^2 := by ring

theorem mut_potential_E1 (z a b q : ℚ) :
    z*(z-a)*(z+b)*((1-q)*z+(-a + b/2 + 2*z))+(-a*b/2 - a*z + b*z/2 + z^2)^2-(-a*b/2 + b*z/2)^2 = z*(z-a)*(z+b)*(-2*a + b/2 - q*z + 5*z) := by ring

theorem mut_drift_E2 (z a b : ℚ) :
    z*(z+b)+(z-a)*(z+b)+z*(z-a)+2*(-a*b/2 - a*z/2 + b*z + z^2) = -2*a*b - 3*a*z + 4*b*z + 4*z^2 := by ring

theorem mut_potential_E2 (z a b q : ℚ) :
    z*(z-a)*(z+b)*((1-q)*z+(-a/2 + b + 2*z))+(-a*b/2 - a*z/2 + b*z + z^2)^2-(a*b/2 + a*z/2)^2 = z*(z-a)*(z+b)*(-a/2 + 2*b - q*z + 5*z) := by ring

theorem mut_drift_ax (z a b : ℚ) :
    z*(z+b)+(z-a)*(z+b)+z*(z-a)+2*(-a*b - 3*a*z/2 + 3*b*z/2 + 2*z^2) = -3*a*b - 5*a*z + 5*b*z + 6*z^2 := by ring

theorem mut_potential_ax (z a b q : ℚ) :
    z*(z-a)*(z+b)*((1-q)*z+(-3*a/2 + 3*b/2 + 4*z))+(-a*b - 3*a*z/2 + 3*b*z/2 + 2*z^2)^2-(a*b + a*z/2 - b*z/2)^2 = z*(z-a)*(z+b)*(-7*a/2 + 7*b/2 - q*z + 10*z) := by ring

theorem mut_drift_K1 (z a b : ℚ) :
    z*(z+b)+(z-a)*(z+b)+z*(z-a)+2*(-a*b/2 - 3*a*z/2 + b*z + 2*z^2) = -2*a*b - 5*a*z + 4*b*z + 6*z^2 := by ring

theorem mut_potential_K1 (z a b q : ℚ) :
    z*(z-a)*(z+b)*((1-q)*z+(-3*a/2 + b + 4*z))+(-a*b/2 - 3*a*z/2 + b*z + 2*z^2)^2-(-a*b/2 + a*z/2 + b*z)^2 = z*(z-a)*(z+b)*(-7*a/2 + b - q*z + 10*z) := by ring

theorem mut_drift_K2 (z a b : ℚ) :
    z*(z+b)+(z-a)*(z+b)+z*(z-a)+2*(-a*b/2 - a*z + 3*b*z/2 + 2*z^2) = -2*a*b - 4*a*z + 5*b*z + 6*z^2 := by ring

theorem mut_potential_K2 (z a b q : ℚ) :
    z*(z-a)*(z+b)*((1-q)*z+(-a + 3*b/2 + 4*z))+(-a*b/2 - a*z + 3*b*z/2 + 2*z^2)^2-(-a*b/2 - a*z - b*z/2)^2 = z*(z-a)*(z+b)*(-a + 7*b/2 - q*z + 10*z) := by ring

theorem mut_block_degree_0 (r n : ℚ) :
    r*(r-1)+3*r+1-n^2 = (r+2-n)*(r+1+n) := by ring

theorem mut_block_degree_1 (r n : ℚ) :
    r*(r-1)+5*r+4-n^2 = (r+3-n)*(r+2+n) := by ring

theorem mut_block_degree_2 (r n : ℚ) :
    r*(r-1)+7*r+9-n^2 = (r+4-n)*(r+3+n) := by ring

theorem mut_lapse_source (t s a b q : ℚ) :
    2*(t*(t-a)*(t+b)-s*(s-a)*(s+b))-(3*t^2+2*(b-a)*t-a*b+3*s^2+2*(b-a)*s-a*b)*(t-s)+(1-q)*(t-s)^3 = q*(t-s)^3 := by ring

theorem mut_mag_diagonal (q : ℚ) :
    -2*q*(q-1)+8*(q^2-1)-2*(3*q^2+q+8) = 24 := by ring

theorem mut_heavy_diagonal (q : ℚ) :
    -2*q*(q-1)^2*(q-4)+16*q^2*(q-1)*(q-4)-8*(q-4)*(q-1)*(7*q^2+5*q+36)+16*(q-4)*(7*q^3+q^2+64*q+288)-2*(35*q^4-130*q^3+347*q^2+900*q+10368) = 40320 := by ring

theorem mut_heavy_exception (t a b : ℚ) :
    2*a*b-(a+b)*(t+t)+2*t*t = 2*(t+a)*(t-b) := by ring

theorem mut_source_one (n : ℚ) :
    n^2*(n^2-1)^2 = (n*(n-1)*(n+2))^2 := by ring

theorem mut_polar_minor (a b : ℚ) :
    a*b-(-2*a)*b = 2*a*b := by ring

theorem mut_polar_drop (r n : ℚ) :
    (-(2*r+1)*(2*n-1))*((2*r^2*n^2+r^2+2*r*n^2+4*r*n+4*n^2+4*n-8)*(2*n-1))+(r+2)*(2*n-1)^2*(4*r^2*n^2+2*r^2+10*r*n^2+2*r*n-9*r+2*n^2+2*n-4) = 3*r*(r+1)*(n-1)*(2*n-1)^2*(2*n+1) := by ring

theorem mut_twist_ratio :
    ((3/2)^2*(1/3)*(1/5)*(5/3)^2 : ℚ) = 3/5 := by ring

theorem mut_magnetic_weight (x : ℚ) :
    x*(1-x^2)*x*(1-x^2) = x^2*(1-x^2) := by ring

theorem mut_magnetic_drift (x : ℚ) :
    2*x*(1-x^2)^2-4*x^3*(1-x^2) = x*(1-x^2)*(2-4*x^2) := by ring

theorem mut_magnetic_compact_first (u : ℚ) :
    7*(1-u^2)-(5-u^2) = 2-5*u^2 := by ring

theorem mut_magnetic_potential (u : ℚ) :
    35/4*(1-u^2)-5/2*(5-u^2)+15/4 = -25/2*u^2 := by ring

theorem mut_magnetic_raise (r : ℚ) :
    r*(r-1)+6*r+25/4 = (r+3/2)^2 := by ring

theorem mut_denominator_jet (d p b c k : ℚ) :
    (c*d+b-k*b)*d-(k+1)*(b*d-k*p) = c*d^2-2*k*b*d+k*(k-1)*p := by ring

theorem mut_angular_density (x : ℚ) :
    x*(1-x)*(2*x-1)^2 = -4*x^4+8*x^3-4*x^2+x := by ring

theorem mut_angular_integral :
    (-4/5+8/4-5/3+1/2 : ℚ) = 1/15 := by ring

theorem mut_normal_factor :
    (5*(1/30) : ℚ) = 1/5 := by ring

theorem mut_dual_units (k i e : ℚ) :
    16*(k+6*(i+e)) = 16*k+16*i+16*e := by ring

theorem mut_axis_E :
    (-1/8-(1/4)^2/(-1/2) : ℚ) = 1/8 := by ring

theorem mut_axis_K :
    (5/8-(1/4)^2/(-3/2) : ℚ) = 5/8 := by ring

theorem mut_axis_axion :
    (-1/2-0/(-1/2) : ℚ) = 1/2 := by ring

theorem mut_axis_K_minor :
    ((-3/2)*(5/8)-(1/4)^2 : ℚ) = 1 := by ring

theorem mut_two_mass (x y : ℚ) :
    (3*y^2-1)*x*(x^2-3)-(3*x^2-1)*y*(y^2-3) = (x-y)*(3*x^2*y^2-x^2+7*x*y-y^2+3) := by ring

theorem mut_two_angle (x y : ℚ) :
    3*x^2*y^2-x^2+8*x*y-y^2+3+(x-y)^2 = 3*(1-x*y)^2 := by ring

theorem mut_cubic_subresultant (a b c d u : ℚ) :
    9*a*(a*u^3+b*u^2+c*u+d)-(3*a*u+b)*(3*a*u^2+2*b*u+c) = 2*(b^2-3*a*c)*u+(9*a*d-b*c) := by ring

theorem mut_axis_first (s a : ℚ) :
    a^2/2+(4/3-a-2*a^2/3)*s+(2+a)*s^2+4*(a^2/6-1/3)*s = a^2/2+a*s+(2+a)*s^2 := by ring

theorem mut_axis_second (s a : ℚ) :
    a/2+(2/3+a-4*a^2/3)*s+(1+2*a)*s^2+4*(a^2/3-1/6)*s = a/2-a*s+(1+2*a)*s^2 := by ring

theorem mut_axis_spin (s c f : ℚ) :
    f-(f-2*s*c)-2*(s*c) = 2*s*c := by ring

theorem mut_axis_mixed (s b n : ℚ) :
    -2*(s-b)+(n+2)*(s-b) = (n+1)*(s-b) := by ring

theorem mut_gauge_t (t s c : ℚ) :
    -c*((t-s)-(t+s))/4 = -c*s/2 := by ring

theorem mut_gauge_s (t s c : ℚ) :
    -c*((t-s)+(t+s))/4 = c*t/2 := by ring

theorem mut_rotation_raw (b e l : ℚ) :
    3*b/2-((3/2*e-l)+(3*e-l))-(3/2*e-l) = 3*b/2-6*e-3*l := by ring

theorem mut_rot_tidal_lower (n : ℚ) :
    3/2+(2*n-5/2)-(1/2-n) = 3/2*(2*n+1) := by ring

theorem mut_rot_angular (c : ℚ) :
    -(1-c^2)/16-(1+3*c^2)/24 = -5/48+c^2/16 := by ring

theorem mut_rot_torque (d q : ℚ) :
    3*2*(4/3)*d/4-5*6*(4/15)*q/8 = 2*d+q := by ring

end DoubleBubble
