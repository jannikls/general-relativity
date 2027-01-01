import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination
import Mathlib.Analysis.SpecialFunctions.Log.Basic

/- Algebraic certificates. See the technical notes for the squared variables and projections.
   Rows with a "mutate" annotation have an independent negative test in the replay script. -/
set_option autoImplicit false
set_option linter.unusedVariables false
set_option maxHeartbeats 1500000
namespace KNAdS4OneLoop

/- 01. Normalizations of the heat polynomial. X, Y, Z stand for Riemann squared, Ricci squared and scalar curvature squared. -/
-- mutate Z/6=>Z/5
theorem weyl_contraction (X Y Z : ℝ) : (X-2*Y+Z/3) - (X-4*Y+Z) = 2*(Y-Z/4)-Z/6 := by
  ring

-- mutate 24*p=>12*p
theorem kn_euler (W h p : ℝ) : W-2*(36*p^2+4*h^2-(-12*p)^2/4)+(-12*p)^2/6 = W-8*h^2+24*p^2 := by
  ring

-- mutate 12*p=>10*p
theorem ricci_trace (p h : ℝ) : 2*(-3*p+h)+2*(-3*p-h) = -12*p := by
  ring

-- mutate 4*h=>2*h
theorem ricci_squares (p h : ℝ) : 2*(-3*p+h)^2+2*(-3*p-h)^2 = 36*p^2+4*h^2 := by
  ring

-- mutate 6*r=>5*r
theorem real4 (r z : ℝ) : (r^2-z^2)^2-(2*r*z)^2 = r^4-6*r^2*z^2+z^4 := by
  ring

-- mutate 5*r*z=>6*r*z
theorem real5 (r z : ℝ) : r*(r^4-6*r^2*z^2+z^4)-z*(4*r^3*z-4*r*z^3) = r^5-10*r^3*z^2+5*r*z^4 := by
  ring

-- mutate 15*r^2=>16*r^2
theorem real6 (r z : ℝ) : (r^3-3*r*z^2)^2-(3*r^2*z-z^3)^2 = r^6-15*r^4*z^2+15*r^2*z^4-z^6 := by
  ring

-- mutate 96*m=>48*m
theorem psi_square (m q A B C : ℝ) : 48*(m^2*A-2*m*q*B+q^2*C) = 48*m^2*A-96*m*q*B+48*q^2*C := by
  ring

-- mutate 190*X=>191*X
theorem graviton_bulk (X l : ℝ) : (60*(-16*l)+180*(16*l-4*(4*l)+3*X)+30*(-6*X)+10*(80*l+2*X-8*l))/2 = 190*X-120*l := by
  ring

-- mutate 1968*l=>1967*l
theorem gravity_ghost (X l : ℝ) : -(60*16*l+180*4*l-30*X+4*(80*l+2*X-8*l)) = 22*X-1968*l := by
  ring

-- mutate 53/45=>52/45
theorem vacuum_sum (X l : ℝ) : (190*X-120*l+22*X-1968*l)/180 = 53/45*X-58/5*l := by
  ring

-- mutate 212/45=>211/45
theorem vacuum_top : (4:ℚ)*53/45 = 212/45 := by
  norm_num

-- mutate 87/5=>86/5
theorem vacuum_shape : (58:ℚ)/5*3/2 = 87/5 := by
  norm_num

-- mutate 179*X=>178*X
theorem coupled_trace (X Y l f n : ℝ) : (14*(72*l+2*X-2*(Y-4*l))+60*(-32*l+24*f)+180*(32*l-7*Y+3*X-18*f+3*n)+30*(-224*l+60*f+56*Y-18*n-7*X))/360 = (179*X+196*Y-880*l)/180 := by
  ring

-- mutate 277/180=>276/180
theorem bulk_basis (X Y Z : ℝ) : (179*X+196*Y-55*Z)/180 = -277/180*(X-4*Y+Z)+38/15*(X-2*Y+Z/3)+7/18*Z := by
  ring

-- mutate 13/36=>11/36
theorem ghost_basis (X Y Z : ℝ) : -(5*(5*Z+2*X-2*Y)+60*Z+180*Y-30*X)/180 = 13/36*(X-4*Y+Z)-1/4*(X-2*Y+Z/3)-3/4*Z := by
  ring

-- mutate 11/720=>10/720
theorem spinor_basis (X Y Z : ℝ) : -(4*(5*Z+2*X-2*Y)-60*Z+45*Z-15*X)/720 = -11/720*(X-4*Y+Z)+1/40*(X-2*Y+Z/3) := by
  ring

-- mutate 53/45=>54/45
theorem em_a : (277:ℚ)/180-13/36 = 53/45 := by
  norm_num

-- mutate 137/60=>138/60
theorem em_c : (38:ℚ)/15-1/4 = 137/60 := by
  norm_num

-- mutate -13/36=>13/36
theorem em_b : (7:ℚ)/18-3/4 = -13/36 := by
  norm_num

-- mutate 199/45=>198/45
theorem em_top : (4:ℚ)*(137/60-53/45) = 199/45 := by
  norm_num

-- mutate 89/5=>88/5
theorem em_k : (4:ℚ)*(137/60-6*(-13/36)) = 89/5 := by
  norm_num

-- mutate 881/720=>880/720
theorem nu_a : (53:ℚ)/45+3*11/720 = 881/720 := by
  norm_num

-- mutate 283/120=>281/120
theorem nu_c : (137:ℚ)/60+3/40 = 283/120 := by
  norm_num

-- mutate 817/180=>815/180
theorem nu_top : (4:ℚ)*(283/120-881/720) = 817/180 := by
  norm_num

-- mutate 181/10=>179/10
theorem nu_k : (4:ℚ)*(283/120-6*(-13/36)) = 181/10 := by
  norm_num

-- mutate 37/12=>38/12
theorem sm_top : ((212:ℚ)-13*12+45*7/4+4)/45 = 37/12 := by
  norm_num

-- mutate 51/2=>50/2
theorem sm_minimal : (87:ℚ)/5+12*2/5+45/10-4*3/10 = 51/2 := by
  norm_num

-- mutate 161/6=>160/6
theorem sm_conformal : (87:ℚ)/5+12*2/5+45/10+4/30 = 161/6 := by
  norm_num


/- 02. Exterior, extremality, and the neutral Hawking–Page curve. A=a², D=L² and U=q². -/
theorem delta_prime (r A D m U : ℝ) (h : 2*m*r*D=(r^2+A)*(D+r^2)+D*U) : r*(2*r*(D+r^2)+2*r*(r^2+A)-2*m*D)=3*r^4+(D+A)*r^2-D*(A+U) := by
  linear_combination -h

theorem volume_reduction (r A D m U : ℝ) (h : 2*m*r*D=(r^2+A)*(D+r^2)+D*U) : 2*r*(m*D-r*(r^2+A))=(r^2+A)*(D-r^2)+D*U := by
  linear_combination h

-- mutate 3*r^4=>2*r^4
theorem ext_charge (r A D : ℝ) : A*(r^2-D)+r^2*(D+3*r^2) = 3*r^4+(D+A)*r^2-A*D := by
  ring

-- mutate 2*r^2*(D=>3*r^2*(D
theorem ext_numerator (r A D : ℝ) : (r^2+A)*(D+r^2)+A*(r^2-D)+r^2*(D+3*r^2)=2*r^2*(D+A+2*r^2) := by
  ring

-- mutate 2/5=>1/5
theorem kappa_zero : (1:ℚ)*2/(1*5) = 2/5 := by
  norm_num

-- mutate -2/7=>2/7
theorem kappa_one : -(2:ℚ)*3/(3*7) = -2/7 := by
  norm_num

-- mutate 4/15=>4/13
theorem kappa_two : (3:ℚ)*4/(5*9) = 4/15 := by
  norm_num

theorem kappa_coeff (n : ℝ) (hn : 0 ≤ n) : (n+1)*(n+2) < (2*n+1)*(2*n+5) := by
  nlinarith

-- mutate -2*k)*z=>-3*k)*z
theorem angular_recursion (r z j k : ℝ) : (2*j+1)*(r^2+z^2)-2*k*z^2 = (2*j+1)*r^2+(2*j+1-2*k)*z^2 := by
  ring

theorem euler_weight (V W S : ℝ) (h : W-2*S+V/6=4) : W=4+2*S-V/6 := by
  linarith

-- mutate 2*c*S=>3*c*S
theorem log_split (a c b V S : ℝ) : -4*a+c*(4+2*S-V/6)+b*V = 4*(c-a)-(c-6*b)*V/6+2*c*S := by
  ring

theorem hp_spin_constant (a D k d : ℝ) : 212/45+k*((D+a^2)^2*(D-D)/((D-a^2)*d))=212/45 := by
  simp

theorem hp_omega (u : ℝ) : 1-(2*u/(1+u^2))^2 = ((1-u^2)/(1+u^2))^2 := by
  have h : 0 < 1+u^2 := by positivity
  field_simp
  ring

theorem hp_temperature (u : ℝ) : (1+(1-u^2)/(1+u^2))/2 = 1/(1+u^2) := by
  have h : 0 < 1+u^2 := by positivity
  field_simp
  ring

theorem hp_entropy (u : ℝ) (h : 0 < 1-u^2) : ((1+u^2)/(1-u^2))*((1-u^2)/(1+u^2)) = 1 := by
  have g : 0 < 1+u^2 := by positivity
  field_simp

theorem hp_shift_solution (C S z d : ℝ) (hs : 0 < S) (h : d*S+C*z=0) : d= -C*z/S := by
  rw [eq_div_iff hs.ne']
  linarith

theorem hp_down (G w p D l : ℝ) (g : 0<G) (v : 0<w) (q : 0<p) (d : 0<D) (h : 0<l) : -(212/45*G*w*l/(p*D)) < 0 := by
  exact neg_neg_of_pos (by positivity)

theorem hr_gap (r a L : ℝ) : (r^2+a^2)-a*L*(1+r^2/L^2) = (1-a/L)*(r^2-a*L) ∨ L=0 := by
  by_cases h : L=0
  · exact Or.inr h
  · left
    field_simp
    ring

-- mutate 3*R-D=>3*R+D
theorem ultra_factor (R D : ℝ) : 3*R^2+2*D*R-D^2=(3*R-D)*(R+D) := by
  ring

theorem ultra_residue (R D : ℝ) (h : R+D ≠ 0) (g : 3*R-D ≠ 0) (d : D≠0) : (R+D)^2*(R-D)/(D*((3*R-D)*(R+D)))=(R+D)*(R-D)/(D*(3*R-D)) := by
  field_simp

-- mutate 2*D-A=>2*D+A
theorem upper_shape_gap (R A D : ℝ) : 3*R^2+(D+A)*R-A*D-3*(R+A)*(R-D)=2*((2*D-A)*R+A*D) := by
  ring

-- mutate R^2-A*D=>R^2+A*D
theorem lower_shape_gap (R A D : ℝ) : 3*R^2+(D+A)*R-A*D+(R+A)*(R-D)=2*(R^2-A*D)+2*R*(R+A) := by
  ring

theorem area_log (k G S p D : ℝ) (g : G≠0) (q : p≠0) (d : D≠0) : k*S/D=(k*G/(p*D))*(p*S/G) := by
  field_simp

theorem rii_gap (z : ℝ) (h : 0≤z) : (1+z/2)^2/(1+z)-1=z^2/(4*(1+z)) := by
  have g : 0<1+z := by positivity
  field_simp
  ring

theorem rii_classical (z : ℝ) (h : 0≤z) : 1≤(1+z/2)^2/(1+z) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg z]

theorem rii_divergence (z : ℝ) (h : 1≤z) : 1+z/8≤(1+z/2)^2/(1+z) := by
  rw [le_div_iff₀ (by linarith)]
  nlinarith

theorem punctured_horizon (R D : ℝ) (p : 0<R) (q : 0<D) : R/(R+D)<1 := by
  rw [div_lt_one (by positivity)]
  linarith

theorem super_euler (r D m : ℝ) (h : 2*m*r*D=(r^2+D)^2) : -2*m*r*m*(D-r^2)*D^2+(m*D-r*(r^2+D))*(r^2+D)^3=0 := by
  linear_combination (-m*D*(D-r^2)+r*(r^2+D)^2)*h


/- 03. Printed residuals, finite-part numerators and normalization of the stress tensor. -/
theorem extremal_bracket (A R D : ℝ) (r : R≠0) (d : D≠0) (h : A*(D-R)=R*(D+3*R)) : 1-A/R-(A+3*R)/D = -2*(A+3*R)/D := by
  field_simp
  linear_combination -h

theorem extremal_gap (A R D : ℝ) (p : 0<A) (q : 0<R) : 1-A/R-(A+3*R)/D < 1-(A+3*R)/D := by
  have h : 0<A/R := by positivity
  linarith

theorem extremal_hr (A R D : ℝ) (h : A*(D-R)=R*(D+3*R)) : (A*D-9*R^2)*(D-R)=R*(D-3*R)^2 := by
  linear_combination D*h

-- mutate H-1=>H+1
theorem arc_scale (H Y c t : ℝ) : -3*c*H*Y^2*t-(-3*c*H^2*Y^2*t) = 3*c*H*(H-1)*Y^2*t := by
  ring

theorem arc_mismatch : (-3:ℚ)*(1+1)*(1*(1-4)+1*(4+3))^2 ≠ -3*(1+1)^2*(1*(1-4)+1*(4+3))^2 := by
  norm_num

theorem arc_stu (a r D : ℝ) (h : r≠0) : r^12*(1+a^2/r^2)^2*(3+(D+a^2)/r^2-a^2*D/r^4)^2 = (a^2+r^2)^2*(a^2*(r^2-D)+r^2*(D+3*r^2))^2 := by
  field_simp
  ring

-- mutate z-t=>z+t
theorem stu_repair (c b d z t : ℝ) : (4*c-2*(c-6*b)*d*z)+2*(c-6*b)*d*t = 4*c-2*(c-6*b)*d*(z-t) := by
  ring

theorem kp_R2_gap (A R D : ℝ) (h : A*(D-R)=R*(D+3*R)) : 12*(A+R)*(D-A-3*R)*R+24*(A+R)*(A+3*R)*R=12*(A+R)*D*A := by
  linear_combination -12*(A+R)*h

theorem kp_W_gap (A R D : ℝ) : 2*(R+D)*(A^2*(D-3*R)+4*A*R*(R+D)-R^2*D+3*R^3)-4*R*(A+R)*((D-A)*(A+6*R+D)+(A+R)*(A+3*R)) = (A*(D-R)-R*(D+3*R))*(2*A*D-2*A*R+6*D*R+2*R^2) := by
  ring

theorem kp_point_ext : (2:ℚ)*(5-1)=1*(5+3) := by
  norm_num

-- mutate -120/13=>0
theorem kp_point_R : (-24:ℚ)*(2+1)*(2+3)/((5-2)*(2+6+5)) = -120/13 := by
  norm_num

-- mutate 216/65=>72/13
theorem kp_point_W : (2:ℚ)*(1+5)*(4*(5-3)+8*(1+5)-5+3)/(5*(2+1)*(2+6+5)) = 216/65 := by
  norm_num

-- mutate 1-2/5=>1+2/5
theorem kp_point_euler : (216:ℚ)/65/(1-2/5)+(-120/13)/6 = 4 := by
  norm_num

-- mutate b*err=>c*err
theorem kp_propagation (W b R err c : ℝ) : (c*W+b*(R+err))-(c*W+b*R) = b*err := by
  ring

-- mutate c-6*b=>c+6*b
theorem squash_numerator (s c b : ℝ) : 2*(s^2*c+6*(1+2*s)*b)-12*b*(1+s)^2=2*(c-6*b)*s^2 := by
  ring

-- mutate 144*=>192*
theorem ct_dictionary (c b : ℝ) : -48*(-3/4)*(2*2*(c-6*b)) = 144*(c-6*b) := by
  ring

-- mutate 336*=>48*
theorem ct_printed_error (c b : ℝ) : 192*(6*b-c)-144*(c-6*b) = 336*(6*b-c) := by
  ring

theorem ct_constraint (c b : ℝ) (h : 6*b=c) : 192*(6*b-c)=144*(c-6*b) := by
  rw [h]
  ring


/- 04. Euler–Heisenberg equation of state. X = v²/Q², a = a_EH/Q². Pressure and temperature carry a factor pi. -/
-- mutate 56*a=>55*a
theorem eh_isotherm (X a : ℝ) : X^3-8*X^2+64*a-X^3/2+2*X^2-8*a = X^3/2-6*X^2+56*a := by
  ring

-- mutate 448*a=>446*a
theorem eh_inflection (X a : ℝ) : 2*(X^3-8*X^2+64*a)-3*X^3+40*X^2-576*a = -(X^3-24*X^2+448*a) := by
  ring

theorem eh_root_zero : (24:ℚ)^3-24*24^2 = 0 := by
  norm_num

-- mutate 576=>575
theorem eh_simple : (3:ℚ)*24^2-48*24 = 576 := by
  norm_num

theorem eh_implicit (d : ℝ) (h : (3*24^2-48*24)*d+448=0) : d= -7/9 := by
  linarith

-- mutate -7/432=>-7/216
theorem eh_v : (-7/9:ℚ)/(2*24)= -7/432 := by
  norm_num

-- mutate -1/162=>1/162
theorem eh_T_bracket : (8/24^2:ℚ)*(-7/9)+64/24^3= -1/162 := by
  norm_num

-- mutate 1/144=>1/145
theorem eh_T_relative : (-1/162:ℚ)/(1-8/24)-(-7/432)=1/144 := by
  norm_num

theorem eh_T_absolute (w : ℝ) (hw : 0<w) : 1/(3*w)*(1/144)=1/(432*w) := by
  field_simp
  ring

theorem eh_T_misprint (w : ℝ) (hw : 1<w) : 1/(432*w)<1/432 := by
  rw [div_lt_div_iff₀ (by positivity) (by norm_num)]
  linarith

-- mutate 7/432=>7/433
theorem eh_P_relative : ((6/24^2:ℚ)*(-7/9)+56/24^3)/(1/2-6/24)-(-7/9)/24=7/432 := by
  norm_num

-- mutate 7/41472=>7/41470
theorem eh_P_absolute : (7/432:ℚ)/96 = 7/41472 := by
  norm_num

-- mutate 3/8=>1/3
theorem eh_R0 : ((1/2:ℚ)-6/24)/(1-8/24)=3/8 := by
  norm_num

-- mutate -1/384=>-302/1000000
theorem eh_R_linear : (3/8:ℚ)*(7/432-7/432-1/144)= -1/384 := by
  norm_num

-- mutate 15625/1812=>43/5
theorem eh_factor : (-1/384:ℚ)/(-302/1000000)=15625/1812 := by
  norm_num

-- mutate 863/100=>862/100
theorem eh_factor_bounds : (862:ℚ)/100 < 15625/1812 ∧ (15625:ℚ)/1812 < 863/100 := by
  norm_num

-- mutate 2*c/5=>2*c/3
theorem eh_mapping (c : ℝ) : -16*c/40= -2*c/5 := by
  ring

-- mutate -c/24=>-c/48
theorem eh_log_match (c : ℝ) : -1/384*(16*c)= -c/24 := by
  ring


/- 05. Normalized RN free energy. R=r/(sqrt(6)Q), D=P/Pc, t=T/Tc. Leading-log expansion parameter G log/(pi Q²). -/
-- mutate 2/3=0=>1/3=0
theorem rn_classical : (1/2:ℚ)-1/12+3/12-2/3=0 ∧ (2/12:ℚ)+6/12-2/3=0 ∧ -(6/12:ℚ)+6/12=0 := by
  norm_num

-- mutate =2=>=3
theorem rn_fourth : (24/12:ℚ)=2 := by
  norm_num

-- mutate c/108=>c/109
theorem rn_h1 (c k : ℝ) : k/72*(1/2-1/12-3/12)+5*c/540=k/432+c/108 := by
  ring

-- mutate c/18=>c/19
theorem rn_h2 (c k : ℝ) : k/72*(2/12-6/12)-30*c/540= -k/216-c/18 := by
  ring

-- mutate 7*c/18=>7*c/17
theorem rn_h3 (c k : ℝ) : k/72*(-6/12-6/12)+210*c/540= -k/72+7*c/18 := by
  ring

-- mutate 28*c=>26*c
theorem rn_pressure (c k p t : ℝ) (a : p/4-2*t/3+k/432+c/108=0) (b : p/2-2*t/3-k/216-c/18=0) : p=(28*c+3*k)/108 := by
  linarith

-- mutate 8*c=>6*c
theorem rn_temperature (c k p t : ℝ) (a : p/4-2*t/3+k/432+c/108=0) (b : p/2-2*t/3-k/216-c/18=0) : t=(8*c+k)/72 := by
  linarith

-- mutate -7*c=>-8*c
theorem rn_radius (c k p d : ℝ) (a : p=(28*c+3*k)/108) (b : 2*d+p/2-k/72+7*c/18=0) : d= -7*c/27 := by
  linarith

-- mutate 5*k=>4*k
theorem rn_explicit_volume (k : ℝ) : 12*k/72*(1/2+1/12-2/12)/3=5*k/216 := by
  ring

-- mutate 56*c=>54*c
theorem rn_specific_volume (c k : ℝ) : -7*c/27+5*k/216= -(56*c-5*k)/216 := by
  ring

-- mutate k-3*c=>k+3*c
theorem rn_ratio_relative (c k : ℝ) : (28*c+3*k)/108-(56*c-5*k)/216-(8*c+k)/72=(k-3*c)/27 := by
  ring

-- mutate -c/24=>-c/27
theorem rn_ratio_absolute (c : ℝ) : 3/8*(-3*c/27) = -c/24 := by
  ring

-- mutate -c/54=>-c/52
theorem rn_TL_invariant (c k : ℝ) : (8*c+k)/72-(28*c+3*k)/216 = -c/54 := by
  ring

theorem rn_TL_drop (c k g p q : ℝ) (a : 0<c) (b : 0<g) (d : 0<p) (e : 0<q) : ((8*c+k)/72-(28*c+3*k)/216)*g/(p*q^2)<0 := by
  rw [rn_TL_invariant, neg_div, neg_mul, neg_div]
  exact neg_neg_of_pos (by positivity)

theorem rn_measured_down (c g p q : ℝ) (a : 0<c) (b : 0<g) (d : 0<p) (e : 0<q) : 3/8-c*g/(24*p*q^2)<3/8 := by
  exact sub_lt_self _ (by positivity)

theorem rn_planck_up (c k z : ℝ) (a : 3*c<k) (b : 0<z) : 3/8+3/8*((k-3*c)/27)*z>3/8 := by
  have h : 0<k-3*c := by linarith
  exact lt_add_of_pos_right _ (by positivity)

-- mutate 73/180=>-73/180
theorem rn_EM_planck : ((89/5:ℚ)-3*(137/60))/27=73/180 := by
  norm_num

-- mutate 49/120=>-49/120
theorem rn_nu_planck : ((181/10:ℚ)-3*(283/120))/27=49/120 := by
  norm_num

-- mutate -137/1440=>137/1440
theorem rn_EM_measured : -(137/60:ℚ)/24= -137/1440 := by
  norm_num

-- mutate -283/2880=>283/2880
theorem rn_nu_measured : -(283/120:ℚ)/24= -283/2880 := by
  norm_num

-- mutate -137/3240=>137/3240
theorem rn_EM_TL : -(137/60:ℚ)/54= -137/3240 := by
  norm_num

-- mutate -283/6480=>283/6480
theorem rn_nu_TL : -(283/120:ℚ)/54= -283/6480 := by
  norm_num

-- mutate 1847/400=>1849/400
theorem rn_Clog : (199/45:ℚ)+(137/60)/30=2699/600 ∧ (817/180:ℚ)+(283/120)/30=1847/400 := by
  norm_num

-- mutate -C/6=>+C/6
theorem rn_volume_choice (c C : ℝ) : (7*c/27+3*(-7*c/27)-(2*(-7*c/27)+C/6)-c/9)= -c/9-C/6 := by
  ring


/- 06. Rotating curve. g=4M² with critical S/π set to one. h is the displacement. P below denotes the critical polynomial. -/
-- mutate 2*x+s*y=>2*x-s*y
theorem mass_expand (t x y s : ℝ) : (t+x+s*t^2)^2+y*(1+s*t)=s^2*t^4+2*s*t^3+(1+2*x*s)*t^2+(2*x+s*y)*t+x^2+y := by
  ring

theorem critical_third (s x y : ℝ) : 6*s^2-6*(x^2+y)=0 ↔ y=s^2-x^2 := by
  constructor <;> intro h <;> linarith

-- mutate s*x^2=>s*x
theorem g_at_critical (s x : ℝ) : (1+x+s)^2+(s^2-x^2)*(1+s)=1+2*x+2*s+2*x*s+2*s^2+s^3-s*x^2 := by
  ring

-- mutate 2*x*s+2*s^2=>2*x*s+3*s^2
theorem g_prime (s x : ℝ) : 3*s^2+4*s+1+2*x*s-x^2-(s^2-x^2)=1+4*s+2*x*s+2*s^2 := by
  ring

-- mutate 8*s^2=>6*s^2
theorem g_second (s x : ℝ) : 6*s^2+4*s+2*(x^2+(s^2-x^2))=8*s^2+4*s := by
  ring

-- mutate 4*s+3)*x^2=>4*s+2)*x^2
theorem critical_reduction (s x : ℝ) : 2*((1+x+s)^2+(s^2-x^2)*(1+s))*(8*s^2+4*s)-(1+4*s+2*x*s+2*s^2)^2=(1+2*s+2*s^2)*(8*s^3+10*s^2+2*s-1)+4*s*(6*s^2+8*s+3)*x-4*s^2*(4*s+3)*x^2 := by
  ring

-- mutate 16*s^3=>15*s^3
theorem critical_discriminant (s : ℝ) : (4*s*(6*s^2+8*s+3))^2+16*s^2*(4*s+3)*(1+2*s+2*s^2)*(8*s^3+10*s^2+2*s-1)=32*s^2*(1+2*s)^2*(8*s^4+16*s^3+16*s^2+10*s+3) := by
  ring

theorem critical_root (A B C w : ℝ) (hw : w^2=B^2+4*A*C) (ha : A≠0) : C+B*((B-w)/(2*A))-A*((B-w)/(2*A))^2=0 := by
  field_simp
  nlinarith

theorem critical_rationalize (A B C w : ℝ) (h : w^2=B^2+4*A*C) (a : A≠0) (b : B+w≠0) : (B-w)/(2*A)= -2*C/(B+w) := by
  field_simp
  nlinarith

-- mutate 6*s-1=>6*s+1
theorem rn_endpoint (s : ℝ) : (1+2*s+2*s^2)*(8*s^3+10*s^2+2*s-1)+4*s*(6*s^2+8*s+3)*s-4*s^2*(4*s+3)*s^2=(1+2*s)^3*(6*s-1) := by
  ring

theorem kerr_bracket : let a : ℚ := 218782/1000000; let b : ℚ := 218783/1000000; 8*a^3+10*a^2+2*a-1<0 ∧ 0<8*b^3+10*b^2+2*b-1 := by
  norm_num

theorem kerr_unique (a b : ℝ) (ha : 0≤a) (hb : a<b) : 8*a^3+10*a^2+2*a-1<8*b^3+10*b^2+2*b-1 := by
  have g : 0<b := by linarith
  have h : 0<(b-a)*(8*(b^2+b*a+a^2)+10*(b+a)+2) := by
    have : 0<b-a := by linarith
    positivity
  linarith

-- mutate 8*s*(1-s^2)=>8*s*(1+s^2)
theorem curve_slope_split (s x : ℝ) : 6*s^2+8*s+3-2*s*(4*s+3)*x=3+8*s*(1-s^2)+2*s*(4*s+3)*(s-x) := by
  ring

theorem quartic_remainder (t s : ℝ) (h : t≠0) : s^2*(t^3+1/t)-s^2*(2+2*(t-1)+4*(t-1)^2)=s^2*(t-1)^4/t := by
  field_simp
  ring

theorem quartic_coefficient (s m g : ℝ) (hm : 0<m) (hg : 0<g) : (s^2/(8*m))/(g/(8*m))=s^2/g := by
  field_simp

theorem quartic_positive (s x : ℝ) (hs : 0<s) (hx : 0≤x) : 0<s^2/(1+4*s+2*x*s+2*s^2) := by
  positivity

-- mutate 1/64=>1/60
theorem quartic_RN : ((1/6:ℚ)^2)/(1+4/6+2/36+2/36)=1/64 := by
  norm_num

theorem pressure_response (H M : ℝ) (h : 0<M) : H+M*(-H/M)=0 := by
  field_simp
  ring

theorem entropy_response (H P d m : ℝ) (h : 0<m) : H+P*d+4*m*(-(H+P*d)/(4*m))=0 := by
  field_simp
  ring

theorem temperature_response (H P d m : ℝ) (h : 0<m) : H+P*d-m*((H+P*d)/m)=0 := by
  field_simp
  ring

-- mutate s*M/2=>s*M/3
theorem running_perturbation (s M V : ℝ) : s/2*(M-2*V)=s*M/2-s*V := by
  ring

theorem running_pressure (s A : ℝ) (a : 0<A) : -(-s*A)/A=s := by
  field_simp

-- mutate s/2=>s/3
theorem running_TL (s : ℝ) : s/2-s*(1/2)=0 := by
  ring

-- mutate 3*V)=>2*V)
theorem running_volume (s m V W : ℝ) : s*W+s/2*(m-3*V-2*W)=s/2*(m-3*V) := by
  ring

theorem running_ratio (s m V : ℝ) (a : 0<V) : s+s/2*(m-3*V)/(3*V)-s/2=s*m/(6*V) := by
  field_simp
  ring

theorem running_positive (s m V : ℝ) (a : 0<V) (b : 0<s) (d : 0<m) : 0<s*m/(6*V) := by
  positivity

theorem vacuum_zero (P T v R L c : ℝ) : c*(0:ℝ)^4*P=0 ∧ c*(0:ℝ)^4*T=0 ∧ c*(0:ℝ)^4*v=0 ∧ c*(0:ℝ)^4*R=0 ∧ c*(0:ℝ)^4*L=0 := by
  simp

theorem charged_TL (c Q d : ℝ) (hc : 0<c) (hq : Q≠0) (hd : d<0) : c*Q^4*d<0 := by
  exact mul_neg_of_pos_of_neg (by positivity) hd

theorem cusp_jacobian (T P Q : ℝ) (t : 0<T) (p : 0<P) (q : 0<Q) : -T*P*Q≠0 := by
  exact mul_ne_zero (mul_ne_zero (neg_ne_zero.mpr t.ne') p.ne') q.ne'

-- mutate 2*b*x^2=>3*b*x^2
theorem landau_branches (x t u b : ℝ) : 2*u*t*x+4*b*x^3=2*x*(u*t+2*b*x^2) := by
  ring

theorem landau_response (t u b x : ℝ) (h : u*t+2*b*x^2=0) : 2*u*t+12*b*x^2= -4*u*t := by
  linear_combination 6*h

-- mutate l^3*h=>l^2*h
theorem landau_scaling (t h x l b : ℝ) : b*(l*x)^4+(l^2*t)*(l*x)^2-(l^3*h)*(l*x)=l^4*(b*x^4+t*x^2-h*x) := by
  ring

-- mutate 3-1=>4-1
theorem mean_field_exponents : (0:ℚ)+2*(1/2)+1=2 ∧ (1/2:ℚ)*(3-1)=1 := by
  norm_num

theorem rounding_windows (u : ℝ) (h : 0<u) : (u^4)*(1/u^2)*(1/u)^2=1 ∧ (u^4)*(1/u^3)*(1/u)=1 := by
  constructor <;> field_simp

theorem rounding_ratio (u l : ℝ) (h : 0<u) : (l/u^4)/(1/u^3)=l/u := by
  field_simp


/- 07. Canonical coexistence. Bounds on the logarithmic derivative of the positive charge kernel. -/
theorem kernel_radius (t r u s : ℝ) (h : t=r^2+u*r^2+s*u*r^2) : t=r^2*(1+(1+s)*u) := by
  linear_combination h

theorem kernel_xi (u s : ℝ) (hu : 0≤u) (hs : 0≤s) : 1-s*u/(1+(1+s)*u)=(1+u)/(1+(1+s)*u) := by
  have h : 0<1+(1+s)*u := by positivity
  field_simp
  ring

theorem kernel_weight (u w : ℝ) (p : 0≤u) (a : 0≤w) (b : w≤1) : 3*u*w/(1+u*w)≤3*u/(1+u) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg p (sub_nonneg.mpr b)]

theorem kernel_h (s x : ℝ) (a : 0≤s) (b : 0≤x) : (1+2*s)/(1+x+s)≤(1+2*s)/(1+s) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith

theorem kernel_bound (s u : ℝ) (hs : 0≤s) (hu : 0≤u) : u/(1+(1+s)*u)<1/(1+s) := by
  rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  linarith

theorem kernel_log_reduction (s u h e : ℝ) (hu : 0≤u) (hs : 0≤s) : -5/2-2*h*(3*u/(1+u)-e-(1+s)*u/(2*(1+(1+s)*u)))-s*u/(2*(1+(1+s)*u))= -5/2-2*h*(3*u/(1+u)-e)+(h*(1+s)-s/2)*(u/(1+(1+s)*u)) := by
  have g : 0<1+(1+s)*u := by positivity
  have j : 0<1+u := by positivity
  field_simp
  ring

theorem kernel_strict (s u h d : ℝ) (p : 0≤s) (q : 0≤u) (g : 0≤h) (j : 0≤d) (b : h*(1+s)≤1+2*s) : -5/2-2*h*d+(h*(1+s)-s/2)*(u/(1+(1+s)*u)) < -1 := by
  have v : 0≤u/(1+(1+s)*u) := by positivity
  have m := mul_le_mul_of_nonneg_right b v
  have n : (1+3*s/2)*(u/(1+(1+s)*u))<3/2 := by
    rw [← mul_div_assoc, div_lt_iff₀ (by positivity)]
    linarith
  nlinarith [mul_nonneg g j]

theorem kernel_decreasing (F S d : ℝ) (p : 0<F) (q : 0<S) (h : d*S/F< -1) : d<0 := by
  rw [div_lt_iff₀ p] at h
  by_contra! h'
  nlinarith [mul_nonneg h' q.le]

theorem coexistence_sign (c q z S L A B : ℝ) (p : 0<c) (r : q≠0) (v : 0<z) (w : S<L) (h : B<A) : (-c*q^4*z*B-(-c*q^4*z*A))/(L-S)>0 := by
  have t : 0<A-B := by linarith
  have m : 0<c*q^4*z*(A-B) := by positivity
  apply div_pos _ (by linarith)
  linarith

theorem coexistence_vacuum (c z S L A B : ℝ) : (-c*(0:ℝ)^4*z*B-(-c*(0:ℝ)^4*z*A))/(L-S)=0 := by
  simp

-- mutate 5/36=>4/36
theorem rn_coexistence_poly (t : ℝ) : 1-7*t+11*t^2=5/36+10/3*(1/6-t)+11*(1/6-t)^2 := by
  ring

theorem rn_coexistence_positive (t : ℝ) (h : t≤1/6) : 0<1-7*t+11*t^2 := by
  rw [rn_coexistence_poly]
  have p : 0≤1/6-t := by linarith
  positivity

theorem rn_coexistence_shift (c k t : ℝ) (a : 0<c) (b : 0≤k) (p : 0<t) (q : t≤1/6) : 0<2*c*(1-7*t+11*t^2)/(5*t*(1-2*t))+k*t/(2*(1-2*t)) := by
  have h := rn_coexistence_positive t q
  have j : 0<1-2*t := by linarith
  positivity

-- mutate c/2+k/8=>c/2-k/8
theorem rn_coexistence_endpoint (c k : ℝ) : 2*c*(1-7/6+11/36)/(5*(1/6)*(1-2/6))+k*(1/6)/(2*(1-2/6))=c/2+k/8 := by
  ring

-- mutate 3*l*r=>4*l*r
theorem fifth_difference (l r : ℝ) : l^5-r^5=(l-r)*((l+r)^4-3*l*r*(l+r)^2+(l*r)^2) := by
  ring

-- mutate 11*t^2=>10*t^2
theorem rn_coexistence_roots (t : ℝ) : (1-2*t)^2-3*t*(1-2*t)+t^2=1-7*t+11*t^2 := by
  ring


/- 08. Grand canonical surface, dimensionless rho=R, u=a²/r². f denotes squared potential. -/
theorem hp_gibbs_numerator (R A D q : ℝ) : ((R+A)*(D+R)+D*q)*R-4*D*q*R-(3*R^2+(D+A)*R-D*(A+q))*(R+A)+((R+A)*(D+R)+D*q)*R= (R+A)^2*(D-R)-D*q*(R-A) := by
  ring

theorem hp_charge (u R f : ℝ) (h : f*(1-u)=1-R) : (1-R)*(1+u)^2-f*(1+u)^2*(1-u)=0 := by
  linear_combination -(1+u)^2*h

theorem hp_domain (u R f : ℝ) (h : f*(1-u)=1-R) : R-u=(1-f)*(1-u) := by
  linear_combination h

theorem hp_temperature_numerator (u R f : ℝ) (h : f*(1-u)=1-R) : 3*R+1+R*u-u-f*(1+u)^2=4*(1-f) := by
  linear_combination (3+u)*h

-- mutate 1-R*u=>1+R*u
theorem hp_speed_gap (u R : ℝ) : R*(1+u)^2-u*(1+R)^2=(R-u)*(1-R*u) := by
  ring

theorem hp_speed_positive (u R : ℝ) (g : 0≤u) (h : u<R) (w : R*u<1) : 0<R*(1+u)^2-u*(1+R)^2 := by
  rw [hp_speed_gap]
  exact mul_pos (sub_pos.mpr h) (by linarith)

theorem hp_stability (u R f : ℝ) (a : u<1) (h : f*(1-u)=1-R) : f<1 ↔ u<R := by
  have e := hp_domain u R f h
  constructor
  · intro g
    nlinarith [mul_pos (sub_pos.mpr g) (sub_pos.mpr a)]
  · intro g
    by_contra! j
    nlinarith [mul_nonneg (sub_nonneg.mpr j) (sub_nonneg.mpr a.le)]

theorem hp_shape_reduction (R u f : ℝ) (h : f*(1-u)=1-R) : (1-R)+f*(1+u)=2*f := by
  linear_combination -h

-- mutate f^2=>f^3
theorem hp_kernel_reduction (f u : ℝ) : f^2*(1-u)^2=(f*(1-u))^2 := by
  ring

theorem hp_measured_positive (C c k R u w : ℝ) (g : 0<C) (a : 0<c) (b : 0<k) (r : 0<R) (p : 0≤u) (h : u<1) (t : 0<w) : 0<C+c*(1-R)^2*(1+u)^3*k/(R*(1-u)*w) := by
  have z : 0<1-u := by linarith
  positivity

theorem hp_measured_down (C X G l p H : ℝ) (a : 0<C) (b : 0<X) (c : 0<G) (d : 0<l) (e : 0<p) (f : 0<H) : -(C*G*X*l/(p*H))<0 := by
  exact neg_neg_of_pos (by positivity)

theorem rn_hp_bare (f : ℝ) (h : f≠1) : 199/45-89*f/10+137*f^2/(150*(1-f))=(4416*f^2-5995*f+1990)/(450*(1-f)) := by
  have g : 1-f≠0 := sub_ne_zero.mpr (Ne.symm h)
  field_simp
  ring

-- mutate 1990=>2100
theorem rn_hp_window : (4416:ℚ)*(2/3)^2-5995*(2/3)+1990<0 := by
  norm_num

-- mutate 8994=>8995
theorem hp_neutrinos (f : ℝ) : (1-f)*(817/180-181*f/20)+283*f^2/300=(4085-12230*f+8994*f^2)/900 := by
  ring

-- mutate 1/4=>1/2
theorem fast_kernel : ((3+2+3:ℚ)/(16*2))=1/4 := by
  norm_num

theorem fast_EM (f : ℝ) (h : f≤1) : -(89/5)+4*(137/60)*f<0 := by
  linarith

theorem fast_nu (f : ℝ) (h : f≤1) : -(181/10)+4*(283/120)*f<0 := by
  linarith

-- mutate -49/972=>-48/972
theorem eh_second_root : (576:ℚ)*(-49/972)+48*(-7/9)^2=0 := by
  norm_num


/- 09. Additional cross-checks, with denominators cleared before ring normalization. -/
theorem integrated_euler (R A D U N : ℝ) (h : N=(R+A)*(D+R)+D*U) : (U*D-N)*(2*U*R*D+N*(A-R))+(N-2*R*(R+A))*(R+A)^3=(D-A)*(R+A)^2*(3*R^2+(D+A)*R-D*(A+U)) := by
  rw [h]
  ring

theorem ext_euler_relation (A R D d X : ℝ) (h : d*(A+6*R+D)=D*(R+A)) : -24*d*(3*R+A)*(A+6*R+D)*X= -24*(R+A)*(3*R+A)*D*X := by
  linear_combination -24*(3*R+A)*X*h

-- mutate -24*=>-12*
theorem ext_angular_weight (A R : ℝ) : -144/4*(2*R+2*A/3)= -24*(3*R+A) := by
  ring

-- mutate 1+u)^3=>1+u)^2
theorem hp_charged_quartic (f u : ℝ) : f^2*(1+u)^4*(1+u)*(1-u)^2=(f*(1-u))^2*(1+u)^3*(1+u)^2 := by
  ring

theorem hp_identity_k (u f R : ℝ) (h : 1-R=f*(1-u)) : (1-R)*(1+u)+f*(1+u)^2=2*f*(1+u) := by
  linear_combination (1+u)*h

theorem hp_shape_w (R u f : ℝ) (h : 1-R=f*(1-u)) : f*(R-u)=(1-R)*(1-f) := by
  linear_combination -h

-- mutate V/2=>V/4
theorem scheme_first_order (p e M V : ℝ) : (1+p*e/2)*(M-e*p^2*V)-M=e*(p*M/2-p^2*V)-e^2*p^3*V/2 := by
  ring

theorem rotation_ratio_flip (c k x w d : ℝ) (h : 0<c) (g : x≠0) (m : 0<d) (b : c*x^2*d<k*w) : -c*x^2*d<0 ∧ 0< -c*x^2*d+k*w := by
  have z : 0<c*x^2*d := by positivity
  constructor <;> linarith

-- mutate -p*q=>p*q
theorem quartic_shift_jacobian (p q r a b : ℝ) : (-1)*(p*q-0*r)-a*(0*q-0*b)= -p*q := by
  ring

-- mutate -t*C=>+t*C
theorem entropy_zero_mode (F t C S : ℝ) : F-t*(S+C)=(F-t*S)-t*C := by
  ring

theorem finite_size_along (u l : ℝ) (h : 0<u) : (l/u^4)/(1/u^2)=l/u^2 := by
  field_simp

-- mutate 8*e^2=>6*e^2
theorem eh_hamiltonian (D e : ℝ) : D*(D-4*e*D^3)-(D-4*e*D^3)^2/2-e*D^4=D^2/2-e*D^4-8*e^2*D^6 := by
  ring

-- mutate /36=>/35
theorem electron_normalization : (4/45:ℚ)/144=(1/45:ℚ)/36 := by
  norm_num

theorem eh_ratio_reduction (X a : ℝ) (h : X^3-24*X^2+448*a=0) : 8*(X^3/2-6*X^2+56*a)=3*X^2*(X-8) := by
  linear_combination h

theorem eh_ratio_denominator (X a : ℝ) (h : X^3-24*X^2+448*a=0) : 7*(X^3-8*X^2+64*a)=2*X^2*(3*X-16) := by
  linear_combination h

-- mutate -1/384=>-302/1000000
theorem eh_rational_linear : ((21:ℚ)*(-7/9)-48*(-7/9)*(3/8))/(16*(3*24-16))= -1/384 := by
  norm_num

-- mutate -23/82944=>222/1000000
theorem eh_rational_quadratic : ((21:ℚ)*(-49/972)-48*(-49/972)*(3/8)-48*(-7/9)*(-1/384))/(16*(3*24-16))= -23/82944 := by
  norm_num

end KNAdS4OneLoop
