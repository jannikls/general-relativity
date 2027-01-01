"""Generate standalone additional Lean statements. Mutants alter only the displayed mathematical claims."""
if not __debug__:
    raise SystemExit("Verification requires assertions. Disable -O, -OO and PYTHONOPTIMIZE.")
import sympy as s
import re
from pathlib import Path
from seeds import signs
header="""import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
set_option autoImplicit false
set_option maxHeartbeats 1500000
noncomputable section
namespace DoubleBubble
"""
ok=[]
bad=[]
def identity(name,args,lhs,rhs,mut=None):
    binder=' ('+args+' : ℚ)' if args else ''
    def make(n,r):
        return f'theorem {n}{binder} :\n    {lhs} = {r} := by ring\n'
    ok.append(make(name,rhs))
    if mut:bad.append(make('mut_'+name,mut))
def text(e):return str(s.expand(e)).replace('**','^')
z,a,b,q=s.symbols('z a b q')
P=z*(z-a)*(z+b)
for name,c in signs.items():
    if name=='lapse':continue
    def A(v):return sum(r*w/2 for r,w in zip(v,[z*(z+b),(z-a)*(z+b),z*(z-a)]))
    g=A(list(map(abs,c)));f=A(c)
    V=s.cancel((g*g-f*f)/P)
    B=s.diff(P,z)+2*g
    g1=text(g);f1=text(f)
    identity('drift_'+name,'z a b',f'z*(z+b)+(z-a)*(z+b)+z*(z-a)+2*({g1})',text(B),text(B-z*z))
    identity('potential_'+name,'z a b q',f'z*(z-a)*(z+b)*((1-q)*z+({text(s.diff(g,z))}))+({g1})^2-({f1})^2',f'z*(z-a)*(z+b)*({text((1-q)*z+s.diff(g,z)+V)})',f'z*(z-a)*(z+b)*({text((2-q)*z+s.diff(g,z)+V)})')
# The full indicial recursion for the three possible degrees
for j in range(3):
    identity('block_degree_'+str(j),'r n',f'r*(r-1)+{3+2*j}*r+{(j+1)**2}-n^2',f'(r+{j+1}-n)*(r+{j+1}+n)',f'(r+{j+2}-n)*(r+{j+1}+n)')
    identity('block_top_'+str(j),'n',f'(n-{j+1})*(n-{j+2})+{3+2*j}*(n-{j+1})+{(j+1)**2}-n^2','0')
    identity('axis_index_'+str(j),'n',f'(-n-{j+1})*(-n-{j+2})+{3+2*j}*(-n-{j+1})+{(j+1)**2}-n^2','0')
for name,args,lhs,rhs,mut in [
('lapse_source','t s a b q','2*(t*(t-a)*(t+b)-s*(s-a)*(s+b))-(3*t^2+2*(b-a)*t-a*b+3*s^2+2*(b-a)*s-a*b)*(t-s)+(1-q)*(t-s)^3','-q*(t-s)^3','q*(t-s)^3'),
('mag_diagonal','q','-2*q*(q-1)+8*(q^2-1)-2*(3*q^2+q+8)','-24','24'),
('heavy_diagonal','q','-2*q*(q-1)^2*(q-4)+16*q^2*(q-1)*(q-4)-8*(q-4)*(q-1)*(7*q^2+5*q+36)+16*(q-4)*(7*q^3+q^2+64*q+288)-2*(35*q^4-130*q^3+347*q^2+900*q+10368)','-40320','40320'),
('heavy_exception','t a b','2*a*b-(a+b)*(t+t)+2*t*t','2*(t-a)*(t-b)','2*(t+a)*(t-b)'),
('source_one','n','n^2*(n^2-1)^2','(n*(n-1)*(n+1))^2','(n*(n-1)*(n+2))^2'),
('source_two','n','n^2*(n^2-1)^2*(n^2-4)^2','(n*(n-1)*(n+1)*(n-2)*(n+2))^2',None),
('ladder_order','n s j','4*s+1+2*(2*(n-s)+j)','4*n+2*j+1',None),
('ladder_power','n s j','2*s-1+2*(n-s)+j','2*n+j-1',None),
('rod_indicial','c','c*(c-1)+c-c^2','0',None),
('operator_principal','z n','((3*n-1)*(3*n+3)+4-n^2)*(z-1)^2-(6*n+3)*(4*n+1)*z*(z-1)+(4*n+1)*(4*n+2)*z^2','(4*n+1)*(2*n+1)*(z+1)',None),
('polar_minor','a b','a*b-(-2*a)*b','3*a*b','2*a*b'),
('polar_split_left','x y','(x+2*y)/3-2*((y-x)/3)','x',None),
('polar_split_right','x y','(x+2*y)/3+(y-x)/3','y',None),
('polar_drop','r n','(-(2*r+1)*(2*n-1))*((2*r^2*n^2+r^2+2*r*n^2+4*r*n+4*n^2+4*n-8)*(2*n-1))+(r+2)*(2*n-1)^2*(4*r^2*n^2+2*r^2+10*r*n^2+2*r*n-9*r+2*n^2+2*n-4)','6*r*(r+1)*(n-1)*(2*n-1)^2*(2*n+1)','3*r*(r+1)*(n-1)*(2*n-1)^2*(2*n+1)'),
('rot_dipole','m','3/2*(m-1)+3/2','3*m/2',None),
('twist_ratio','','(3/2)^2*(1/3)*(1/5)*(5/3)^2','5/12','3/5'),
('residue_rank','u v','u^2*v^2-(u*v)^2','0',None),
('torque_kernel','u v','u*(-v)+v*u','0',None),
('flux_reciprocity','a b c d','(a*d-b*c)+(b*c-a*d)','0',None),
('magnetic_weight','x','x*(1-x^2)*x*(1-x^2)','x^2*(1-x^2)^2','x^2*(1-x^2)'),
('magnetic_drift','x','2*x*(1-x^2)^2-4*x^3*(1-x^2)','x*(1-x^2)*(2-6*x^2)','x*(1-x^2)*(2-4*x^2)'),
('magnetic_compact_second','u','(1-u^2)*u^2','u^2-u^4',None),
('magnetic_compact_first','u','7*(1-u^2)-(5-u^2)','2-6*u^2','2-5*u^2'),
('magnetic_potential','u','35/4*(1-u^2)-5/2*(5-u^2)+15/4','-25/4*u^2','-25/2*u^2'),
('magnetic_raise','r','r*(r-1)+6*r+25/4','(r+5/2)^2','(r+3/2)^2'),
('magnetic_lower','r','r*(r-1)+2*r','r*(r+1)',None),
('denominator_jet','d p b c k','(c*d+b-k*b)*d-(k+1)*(b*d-k*p)','c*d^2-2*k*b*d+k*(k+1)*p','c*d^2-2*k*b*d+k*(k-1)*p'),
('angular_density','x','x*(1-x)*(2*x-1)^2','-4*x^4+8*x^3-5*x^2+x','-4*x^4+8*x^3-4*x^2+x'),
('angular_integral','','-4/5+8/4-5/3+1/2','1/30','1/15'),
('normal_factor','','5*(1/30)','1/6','1/5'),
('flux_radial','a b r','(a+b*r^5)*(-4*a)-a*(-4*a+b*r^5)','-5*a*b*r^5',None),
('green_product','f g df dg ddf ddg p dp','df*p*dg+f*dp*dg+f*p*ddg-dg*p*df-g*dp*df-g*p*ddf','f*(dp*dg+p*ddg)-g*(dp*df+p*ddf)',None),
('bound_square','x y v','v^2*y^2-2*v*x*y+x^2','(v*y-x)^2',None),
('dual_units','k i e','16*(k+6*(i+e))','16*k+96*i+96*e','16*k+16*i+16*e'),
('enclosure_center','k i b','16*(k+6*i)+48*b+48*b','16*(k+6*(i+b))',None),
('axis_B','','0-0/(-1)','0',None),
('axis_E','','-1/8-(1/4)^2/(-1/2)','0','1/8'),
('axis_K','','5/8-(1/4)^2/(-3/2)','2/3','5/8'),
('axis_axion','','-1/2-0/(-1/2)','-1/2','1/2'),
('axis_gravity_minor','','(-1)*(-1/90)-(-1/15)*(-1/6)','0',None),
('axis_K_minor','','(-3/2)*(5/8)-(1/4)^2','-1','1'),
('axis_axion_minor','','(-1/2)*(-1/2)','1/4',None),
('axis_E_minor','','(-1/2)*(-1/8)-(1/4)^2','0',None),
('two_mass','x y','(3*y^2-1)*x*(x^2-3)-(3*x^2-1)*y*(y^2-3)','(x-y)*(3*x^2*y^2-x^2+8*x*y-y^2+3)','(x-y)*(3*x^2*y^2-x^2+7*x*y-y^2+3)'),
('two_angle','x y','3*x^2*y^2-x^2+8*x*y-y^2+3+(x-y)^2','3*(1+x*y)^2','3*(1-x*y)^2'),
('two_p','x y','3*(3*x^2-1)*(3*y^2-1)+(1+x*y)*(8*(x-y)^2-(3*x^2*y^2-x^2+8*x*y-y^2+3))','-3*x*y*(x^2-3)*(y^2-3)',None),
('two_com','x y','x*((x+y)-(x-y))+y*(-(x+y)-(x-y))','0',None),
('two_shift','x z','x^2-2*z*x+z^2','(x-z)^2',None),
('two_displacement','x y','(x+y)^2-(x-y)^2','4*x*y',None),
('cubic_subresultant','a b c d u','9*a*(a*u^3+b*u^2+c*u+d)-(3*a*u+b)*(3*a*u^2+2*b*u+c)','-2*(b^2-3*a*c)*u+(9*a*d-b*c)','2*(b^2-3*a*c)*u+(9*a*d-b*c)'),
('cubic_derivative','a b c d','3*a*(9*a*d-b*c)^2+4*b*(9*a*d-b*c)*(b^2-3*a*c)+4*c*(b^2-3*a*c)^2','-9*a*(18*a*b*c*d-4*b^3*d+b^2*c^2-4*a*c^3-27*a^2*d^2)',None),
('cubic_second','a b c u','(3*a*u+b)^2-3*a*(3*a*u^2+2*b*u+c)','b^2-3*a*c',None),
('cubic_expansion','a b c d r h','a*(r+h)^3+b*(r+h)^2+c*(r+h)+d','(a*r^3+b*r^2+c*r+d)+h*(3*a*r^2+2*b*r+c)+h^2*(3*a*r+b)+a*h^3',None),
('cubic_factor','a u r v','a*(u-r)^2*(u-v)','a*u^3-a*(2*r+v)*u^2+a*(r^2+2*r*v)*u-a*r^2*v',None)
]:
    if not args:lhs='('+lhs+' : ℚ)'
    identity(name,args,lhs,rhs,mut)
identity('dipole_norm','','(2*(1-1/3) : ℚ)','4/3')
identity('quad_norm','','(6*(2/3-2/5) : ℚ)','8/5')
identity('rotation_dipole_flux','','(3*2*(4/3) : ℚ)','8')
identity('rotation_quad_flux','','(5*6*(4/15) : ℚ)','8')
identity('axis_first','s a','a^2/2+(4/3-a-2*a^2/3)*s+(2+a)*s^2+4*(a^2/6-1/3)*s','a^2/2-a*s+(2+a)*s^2','a^2/2+a*s+(2+a)*s^2')
identity('axis_second','s a','a/2+(2/3+a-4*a^2/3)*s+(1+2*a)*s^2+4*(a^2/3-1/6)*s','a/2+a*s+(1+2*a)*s^2','a/2-a*s+(1+2*a)*s^2')
identity('axis_spin','s c f','f-(f-2*s*c)-2*(s*c)','0','2*s*c')
identity('axis_mixed','s b n','-2*(s-b)+(n+2)*(s-b)','n*(s-b)','(n+1)*(s-b)')
identity('gauge_t','t s c','-c*((t-s)-(t+s))/4','c*s/2','-c*s/2')
identity('gauge_s','t s c','-c*((t-s)+(t+s))/4','-c*t/2','c*t/2')
identity('rotation_raw','b e l','3*b/2-((3/2*e-l)+(3*e-l))-(3/2*e-l)','3*b/2-6*e+3*l','3*b/2-6*e-3*l')
identity('rot_tidal_lower','n','3/2+(2*n-5/2)-(1/2-n)','3/2*(2*n-1)','3/2*(2*n+1)')
identity('rot_angular','c','-(1-c^2)/16-(1+3*c^2)/24','-5/48-c^2/16','-5/48+c^2/16')
identity('rot_torque','d q','3*2*(4/3)*d/4-5*6*(4/15)*q/8','2*d-q','2*d+q')
identity('antisymmetric_flux','x y','-(x-y)','y-x')
identity('charge_poles','a b c d t','(a*t+b)*(c*t+d)','a*c*t^2+(a*d+b*c)*t+b*d')
identity('gauge_axis_cover','x','x^2-(x-1)*(x+1)','1')
identity('EL_gauge','x y u v','2*x*u+2*y*v+x*v+y*u','x*u+y*v+(x+y)*(u+v)')
identity('EL_positive','x y','2*x^2+2*y^2+2*x*y','x^2+y^2+(x+y)^2')
identity('odd_divergence','u f g h','(2*u-8*u^3+6*u^5)*g+(u^2-2*u^4+u^6)*h-(25/4)*u^2*(1-u^2)*f','u*(1-u^2)*((2-6*u^2)*g+u*(1-u^2)*h-(25/4)*u*f)')
identity('residual_split','x y z','(x+y)*z-x*z','y*z')
identity('angle_coordinate','u v','(u-v)^2+4*u*v','(u+v)^2')
ok.append("""theorem energy_bound (e b : ℚ) (_he : 0 ≤ e) (h : e^2 ≤ e*b) (hb : 0 ≤ b) : e ≤ b := by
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
""")
body='\n'.join(ok)
names=re.findall('^theorem (\\w+)',body,re.M)
mut='\n'.join(bad)
Path('Audit.lean').write_text(header+body+'\nend DoubleBubble\n'+''.join('#print axioms DoubleBubble.'+n+'\n' for n in names))
Path('Break.lean').write_text(header+mut+'\nend DoubleBubble\n')
print('theorems',len(names),'mutations',len(bad))
