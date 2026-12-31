import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Pow

noncomputable section
namespace Star
set_option maxHeartbeats 1500000

/- m-weight operators after extraction of d^(m/2), d = x² - 1.
   In this convention the raising map is differentiation. -/
def d (x : ℝ) := x^2-1
def low (x m f g : ℝ) := d x*g+2*m*x*f
def lowD (x m f g k : ℝ) := d x*k+2*(m+1)*x*g+2*m*f
def leg (x m l f g k : ℝ) := d x*k + 2*(m+1)*x*g + (m*(m+1)-l*(l+1))*f

theorem cap_coordinate (r b s : ℝ) (hne : b-s ≠ 0) :
    d ((2*r-s-b)/(b-s)) = 4*(r-s)*(r-b)/(b-s)^2 := by
  unfold d; field_simp; ring

theorem cap_origin (s b : ℝ) (h : s < b) : (2*b-s-b)/(b-s) = 1 := by
  have : b-s ≠ 0 := ne_of_gt (sub_pos.mpr h)
  field_simp; ring

theorem exterior (x : ℝ) (hx : 1 < x) : 0 < d x := by unfold d; nlinarith
theorem norm_shift (x m f g : ℝ) :
    (d x*g + m*x*f) - m*x*f = d x*g := by ring

theorem derivLow (x m : ℝ) (f g : ℝ → ℝ) (k : ℝ)
    (hf : HasDerivAt f (g x) x) (hg : HasDerivAt g k x) :
    HasDerivAt (fun t => low t m (f t) (g t)) (lowD x m (f x) (g x) k) x := by
  have hi : HasDerivAt (fun t : ℝ => t) 1 x := hasDerivAt_id x
  have hd : HasDerivAt d (2*x) x := by
    unfold d
    convert (hi.pow 2).sub_const (1:ℝ) using 1; norm_num
  convert (hd.mul hg).add ((hi.const_mul (2*m)).mul hf) using 1
  · rfl
  · unfold lowD; ring

theorem comm_pm (x m f g k : ℝ) :
    lowD x m f g k - low x (m+1) g k = 2*m*f := by unfold lowD low; ring
theorem comm_zero_plus (m g : ℝ) : (m+1)*g - m*g = g := by ring
theorem comm_zero_minus (m a : ℝ) : (m-1)*a - m*a = -a := by ring
theorem casimir (x m l f g k : ℝ) :
    lowD x m f g k + (m^2-m)*f = leg x m l f g k + l*(l+1)*f := by
  unfold lowD leg; ring

theorem raise_equation (x m l g k j : ℝ) :
    d x*j + 2*x*k + 2*(m+1)*(g+x*k) + (m*(m+1)-l*(l+1))*g =
    leg x (m+1) l g k j := by unfold leg; ring

theorem return_factor (x m l f g k : ℝ) (h : leg x m l f g k = 0) :
    low x (m+1) g k = (l-m)*(l+m+1)*f := by
  unfold leg at h; unfold low; linear_combination h
theorem interior_link (l m : ℝ) (h : -l ≤ m) (k : m < l) :
    0 < (l-m)*(l+m+1) := mul_pos (sub_pos.mpr k) (by linarith)
theorem top_weight (x l f : ℝ) : leg x l l f 0 0 = 0 := by unfold leg; ring
theorem multiplicity (l : ℕ) : (l+1)+l = 2*l+1 := by omega
theorem first_charge (x : ℝ) : d x * 3 = 3*x^2-3 := by unfold d; ring
theorem quadrupole_seed (x : ℝ) : leg x 0 2 ((3*x^2-1)/2) (3*x) 3 = 0 := by
  unfold leg d; ring

def up (x l f g : ℝ) := d x*g+(l+1)*x*f
def down (x l f g : ℝ) := -d x*g+l*x*f
def scaled (x m l f g k : ℝ) := d x*(d x*k+2*x*g-l*(l+1)*f)-m^2*f

theorem raise_lower (x m l f g k : ℝ) :
    down x (l+1) (up x l f g) (d x*k+2*x*g+(l+1)*(f+x*g)) =
    -scaled x m l f g k + ((l+1)^2-m^2)*f := by unfold down up scaled d; ring
theorem lower_raise (x m l f g k : ℝ) :
    up x (l-1) (down x l f g) (-d x*k-2*x*g+l*(f+x*g)) =
    -scaled x m l f g k + (l^2-m^2)*f := by unfold down up scaled d; ring
theorem seed (x m f g : ℝ) (h : d x*g = m*x*f) :
    down x m f g = 0 := by unfold down; linarith

/- The two diagonal entries in the monomial recursion. -/
theorem resonance_factor (n m l : ℝ) :
    n*(n-1)+2*(m+1)*n+m*(m+1)-l*(l+1) = (n+m-l)*(n+m+l+1) := by ring
theorem no_pivot (n m l : ℝ) (hn : 0 ≤ n) (hm : 0 ≤ m) (hl : 0 ≤ l)
    (hne : n+m ≠ l) : (n+m-l)*(n+m+l+1) ≠ 0 :=
  mul_ne_zero (sub_ne_zero.mpr hne) (by positivity)
theorem scalar_parity (a b l n : ℕ) (h : (a+b+l)%2 = 0) (k : (n+1)%2 = (a+b)%2) :
    n ≠ l := by omega
theorem normal_parity (a b l n : ℕ) (h : (a+b+l)%2 = 0) (k : n%2 = (a+b)%2) :
    n+1 ≠ l := by omega
theorem step_parity (n : ℕ) : (n+2)%2 = n%2 := by omega
theorem triangular_step (p a b k : ℝ) (hp : p ≠ 0) :
    p*((a+k*b)/p) - k*b = a := by field_simp; ring

/- Odd indicial roots and the complete first source column through the l=2 obstruction. -/
theorem indicial_v (l k : ℝ) :
    l*(l+1)-(l-k)*(l-k+1) = k*(2*l+1-k) := by ring
theorem indicial_w (l k : ℝ) :
    l*(l+1)-(l+1-k)*(l-k) = k*(2*l+1-k) := by ring
theorem simple_log (l : ℝ) : -(2*(-l-1)+1) = 2*l+1 := by ring
theorem invertible_step (l k : ℝ) (h : 0 < k) (u : k < 2*l+1) :
    0 < k*(2*l+1-k) := mul_pos h (sub_pos.mpr u)

structure Col where
  w : ℝ
  v : ℝ
  z : ℝ
  q : ℝ
def lag (s b a t : ℝ) (u y : Col) : Col :=
  let n := t+1
  let p := 3*b*s/4
  let j := b*s*(3+(n+1)-(n+1)*n)
  let k := -b*s*(t+1)^2
  ⟨((b+s)*n*(n-1)-b*n-2*s)*u.w+4*u.v+j*y.w,
   6*p*u.w+(s*t*(t+1)+b*t^2)*u.v+4*a*p*(t*u.q-s*(t+1)*y.q)+k*y.v,
   ((b+s)*n*(n-1)-s*n-2*b)*u.z+4*p*u.q+j*y.z,
   6*u.z+(b*t*(t+1)+s*t^2)*u.q+4*a/3*(t*u.v-b*(t+1)*y.v)+k*y.q⟩
def atStep (f : ℝ) (u v : Col) : Prop :=
  u.w+f*v.w=0 ∧ u.v+f*v.v=0 ∧ u.z+f*v.z=0 ∧ u.q+f*v.q=0
def c0 : Col := ⟨1,0,0,0⟩
def c1 (s b : ℝ) : Col := ⟨-(3*b+4*s)/4,-9*b*s/8,0,0⟩
def c2 (s b a : ℝ) : Col := ⟨3*b*s/4,3*b*s*(2*b+3*s)/8,0,b*a*s/4⟩
def c3 (s b a : ℝ) : Col := ⟨0,-3*b^2*s^2/4,-b^2*a*s^2/8,-b^2*a*s/4⟩
def c4 (s b a : ℝ) : Col := ⟨0,3*b^3*s^2*(1-a^2)/16,b^3*a*s^2/8,0⟩
def ww (s b a : ℝ) := -3*b^3*s^2*(1-a^2)/20

theorem step_one (s b a : ℝ) : atStep 4 (lag s b a 2 c0 ⟨0,0,0,0⟩) (c1 s b) := by
  unfold atStep lag c0 c1; dsimp; refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem step_two (s b a : ℝ) : atStep 6 (lag s b a 1 (c1 s b) c0) (c2 s b a) := by
  unfold atStep lag c0 c1 c2; dsimp; refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem step_three (s b a : ℝ) : atStep 6 (lag s b a 0 (c2 s b a) (c1 s b)) (c3 s b a) := by
  unfold atStep lag c1 c2 c3; dsimp; refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem step_four (s b a : ℝ) : atStep 4 (lag s b a (-1) (c3 s b a) (c2 s b a)) (c4 s b a) := by
  unfold atStep lag c2 c3 c4; dsimp; refine ⟨?_,?_,?_,?_⟩ <;> ring
theorem obstruction (s b a : ℝ) :
    (lag s b a (-2) (c4 s b a) (c3 s b a)).w+5*ww s b a=0 := by
  unfold lag c4 c3 ww; dsimp; ring
theorem exact_roots (s b a : ℝ) (hs : 0 < s) (hb : 0 < b) :
    ww s b a = 0 ↔ a = 1 ∨ a = -1 := by
  have hn : 3*b^3*s^2 ≠ 0 := by positivity
  unfold ww
  constructor
  · intro h
    have e : 3*b^3*s^2*((a-1)*(a+1))=0 := by linear_combination 20*h
    rcases mul_eq_zero.mp ((mul_eq_zero.mp e).resolve_left hn) with u|u
    · left; linarith
    · right; linarith
  · rintro (ha|ha) <;> rw [ha] <;> ring
theorem em_negative (s b : ℝ) (hs : 0 < s) (hb : 0 < b) : ww s b 0 < 0 := by
  have e : ww s b 0 = -(3*b^3*s^2/20) := by unfold ww; ring
  rw [e]; exact neg_neg_of_pos (by positivity)
theorem both_signs (a q : ℝ) (h : a = 1 ∨ a = -1) : (1-a^2)*q=0 := by
  rcases h with h|h <;> rw [h] <;> ring

/- Real finite parts from the integrated Euler pairing. -/
def runK (s b : ℝ) := s^3*(b-s)^2*(b+4*s)*(3*b+2*s)/240
def pole (s b : ℝ) := s^3*(s-b)^3*(b+2*s)^2/240
def ingoing (s b : ℝ) := s^3*(s-b)^2*(37*b^2+154*b*s+28*s^2)/720
def prim (r s b : ℝ) :=
  34*r^7/105+r^6*(-22*b/45+7*s/45)+r^5*(b^2/12-79*b*s/300-7*s^2/25)
  +r^4*(23*b^3/240+7*b^2*s/120+23*b*s^2/80-2*s^3/15)
  +r^3*(-b^4/120+3*b^3*s/40+11*b^2*s^2/90+37*b*s^3/180+s^4/90)
  +r^2*(-b^5/120-b^4*s/24-7*b^3*s^2/60+b^2*s^3/60-b*s^4/120-s^5/20)
  +r*(b^5*s/240-b^4*s^2/48-7*b^3*s^3/80+11*b^2*s^4/80+b*s^5/20-s^6/12)
def capFP (s b : ℝ) :=
  (-65*b^7-301*b^6*s-196*b^5*s^2+140*b^4*s^3+3745*b^3*s^4-315*b^2*s^5-2520*b*s^6+420*s^7)/50400
def holeFP (s b : ℝ) :=
  -s^2*(105*b^5+490*b^4*s-1960*b^3*s^2-2030*b^2*s^3+2051*b*s^4+436*s^5)/50400
def quartic (s b : ℝ) := 65*b^4+496*b^3*s+1384*b^2*s^2+2099*b*s^3+856*s^4

theorem cap_integral (s b : ℝ) (hne : b-s ≠ 0) :
    (prim b s b-pole s b/(b-s))/2 = capFP s b := by
  unfold prim pole capFP; field_simp; ring
theorem horizon_integral (s b : ℝ) :
    (prim s s b+ingoing s b)/2 = holeFP s b := by unfold prim ingoing holeFP; ring
theorem wronskian (s b : ℝ) :
    2*(s-b)*runK s b = s^3*(s-b)^3*(b+4*s)*(3*b+2*s)/120 := by unfold runK; ring
theorem run_pos (s b : ℝ) (hs : 0 < s) (hb : s < b) : 0 < runK s b := by
  have : 0 < b := hs.trans hb
  have : 0 < b-s := sub_pos.mpr hb
  unfold runK; positivity
theorem fp_difference (s b : ℝ) :
    capFP s b-holeFP s b = -(b-s)^3*quartic s b/50400 := by
  unfold capFP holeFP quartic; ring
theorem quartic_positive (s b : ℝ) (hs : 0 ≤ s) (hb : 0 < b) : 0 < quartic s b := by
  unfold quartic; positivity
theorem fp_sign (s b : ℝ) (hs : 0 ≤ s) (hb : s < b) : capFP s b < holeFP s b := by
  have h := mul_pos (pow_pos (sub_pos.mpr hb) 3) (quartic_positive s b hs (hs.trans_lt hb))
  linarith [fp_difference s b]
theorem shared_shift (s b t q : ℝ) :
    (capFP s b+runK s b*t+q)-(holeFP s b+runK s b*t+q) = capFP s b-holeFP s b := by ring
theorem frequency_sign (s b w : ℝ) (hs : 0 ≤ s) (hb : s < b) (hw : w ≠ 0) :
    w^2*(capFP s b-holeFP s b) < 0 :=
  mul_neg_of_pos_of_neg (sq_pos_of_ne_zero hw) (sub_neg.mpr (fp_sign s b hs hb))
theorem degenerate (s : ℝ) : capFP s s = holeFP s s ∧ runK s s = 0 := by
  unfold capFP holeFP runK; constructor <;> ring
theorem bubble_finite (b : ℝ) (hb : b ≠ 0) :
    capFP 0 b/(2*(b/4)^7) = -3328/315 := by unfold capFP; field_simp; ring
theorem bubble_log (b : ℝ) : runK 0 b = 0 := by unfold runK; ring
theorem schwarz_log (M : ℝ) : runK (2*M) 0 = 2*M^7*(32/15) := by unfold runK; ring
theorem schwarz_finite (M : ℝ) : holeFP (2*M) 0 = 2*M^7*(-872/1575) := by unfold holeFP; ring
theorem schwarz_lag (M : ℝ) : (2*M)^6/30 = 2*M^6*(16/15) := by ring
theorem heating (M : ℝ) : (2*M)^6/30 = 6*M^6*(16/45) := by ring
theorem flux_square (s b t : ℝ) (h : t^2*s^3=s-b) :
    (t*runK s b)^2 = s^3*(s-b)^5*(b+4*s)^2*(3*b+2*s)^2/240^2 := by
  unfold runK
  linear_combination (s^3*(s-b)^4*(b+4*s)^2*(3*b+2*s)^2/240^2)*h
theorem time_odd_zero (a : ℝ) (h : a = -a) : a = 0 := by linarith

/- Dipole constraints. q denotes sqrt(sb), p denotes sqrt(3)*q/2. -/
def C (r s b : ℝ) := r^2/2 + 3*s*b/4
def A (r b : ℝ) := r^3*(r-b)
theorem cpos (r s b : ℝ) (hs : 0 < s) (hb : 0 < b) : 0 < C r s b := by
  unfold C; positivity
theorem apos (r b : ℝ) (hb : 0 < b) (h : b < r) : 0 < A r b := by
  have : 0 < r := hb.trans h
  have : 0 < r-b := sub_pos.mpr h
  unfold A; positivity
theorem cancellation (p v w a j : ℝ) (hp : p ≠ 0) (h : w=4*p*a) (hm : v=2*a+j) :
    -v+w/(2*p)+j=0 := by rw [h,hm]; field_simp; ring
theorem corotating (r s b p u v : ℝ) (h : p^2 = 3*s*b/4)
    (e : p*u = (r^2/2+p^2)*v) : p*u = C r s b*v := by unfold C; rw [← h,e]
theorem energy (r s b u v w z : ℝ) (_hc : C r s b ≠ 0)
    (hv : v = C r s b*w) (hz : z = 4*r*u/(r-s)) :
    v*(A r b*w)+u*z = A r b*v^2/C r s b + 4*r*u^2/(r-s) := by
  rw [hv,hz]; field_simp
theorem strict_energy (r s b u v : ℝ) (hs : 0 < s) (hb : s < b) (hr : b < r)
    (hu : u ≠ 0) : 0 < A r b*v^2/C r s b + 4*r*u^2/(r-s) := by
  have h₁ := cpos r s b hs (hs.trans hb)
  have h₂ := apos r b (hs.trans hb) hr
  have h₃ : 0 < r-s := sub_pos.mpr (hb.trans hr)
  have h₄ : 0 < r := (hs.trans hb).trans hr
  positivity
theorem zero_sandwich (v : ℝ) (lo : 0 ≤ v) (hi : v ≤ 0) : v=0 := le_antisymm hi lo
theorem spin_signed (p q a J O : ℝ) (hp : p ≠ 0) (hpq : 4*p^2=3*q^2)
    (h : 3*J/p=2*a*q*p*O) : J=a*q^3*O/2 := by
  field_simp at h
  linear_combination h/3 + a*q*O*hpq/6
theorem twistless (a q : ℝ) : a*q^3*0/2=0 := by ring
theorem cs_off (q O : ℝ) : (0:ℝ)*q^3*O/2=0 := by ring
theorem reversal (a q O : ℝ) : (-a)*q^3*O/2 = -(a*q^3*O/2) := by ring
theorem spin_square (a q s b O : ℝ) (h : q^2=s*b) :
    (a*q^3*O/2)^2=a^2*(s*b)^3*O^2/4 := by rw [← h]; ring
theorem acmc (c : ℝ) : c^2-(1-c^2)/2 = (3*c^2-1)/2 := by ring
theorem quad_ratio (s b a : ℝ) (hs : s ≠ 0) (hd : b-s ≠ 0) (ha : a ≠ 0) :
    (a*((b+2*s)/4))*((b+2*s)/4)/(a*s^3/(4*(b-s))) = (b-s)*(b+2*s)^2/(4*s^3) := by
  field_simp
theorem prolate (s b : ℝ) (hs : 0 < s) (hb : s < b) :
    0 < (b-s)*(b+2*s)^2/(4*s^3) := by
  have : 0 < b := hs.trans hb
  have : 0 < b-s := sub_pos.mpr hb
  positivity
theorem kerr_value (J M : ℝ) (hj : J ≠ 0) (hm : M ≠ 0) :
    (-J^2/M)*M/J^2 = -1 := by field_simp
theorem excess (a J M : ℝ) (hm : 0 < M) (hj : J ≠ 0) :
    0 < a^2*M - (-J^2/M) := by
  rw [neg_div,sub_neg_eq_add]; positivity
theorem ratio_growth (u v : ℝ) (h : 1 < u) (k : u < v) :
    (u-1)*(u+2)^2/4 < (v-1)*(v+2)^2/4 := by
  have hu : 0 < u := by linarith
  have hv : 0 < v := hu.trans k
  have z := mul_pos (sub_pos.mpr k) (show 0 < v^2+u*v+u^2+3*(u+v) by positivity)
  linarith
end Star
