import Mathlib
open Filter Set Topology
namespace RN
set_option maxHeartbeats 800000
theorem horizon_product (d : ℝ) : (1+d)*(1-d)=1-d^2 := by ring
theorem temperature_gap (d : ℝ) (hd : d ≠ 0) :
    (1+d)^2/d - (1-d)^2/d = 4 := by field_simp; ring
theorem dipole_root (q : ℝ) : (0:ℝ)*(0-6)=4*q*(1*2-2) := by ring
theorem root_pair (q L s : ℝ) (h : s^2=9+4*q*(L-2)) :
    (3+s)*(3-s) = -4*q*(L-2) := by linarith
theorem indicial (k : ℝ) : k*(k-1)-2*k-4=(k+1)*(k-4) := by ring
theorem apparent_first (b L q : ℝ) (h : b*(b-6)=4*q*(L-2)) :
    b*(b-6)+4*q*(2-L)=0 := by linarith
theorem apparent_last (b L q a c : ℝ) (h : b*(b-6)=4*q*(L-2))
    (hc : 4*q*c=b*a) (hq : q ≠ 0) : (b-6)*c+(2-L)*a=0 := by
  apply mul_left_cancel₀ hq
  linear_combination (b-6)/4*hc + a/4*h
theorem angular_shift (l : ℝ) : l*(l+1)=(l+1/2)^2-1/4 := by ring
theorem split_weights (l : ℝ) : l*(l+1)+4-(4+2*l)=(l-1)*l ∧
    l*(l+1)+4-(2-2*l)=(l+1)*(l+2) := by constructor <;> ring
theorem monodromy (a u v : ℝ) :
    (1+a)*(u-v) - a*(u+v) = u-v-2*a*v := by ring
theorem trace_subtract (e f a tr : ℝ) (h : tr=e^2+f^2-(e^2-1)*(f^2-1)*a) :
    (e^2-1)*((f^2-1)*a-1)=1+f^2-tr := by linear_combination h
def current (x z a r c : ℝ) :=
  z^2*(1+a)+z^2*x^2*r*a+2*x*z^2*c-x^2*r*(1+a)-a-2*x*c
def numer (x a r c : ℝ) := r*(1+a)+x^2*a+2*x*c
theorem current_identity (x z a r c : ℝ) :
    (z^2-1)*numer x a r c - (x^2-1)*(r+(1-r)*(z^2-1)*a) =
    current x z a r c - z^2*(1-r) := by unfold numer current; ring
theorem factorization (x z a r c : ℝ) (hx : x^2-1≠0) (hz : z^2-1≠0)
    (h : current x z a r c=z^2*(1-r)) :
    numer x a r c/(x^2-1)-1/(z^2-1)=(1-r)*(a-1/(z^2-1)) := by
  have e := current_identity x z a r c
  rw [h] at e
  field_simp
  linear_combination e
theorem reduced_integrand (w a n : ℝ) (hw : w ≠ 0) :
    4*w^2*(a/(4*w^2)-n)=a-4*w^2*n := by field_simp
theorem parity_weight (l r : ℝ) :
    2*((2*l+1)/(8*r^2))=(2*l+1)/(4*r^2) := by ring
theorem barrier_square (m w t : ℝ) (h : m*t ≤ 4*w) (hp : 0 ≤ m*t) :
    m^2*t^2 ≤ 16*w^2 := by nlinarith [sq_le_sq' (show -(4*w) ≤ m*t by linarith) h]
theorem determinant_bound (a b c d t : ℝ)
    (h : a*d-b*c=t) : |t| ≤ |a| * |d| + |b| * |c| := by
  rw [← h, ← abs_mul, ← abs_mul]; exact abs_sub _ _
theorem jump_cost (a b c : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) :
    b/a*(c/b)=c/a := by field_simp
theorem geometric_budget (b r : ℝ) (hr : 0 ≤ r) (hs : r < 1) :
    HasSum (fun n : ℕ => b*r^n) (b/(1-r)) := by
  rw [div_eq_mul_inv]
  exact (hasSum_geometric_of_lt_one hr hs).mul_left b
theorem residual_division (f p d e : ℝ) (hd : 0 < d) (h : |p*d-f*d| ≤ e) :
    |p-f| ≤ e/d := by
  rw [le_div_iff₀ hd, ← abs_of_pos hd, ← abs_mul, sub_mul]; exact h
theorem norm_error (a b e : ℝ) (h : |a-b| ≤ e) :
    |a^2-b^2| ≤ e*(2*|b|+e) := by
  rw [sq_sub_sq, abs_mul, mul_comm]
  have k : |a+b| ≤ 2*|b|+e := by
    have := abs_add_le (a-b) (b+b)
    rw [show a-b+(b+b)=a+b by ring] at this
    linarith [abs_add_le b b]
  exact mul_le_mul h k (abs_nonneg _) ((abs_nonneg _).trans h)
theorem cheb_even (n : ℝ) (h : 1-n^2≠0) :
    (1-n^2)*(2/(1-n^2))=2 := by field_simp
theorem poly_identity (d k w i h : ℝ) :
    h*k*(1-d)-w*i*(1-d)+4*w^3*d = (h*k-w*i)*(1-d)+4*w^3*d := by ring
theorem strict_pos (f p e : ℝ) (h : |f-p|≤e) (g : e<p) : 0<f := by
  linarith [(abs_le.mp h).1]
theorem strict_neg (f p e : ℝ) (h : |f-p|≤e) (g : p+e<0) : f<0 := by
  linarith [(abs_le.mp h).2]
theorem rise {f : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b) (h : ContinuousOn f (Icc a b))
    (ha : f a<0) (hb : 0<f b) : ∃ c ∈ Ioo a b, f c=0 := by
  obtain ⟨c,⟨u,v⟩,e⟩ := intermediate_value_Icc hab h (show (0:ℝ) ∈ Icc (f a) (f b) from ⟨ha.le,hb.le⟩)
  refine ⟨c,⟨u.lt_of_ne ?_,v.lt_of_ne ?_⟩,e⟩
  · intro eq; rw [eq,e] at ha; exact lt_irrefl _ ha
  · intro eq; rw [← eq,e] at hb; exact lt_irrefl _ hb
theorem fall {f : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b) (h : ContinuousOn f (Icc a b))
    (ha : 0<f a) (hb : f b<0) : ∃ c ∈ Ioo a b, f c=0 := by
  obtain ⟨c,m,e⟩ := rise hab h.neg (by simpa) (by simpa)
  exact ⟨c,m,by simpa using e⟩
theorem two_crossings {f : ℝ → ℝ} (h : ContinuousOn f (Icc (93/100) (992/1000)))
    (ha : f (93/100)<0) (hb : 0<f (96/100)) (hc : f (992/1000)<0) :
    ∃ a b, a<b ∧ f a=0 ∧ f b=0 := by
  obtain ⟨a,u,e⟩ := rise (by norm_num) (h.mono (Icc_subset_Icc le_rfl (by norm_num))) ha hb
  obtain ⟨b,v,g⟩ := fall (by norm_num) (h.mono (Icc_subset_Icc (by norm_num) le_rfl)) hb hc
  exact ⟨a,b,u.2.trans v.1,e,g⟩
theorem dipole_static (r : ℝ) : (r-1)^2*(r+2)=r^3-3*r+2 := by ring
theorem quad_static (r : ℝ) : (r^2-1)*(2*r^2+r+2)=2*r^4+r^3-r-2 := by ring
theorem dipole_ode (r : ℝ) : (2*r^3-2)*2*(r-1)+(r-1)^2*(2*r^3+4)=
    (2*r^2+4)*(r-1)^2*(r+2) := by ring
theorem quad_ode (r : ℝ) :
    4*(r-1)*(3*r^4+r^3+1)+2*(r-1)^2*(6*r^4+r^3-2)=
    (6*r^2-8*r+4)*(r^2-1)*(2*r^2+r+2) := by ring
theorem dipole_prob (s : ℝ) :
    4*9*s^4*(1+s^2)*(4+s^2)/(9*9)=4/9*s^4*(1+s^2)*(4+s^2) := by ring
theorem quad_prob (s : ℝ) :
    4*25*s^6*(1+s^2)/225=4/9*s^6*(1+s^2) := by ring
theorem spectrum (s : ℝ) :
    3*s^5*(1+s^2)*(4+s^2)+5*s^7*(1+s^2)=12*s^5+20*s^7+8*s^9 := by ring
theorem fifth_moment : (120:ℚ)/(64*945)=1/504 := by norm_num
theorem seventh_moment : (5040:ℚ)/(256*9450)=1/480 := by norm_num
theorem ninth_moment : (362880:ℚ)/(1024*93555)=1/264 := by norm_num
theorem dipole_moment : ((12:ℚ)/504+15/480+3/264)/9=491/66528 := by norm_num
theorem quad_moment : ((5:ℚ)/480+5/264)/9=31/9504 := by norm_num
theorem exact_moment : ((12:ℚ)/504+20/480+8/264)/9=59/5544 := by norm_num
theorem coefficient_negative : -(59:ℝ)/(5544*Real.pi^2)<0 := by
  exact div_neg_of_neg_of_pos (by norm_num) (by positivity)
theorem extremal_power (d q : ℝ) (h : d^2=1-q^2) : d^10=(1-q^2)^5 := by rw [← h];ring
theorem scaled_limit (f g : ℝ → ℝ) (a : ℝ) (hf : Tendsto f (𝓝[>] 0) (𝓝 0))
    (hg : Tendsto g (𝓝[>] 0) (𝓝 a)) :
    Tendsto (fun d => f d - g d) (𝓝[>] 0) (𝓝 (-a)) := by simpa using hf.sub hg
end RN
#print axioms RN.horizon_product
#print axioms RN.temperature_gap
#print axioms RN.dipole_root
#print axioms RN.root_pair
#print axioms RN.indicial
#print axioms RN.apparent_first
#print axioms RN.apparent_last
#print axioms RN.angular_shift
#print axioms RN.split_weights
#print axioms RN.monodromy
#print axioms RN.trace_subtract
#print axioms RN.current_identity
#print axioms RN.factorization
#print axioms RN.reduced_integrand
#print axioms RN.parity_weight
#print axioms RN.barrier_square
#print axioms RN.determinant_bound
#print axioms RN.jump_cost
#print axioms RN.geometric_budget
#print axioms RN.residual_division
#print axioms RN.norm_error
#print axioms RN.cheb_even
#print axioms RN.poly_identity
#print axioms RN.strict_pos
#print axioms RN.strict_neg
#print axioms RN.rise
#print axioms RN.fall
#print axioms RN.two_crossings
#print axioms RN.dipole_static
#print axioms RN.quad_static
#print axioms RN.dipole_ode
#print axioms RN.quad_ode
#print axioms RN.dipole_prob
#print axioms RN.quad_prob
#print axioms RN.spectrum
#print axioms RN.fifth_moment
#print axioms RN.seventh_moment
#print axioms RN.ninth_moment
#print axioms RN.dipole_moment
#print axioms RN.quad_moment
#print axioms RN.exact_moment
#print axioms RN.coefficient_negative
#print axioms RN.extremal_power
#print axioms RN.scaled_limit
