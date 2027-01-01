import Mathlib
open Finset
noncomputable section
namespace Bubble
set_option maxHeartbeats 1500000

-- t = 1/r. A,V,B are the three mixed entries divided by t^4.
def A (t : ℝ) := -11715*t^4+37031*t^3-42163*t^2+18848*t-1084
def V (t : ℝ) := -3195*t^4+11397*t^3-15625*t^2+9424*t-1084
def B (t : ℝ) := 7455*t^4-24214*t^3+28894*t^2-14136*t+1084
def Ap (t : ℝ) := -46860*t^3+111093*t^2-84326*t+18848
def Vp (t : ℝ) := -12780*t^3+34191*t^2-31250*t+9424
def Bp (t : ℝ) := 29820*t^3-72642*t^2+57788*t-14136
theorem trial_basis (t : ℝ) :
    V t = 1000+(2-3*t)^2*(-521+793*t-355*t^2) := by unfold V; ring

theorem trace_free (t : ℝ) : A t + V t + 2*B t = 0 := by unfold A V B; ring
theorem polar_regular : A 1 = V 1 := by norm_num [A,V]
theorem da (t : ℝ) : HasDerivAt A (Ap t) t := by
  unfold A Ap
  convert ((((((hasDerivAt_id' t).pow 4).const_mul (-11715)).add
    (((hasDerivAt_id' t).pow 3).const_mul 37031)).sub
    (((hasDerivAt_id' t).pow 2).const_mul 42163)).add
    ((hasDerivAt_id' t).const_mul 18848)).sub_const 1084 using 1
  norm_num; ring

theorem dv (t : ℝ) : HasDerivAt V (Vp t) t := by
  unfold V Vp
  convert ((((((hasDerivAt_id' t).pow 4).const_mul (-3195)).add
    (((hasDerivAt_id' t).pow 3).const_mul 11397)).sub
    (((hasDerivAt_id' t).pow 2).const_mul 15625)).add
    ((hasDerivAt_id' t).const_mul 9424)).sub_const 1084 using 1
  norm_num; ring

theorem db (t : ℝ) : HasDerivAt B (Bp t) t := by
  unfold B Bp
  convert ((((((hasDerivAt_id' t).pow 4).const_mul 7455).sub
    (((hasDerivAt_id' t).pow 3).const_mul 24214)).add
    (((hasDerivAt_id' t).pow 2).const_mul 28894)).sub
    ((hasDerivAt_id' t).const_mul 14136)).add_const 1084 using 1
  norm_num; ring

theorem transverse (t : ℝ) :
    (3*t-2)*B t = (2-3*t)*V t + t*(1-t)*Vp t := by unfold B V Vp; ring

def density {n : ℕ} (a : Fin n → ℝ) (p : ℕ) (t : ℝ) :=
  ∑ i, a i*t^(p+i.val)
def H : Fin 10 → ℝ :=
  ![94004480,-2973177856,33449601216,-154627454848,387958684332,-592949465304,
    573354062336,-345124003380,118661533200,-17857238400]
def N : Fin 9 → ℝ :=
  ![4700224,-122587392,1094280640,-3727642592,6736123074,-7200753140,4623164082,
    -1662524640,258603300]

theorem norm_density (t : ℝ) :
    t^4*(A t^2+V t^2+2*B t^2) = density N 4 t := by
  norm_num [density,N,Fin.sum_univ_succ,A,V,B]
  ring

theorem energy_density (t : ℝ) :
    2*(1-t)*density H 6 t =
    2*(1-t)*t^6*((1-t)*((4*A t+t*Ap t)^2+(4*V t+t*Vp t)^2+2*(4*B t+t*Bp t)^2)
      +4*(1-t)*(V t-B t)^2-4*t*(A t-B t)*(V t-B t)) + t^8*(A t-V t)^2 := by
  norm_num [density,H,Fin.sum_univ_succ,A,V,B,Ap,Vp,Bp]
  ring

theorem polynomial_integral {n : ℕ} (a : Fin n → ℝ) (p : ℕ) :
    (∫ t in (0:ℝ)..1, density a p t) = ∑ i, a i/((p:ℝ)+i.val+1) := by
  unfold density
  rw [intervalIntegral.integral_finsetSum (f := fun i t => a i * t^(p+i.val))
    (fun i _ => (by fun_prop : Continuous (fun t : ℝ => a i * t^(p+i.val))).intervalIntegrable _ _)]
  apply sum_congr rfl
  intro i _
  rw [intervalIntegral.integral_const_mul, integral_pow]
  simp [div_eq_mul_inv]

theorem simple_form : (∫ t in (0:ℝ)..1, density ![80,-96] 6 t) = -4/7 := by
  rw [polynomial_integral]; norm_num [Fin.sum_univ_succ]

theorem simple_norm : (∫ t in (0:ℝ)..1, density ![4] 4 t) = 4/5 := by
  rw [polynomial_integral]; norm_num [Fin.sum_univ_succ]

theorem simple_ratio : ((-4:ℝ)/7)/(4/5) = -5/7 := by norm_num

theorem trial_form : (∫ t in (0:ℝ)..1, density H 6 t) = -10355741012/15015 := by
  rw [polynomial_integral]; norm_num [H,Fin.sum_univ_succ]

theorem trial_norm : (∫ t in (0:ℝ)..1, density N 4 t) = 13492256842/15015 := by
  rw [polynomial_integral]; norm_num [N,Fin.sum_univ_succ]

def rq := (∫ t in (0:ℝ)..1, density H 6 t)/(∫ t in (0:ℝ)..1, density N 4 t)
theorem trial_ratio : rq = -5177870506/6746128421 := by
  rw [rq,trial_form,trial_norm]; norm_num

theorem better : rq < -5/7 := by rw [trial_ratio]; norm_num
theorem negative : rq < 0 := by linarith [better]

theorem rate_strong : 219022/1000000 < Real.sqrt (-rq)/4 := by
  rw [lt_div_iff₀ (by norm_num : (0:ℝ) < 4), Real.lt_sqrt (by norm_num),trial_ratio]
  norm_num

theorem spectral_floor {l : ℝ} (h : l ≤ rq) : 2189/10000 < Real.sqrt (-l)/4 := by
  have H := Real.sqrt_le_sqrt (neg_le_neg h)
  linarith [rate_strong]

theorem efold {y : ℝ} (h : 2189/10000 ≤ y) : 1/y < 457/100 := by
  rw [div_lt_iff₀ (by linarith : 0 < y)]
  linarith

theorem circle_radius {r M R : ℝ} (hm : 4*M = r) (hr : R = 2*r) : R = 8*M := by linarith

theorem nominal_km : (118:ℝ) < 80*132712440000/(299792458/1000)^2 ∧
    80*132712440000/(299792458/1000)^2 < (1182:ℝ)/10 := by norm_num

-- The two ODE residuals use jet variables for the function and two derivatives.
def master (r u y v z : ℝ) :=
  r*(r-1)*(4*r-3)*z+(3-2*r)*v+(2-u*r^2*(4*r-3))*y
theorem regular_change (r u w v z : ℝ) :
    master r u ((4*r-3)*w) (4*w+(4*r-3)*v) (8*v+(4*r-3)*z) =
    (4*r-3)^2*(r*(r-1)*z+(2*r-1)*v-u*r^2*w) + 6*w := by unfold master; ring

theorem zero_mode (r : ℝ) : master r 0 (3-2*r) (-2) 0 = 0 := by unfold master; ring

theorem only_node (r : ℝ) : 3-2*r = 0 ↔ r = 3/2 := by constructor <;> intro h <;> linarith

theorem bolt_slope (u v z : ℝ) : master 1 u 1 v z = 0 ↔ v = u-2 := by
  unfold master; constructor <;> intro h <;> linarith

theorem regular_leader (n : ℝ) : n*(n-1)+n = n^2 := by ring

theorem principal_pos {r : ℝ} (hr : 1 < r) : 0 < r*(r-1)*(4*r-3) :=
  mul_pos (mul_pos (by linarith) (by linarith)) (by linarith)

theorem barrier_lo {b d : ℝ} (hb : 0 ≤ b) (hd : 3/4 < d) :
    (1/2:ℝ)^2-b*(1/2)-d < 0 := by linarith

theorem barrier_hi {b d : ℝ} (hb : b ≤ 1/20) (hd : d < 1) :
    (2:ℝ)^2-b*2-d > 0 := by linarith

theorem slope_contraction {p q b : ℝ} (hp : 1/2 ≤ p) (hq : 1/2 ≤ q) (hb : b ≤ 1/20) :
    19/20 ≤ p+q-b := by linarith

theorem riccati_diff (p q b d : ℝ) :
    (p^2-b*p-d)-(q^2-b*q-d) = (p-q)*(p+q-b) := by ring

theorem affine_sign {a b t : ℝ} (ha : 0 < a) (hb : 0 < b) (hl : 0 ≤ t) (hu : t ≤ 1) :
    0 < (1-t)*a+t*b := by
  rcases hl.eq_or_lt with h | h
  · rw [← h]; simpa
  · exact add_pos_of_nonneg_of_pos (mul_nonneg (by linarith) ha.le) (mul_pos h hb)

theorem tail_special (E N : ℝ) :
    E*(N*(3/4)/(1-3/4)+(3/4)/(1-3/4)^2) = E*(3*N+12) := by ring

end Bubble
