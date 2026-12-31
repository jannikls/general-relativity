import Mathlib

/- Arithmetic implications. The geometric, elliptic and integral hypotheses
   are supplied in the written argument. -/
namespace Audit
set_option maxHeartbeats 800000

theorem cylinder_impossible (total source : ℝ)
    (gb : total = 8 * Real.pi) (vacuum : source = 0)
    (limitEquation : total = source) : False := by
  linarith [Real.pi_pos]

theorem schwarzschild_decrease (m j r s : ℝ)
    (hr : 0 < r) (hs : r < s) (hj : j ≠ 0) :
    m^2 + j^2/s^2 < m^2 + j^2/r^2 := by
  have hp : 0 < s := lt_trans hr hs
  have sq : r^2 < s^2 := by nlinarith
  exact add_lt_add_right (div_lt_div_of_pos_left (sq_pos_of_ne_zero hj) (by positivity) sq) _

theorem strict_tangent (u : ℝ) (hu : 0 < u) (hne : u ≠ 1) :
    3 - 2/u < u^2 := by
  have h : 0 < (u-1)^2*(u+2) :=
    mul_pos (sq_pos_of_ne_zero (sub_ne_zero.mpr hne)) (by linarith)
  rw [sub_lt_comm, lt_div_iff₀ hu]
  nlinarith

theorem rt_area (A m remainder : ℝ) (hm : 0 < m)
    (hr : 0 < remainder)
    (integrated : A = 16 * Real.pi * m^2 * (1 + remainder)) :
    m^2 < A / (16 * Real.pi) := by
  rw [lt_div_iff₀ (by positivity), integrated]
  nlinarith [show 0 < Real.pi * m^2 * remainder by positivity]

theorem rt_expansion (m r k : ℝ) (hm : 0 < m) (hr : 0 < r)
    (hk : 0 < k) (h : k < 1) : 0 < 2*m/(k*r^2) * (1/k-1) := by
  have hp : 1 < 1/k := by rw [lt_div_iff₀ hk]; linarith
  exact mul_pos (by positivity) (sub_pos.mpr hp)

theorem slice_lapse (S m r k b : ℝ) (hr : 0 < r) (hk : 0 < k)
    (h : b*k*r < 2*m) (hs : 2*m/(k*r) - b ≤ S) : 0 < S := by
  have lt : b < 2*m/(k*r) := by rw [lt_div_iff₀ (by positivity)]; nlinarith
  linarith

theorem printed_stability (bounded slope acceleration : ℝ)
    (hs : 0 < slope) (ha : -bounded / slope < acceleration) :
    0 < bounded + slope * acceleration := by
  rw [div_lt_iff₀ hs] at ha
  nlinarith

theorem sixth_remainder (t : ℝ) : 0 ≤ t^6 - 1 - 3/2*(t^4-1) := by
  have id : t^6 - 1 - 3/2*(t^4-1) = (t^2-1)^2*(t^2+1/2) := by ring
  rw [id]; positivity

theorem homogenize (a b c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c)
    (hs : ∀ t : ℝ, 0 < t → 2*t^3*Real.sqrt c ≤ t^2*a + t^4*b) :
    c ≤ a*b := by
  let z := Real.sqrt (a/b)
  have hz : 0 < z := Real.sqrt_pos.mpr (by positivity)
  have he : z^2*b = a := by
    dsimp [z]
    rw [Real.sq_sqrt (by positivity)]
    field_simp
  have h := hs z hz
  have hk : Real.sqrt c ≤ z*b := by
    apply le_of_mul_le_mul_left _ (show 0 < 2*z^3 by positivity)
    rw [← he] at h
    linarith
  have hsq := pow_le_pow_left₀ (Real.sqrt_nonneg c) hk 2
  rw [Real.sq_sqrt hc, mul_pow] at hsq
  rw [← he]
  nlinarith

theorem twist_small (s q : ℝ) (hs : 0 < s) (hs' : s ≤ 1/2)
    (hq : 1 < q) (h : q-1 ≤ s + 3/2*s^2) :
    (q-1)^2 < 2*q*s^2 := by
  have upper : q - 1 - s^2 ≤ 5/4*s := by nlinarith
  have lower : -(5/4*s) ≤ q-1-s^2 := by nlinarith
  nlinarith [mul_nonneg (sub_nonneg.mpr upper) (sub_nonneg.mpr lower),
    sq_nonneg (s^2), sq_pos_of_pos hs]

theorem twist_large (g q : ℝ) (hg : 6/5 ≤ g) (hq : 1 < q)
    (h : q ≤ 3*g/2) : (q-1)^2 < 2*q*(g-1) := by
  have hb : (q-1)^2 < 2*q*(g-1) ↔ q^2+1 < 2*q*g := by
    constructor <;> intro H <;> nlinarith
  rw [hb]
  by_cases hh : q < g
  · nlinarith [mul_lt_mul_of_pos_left hh (show 0 < q by linarith)]
  · have hq' : g ≤ q := le_of_not_gt hh
    have hu : 0 ≤ (3*g/2-q)*(q-g/2) := mul_nonneg (by linarith) (by linarith)
    nlinarith

theorem twist_key (g q s t : ℝ) (hq : 1 < q) (hs : 0 ≤ s)
    (hg : g = 1+s^2) (ht : t^2 = 3*g/4)
    (h1 : q ≤ 3*g/2) (h2 : q - 1 ≤ s*t + 3/2*s^2) :
    (q-1)^2 < 2*q*(g-1) := by
  by_cases big : 6/5 ≤ g
  · exact twist_large g q big hq h1
  · have ht1 : t ≤ 1 := by nlinarith
    have hs0 : 0 < s := by
      by_contra! h
      have : s = 0 := by linarith
      rw [this] at h2
      linarith
    have hs1 : s ≤ 1/2 := by nlinarith
    have hb : q-1 ≤ s + 3/2*s^2 := by nlinarith [mul_le_mul_of_nonneg_left ht1 hs]
    rw [hg,add_sub_cancel_left]
    exact twist_small s q hs0 hs1 hq hb

theorem twist_penrose (g q y m : ℝ) (hg : 1 ≤ g) (hq : 0 < q) (hy : 0 ≤ y)
    (hm : g + 2*y/q ≤ m)
    (key : 1 < q → (q-1)^2 < 2*q*(g-1)) :
    1+4*y ≤ m^2 ∧ (m^2 = 1+4*y → y = 0 ∧ g = 1) := by
  have he : (2*y/q)*q = 2*y := by field_simp
  have hmq := mul_le_mul_of_nonneg_right hm hq.le
  by_cases large : 1 < q
  · have hk := key large
    have hs : 1+4*y < m^2 := by nlinarith [sq_nonneg (m-q)]
    exact ⟨le_of_lt hs, fun h => False.elim (by linarith)⟩
  · have h : 2*y ≤ 2*y/q := by
      rw [le_div_iff₀ hq]
      nlinarith
    have h1 : 1+2*y ≤ m := by linarith
    have h2 : (1+2*y)^2 ≤ m^2 := pow_le_pow_left₀ (by positivity) h1 2
    constructor
    · nlinarith
    · intro eq
      have hy0 : y = 0 := by nlinarith
      exact ⟨hy0, by nlinarith⟩

theorem coarse_energy (m y z : ℝ) (_hy : 0 ≤ y) (hz : 0 ≤ z)
    (h : 1+2*y+3*z^2-12*y*z/Real.sqrt 30 ≤ m)
    (low : m < 1+2*y) : z^2 ≤ 8/15*y^2 := by
  have hs : 0 < Real.sqrt 30 := by positivity
  have he : (Real.sqrt 30)^2 = 30 := Real.sq_sqrt (by norm_num)
  have bound : 3*z^2 < 12*y*z/Real.sqrt 30 := by linarith
  rw [lt_div_iff₀ hs] at bound
  have comp : z*Real.sqrt 30 ≤ 4*y := by
    by_contra! nh
    nlinarith [mul_le_mul_of_nonneg_right nh.le hz]
  have hsq := pow_le_pow_left₀ (show 0 ≤ z*Real.sqrt 30 by positivity) comp 2
  rw [mul_pow,he] at hsq
  nlinarith

theorem quadratic_loss (m base k z d error : ℝ) (hk : 0 < k)
    (he : d^2 ≤ error)
    (hb : base+k*z^2-d*z ≤ m) : base-error/(4*k) ≤ m := by
  rw [sub_le_comm, le_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right hb hk.le, sq_nonneg (2*k*z-d)]

theorem improved_constant (m y b : ℝ) (_hy : 0 ≤ y)
    (hb : 0 ≤ b) (hm : b ≤ m)
    (bernstein : 1+4*y+4*(46/55)*y^2 ≤ b^2) :
    1+4*y+4*(46/55)*y^2 ≤ m^2 ∧ 1+4*y+4*(7736/10000)*y^2 ≤ m^2 := by
  have h := bernstein.trans (pow_le_pow_left₀ hb hm 2)
  exact ⟨h,by nlinarith⟩

theorem small_spin : (1 : ℝ) + (22/5 * (1/5)^2 - 12/5 * (1/5))/2 = 106/125 := by
  norm_num

theorem finite_gap (f limit : ℝ) (hf : f < 838927746/1000000000)
    (hl : 83894165/100000000 < limit) (hu : limit < 83894166/100000000) :
    f < limit ∧ limit < 106/125 := by
  constructor <;> linarith

theorem orbital (x J : ℝ) (hx : 0 < x) (_hj : 0 ≤ J) :
    J ≤ x + J^2/(4*x) := by
  rw [← sub_le_iff_le_add', le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (2*x-J)]


theorem twist_from_moments (m y U E Q t s : ℝ)
    (hy : 0 ≤ y) (hQ : 0 < Q) (hE : 0 ≤ E)
    (beckner : 1 ≤ U + E)
    (mass : U+4*E+2*y/Q ≤ m)
    (hs : 0 ≤ s) (hsq : s^2 = U+4*E-1)
    (ht : t^2 = 3*(U+4*E)/4)
    (moment : Q ≤ 3*(U+4*E)/2)
    (quadrupole : Q-1 ≤ s*t+3/2*s^2) :
    1+4*y ≤ m^2 ∧ (m^2 = 1+4*y → y = 0 ∧ E = 0) := by
  have key := fun h => twist_key (U+4*E) Q s t h hs (by linarith) ht moment quadrupole
  have pen := twist_penrose (U+4*E) Q y m (by linarith) hQ hy mass key
  refine ⟨pen.1, ?_⟩
  intro eq
  have z := pen.2 eq
  exact ⟨z.1, by linarith [z.2]⟩

theorem physical_gap (M R J c : ℝ) (hr : 0 < R)
    (h : 1+4*(J^2/R^4)+4*c*(J^2/R^4)^2 ≤ (2*M/R)^2) :
    R^2/4 + J^2/R^2 + c*J^4/R^6 ≤ M^2 := by
  field_simp at h ⊢
  nlinarith

theorem horizon_tuning (rho speed jerk S : ℝ) (hr : 0 < rho)
    (hs : 0 < S) :
    ((-2*rho*jerk+speed)*(-1))/(2*rho*S) =
    jerk/S - speed/(2*rho*S) := by
  field_simp
  ring

theorem mass_schwarzschild (r m : ℝ) (hr : 0 < r) :
    r/2*(1-(1-2*m/r)) = m := by
  field_simp
  ring

theorem product_obstruction (scalar area : ℝ)
    (ha : 0 < area) (gb : scalar*area = 8*Real.pi) :
    0 < scalar := by
  by_contra! h
  linarith [mul_nonpos_of_nonpos_of_nonneg h ha.le, Real.pi_pos]

end Audit
#print axioms Audit.cylinder_impossible
#print axioms Audit.schwarzschild_decrease
#print axioms Audit.strict_tangent
#print axioms Audit.rt_area
#print axioms Audit.rt_expansion
#print axioms Audit.slice_lapse
#print axioms Audit.printed_stability
#print axioms Audit.sixth_remainder
#print axioms Audit.homogenize
#print axioms Audit.twist_small
#print axioms Audit.twist_large
#print axioms Audit.twist_key
#print axioms Audit.twist_penrose
#print axioms Audit.coarse_energy
#print axioms Audit.quadratic_loss
#print axioms Audit.improved_constant
#print axioms Audit.small_spin
#print axioms Audit.finite_gap
#print axioms Audit.orbital
#print axioms Audit.twist_from_moments
#print axioms Audit.physical_gap
#print axioms Audit.horizon_tuning
#print axioms Audit.mass_schwarzschild
#print axioms Audit.product_obstruction
