import EnvBarrier
namespace KN
open Real

theorem spin_cap (d α : ℝ) (hd : 0 ≤ d) (hd' : d ≤ 1/200)
    (hα : α ≤ 107/100) : α*d ≤ 107/20000 := by
  nlinarith

theorem charge_sq (a d : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 107/20000)
    (hd : 0 ≤ d) (hd' : d ≤ 1/200) :
    9999463775/10000000000 ≤ 1-d^2-a^2 ∧ 1-d^2-a^2 ≤ 1 := by
  constructor <;> nlinarith

theorem charge_range (Q : ℝ) (h : 9999463775/10000000000 ≤ Q^2)
    (h' : Q^2 ≤ 1) (hq : 0 ≤ Q) : 99997/100000 ≤ Q ∧ Q ≤ 1 := by
  constructor <;> nlinarith

theorem exterior (r d : ℝ) (hd : 0 < d) (hr : 1+d < r) :
    0 < (r-1)^2-d^2 ∧ (r-1)^2-d^2 ≤ r^2 := by
  constructor <;> nlinarith

theorem lambda_monotone (l m : ℝ) (hm : 1 ≤ m) (hl : m ≤ l) :
    (m-1)*(m+2) ≤ (l-1)*(l+2) := by nlinarith

theorem s_monotone (l m Q : ℝ) (hm : 1 ≤ m) (hl : m ≤ l) :
    √(9+4*Q^2*((m-1)*(m+2))) ≤ √(9+4*Q^2*((l-1)*(l+2))) := by
  apply Real.sqrt_le_sqrt
  exact add_le_add_right (mul_le_mul_of_nonneg_left (lambda_monotone l m hm hl) (by positivity)) _

theorem s_high (Q l : ℝ) (hq : 99994/100000 ≤ Q^2) (hl : 3 ≤ l) :
    6999/1000 ≤ √(9+4*Q^2*((l-1)*(l+2))) := by
  refine le_trans ?_ (s_monotone l 3 Q (by norm_num) hl)
  apply Real.le_sqrt_of_sq_le
  linarith

theorem s_low (Q : ℝ) (hq : 99994/100000 ≤ Q^2) : 4999/1000 ≤ √(9+16*Q^2) := by
  apply Real.le_sqrt_of_sq_le
  linarith

theorem m_bound (l Q : ℝ) (hl : 2 ≤ l) :
    2*Q*l ≤ √(9+4*Q^2*((l-1)*(l+2))) := by
  apply Real.le_sqrt_of_sq_le
  nlinarith [mul_nonneg (sq_nonneg Q) (sub_nonneg.mpr hl)]

theorem mu_cap (s p : ℝ) (hs : 5 ≤ s) (hp : 0 ≤ p) :
    (s+3-8*p)*(s-3+4*p) ≤ s^2 := by
  nlinarith [sq_nonneg (4*p-1)]

theorem moment_order (s p : ℝ) (hs : 0 ≤ s) (hp : 0 ≤ p) :
    (s+3-8*p)*(s-3+4*p) ≤ (s-3+8*p)*(s+3-4*p) := by
  nlinarith

theorem channel_ranges (s p : ℝ) (hs : 6999/1000 ≤ s) (hp : 0 ≤ p) (ht : p ≤ 1) :
    0 < s-5 ∧ s-5 ≤ min (s+3-8*p) (s-3+8*p) ∧ s-3 ≤ min (s-3+4*p) (s+3-4*p) := by
  exact ⟨by linarith,le_min (by linarith) (by linarith),le_min (by linarith) (by linarith)⟩

theorem high_v (s : ℝ) (hs : 6999/1000 ≤ s) :
    107/20000*((1+107/20000)*s+49) < 15/100*(s-5) := by linarith

theorem high_u (s : ℝ) (hs : 6999/1000 ≤ s) :
    107/20000*((1+107/20000)*s+38) < 61/1000*(s-3) := by linarith

theorem loss_bound (s V U : ℝ) (hs : 6999/1000 ≤ s)
    (hv : V ≤ 107/20000*((1+107/20000)*s+49))
    (hu : U ≤ 107/20000*((1+107/20000)*s+38)) :
    max (V/(s-5)) (U/(s-3)) < 15/100 := by
  rw [max_lt_iff,div_lt_iff₀ (by linarith : 0 < s-5),div_lt_iff₀ (by linarith : 0 < s-3)]
  constructor <;> linarith [high_v s hs,high_u s hs]

theorem root_bootstrap (e c : ℝ) (hc : c < 1) (h : e ≤ c * max 1 e) : e ≤ c := by
  rcases le_total e 1 with h1|h1
  · simpa [max_eq_left h1] using h
  · rw [max_eq_right h1] at h
    nlinarith

theorem abs_loss (e : ℝ) (he : 0 ≤ e) : |1-e| ≤ max 1 e := by
  rw [abs_le]
  constructor <;> linarith [le_max_left (1:ℝ) e,le_max_right (1:ℝ) e]

theorem freq_cap (w a m r b : ℝ) (ha : 0 ≤ a) (hr : 0 < r)
    (h : |w*(r^2+a^2)-a*m| ≤ b*r) : |w| *r ≤ b+a*|m|/r := by
  have t := abs_add_le (w*(r^2+a^2)-a*m) (a*m)
  rw [sub_add_cancel,abs_mul,abs_mul,abs_of_nonneg ha,
      abs_of_nonneg (by positivity : 0 ≤ r^2+a^2)] at t
  rw [add_comm b,← sub_le_iff_le_add, le_div_iff₀ hr]
  nlinarith [mul_nonneg (abs_nonneg w) (sq_nonneg a)]

theorem low_offset (s b : ℝ) (hs : 0 ≤ s) (hb : b ≤ 1) (hsq : s^2 = 9+16*b) :
    8*b ≤ s+3 := by
  have h : s ≤ 5 := by nlinarith
  nlinarith

theorem low_minus (s b t : ℝ) (ht : t ≤ 1) (hb : 99994/100000 ≤ b)
    (hs : 8*b ≤ s+3) : 7999/1000*(1-t) ≤ s+3-8*(b*t) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr ht)]

theorem low_plus (s p : ℝ) (hs : 4999/1000 ≤ s) (hp : 0 ≤ p) :
    1999/1000 ≤ s-3+8*p := by linarith

theorem low_k (s p : ℝ) (hs : 4999/1000 ≤ s) (hp : 0 ≤ p) (ht : p ≤ 1) :
    1999/1000 ≤ min (s-3+4*p) (min (s+3-4*p) (6-4*p)) := by
  exact le_min (by linarith) (le_min (by linarith) (by linarith))

theorem low_mu (s b t : ℝ) (hs : 4999/1000 ≤ s) (hb : 99994/100000 ≤ b)
    (ht : 0 ≤ t) : 4+(9-s)*t-8*b*t^2 ≤ 5 := by
  nlinarith [mul_le_mul_of_nonneg_right hb (sq_nonneg t),sq_nonneg (2*t-1)]

theorem dipole_mu (b t : ℝ) (hb : 0 ≤ b) : 2*t*(6-4*b*t) ≤ 12*t := by
  nlinarith [mul_nonneg hb (sq_nonneg t)]

theorem radial_start (r d : ℝ) (hd : 0 < d) (hc : d ≤ 1/200) (hr : 1+30*d ≤ r) :
    d ≤ 23/600*(1-1/r) := by
  have hp : 0 < r := by linarith
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr hr) (sub_nonneg.mpr hc)]

theorem low_spin (r d a : ℝ) (hd : 0 < d) (hc : d ≤ 1/200)
    (hr : 1+30*d ≤ r) (ha : a ≤ 107/100*d) : a ≤ 2461/60000*(1-1/r) := by
  linarith [radial_start r d hd hc hr]

theorem low_loss (a t : ℝ) (ht : t < 1) (ha : a ≤ 2461/60000*(1-t)) :
    536/10*a < 275/1000*(7999/1000*(1-t)) := by linarith

theorem low_v_coefficient (a : ℝ) (ha : a ≤ 107/20000) :
    2*(2*a+√5)+49 < 536/10 := by
  have h : √5 ≤ (224:ℝ)/100 := Real.sqrt_le_iff.mpr ⟨by norm_num,by norm_num⟩
  linarith

theorem low_dipole_loss (a b : ℝ) (ha : a ≤ 107/20000) (hb : 99994/100000 ≤ b) :
    57*a < 39/1000*(8*b) := by linarith

theorem low_other_loss (a : ℝ) (ha : a ≤ 107/20000) :
    536/10*a < 15/100*(1999/1000) ∧ 43*a < 12/100*(1999/1000) := by
  constructor <;> linarith
end KN
