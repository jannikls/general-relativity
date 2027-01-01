import EnvBarrier
import Tower
import Bounds
import Vertical
import Cone
import Frames
import Hilbert
import Closure
open Real EnvBarrier KN
theorem trial_spin_cap (d α : ℝ) (hd : 0 ≤ d) (hd' : d ≤ 1/200)
    (hα : α ≤ 107/100) : α*d ≤ 107/20000 := by
  nlinarith

theorem trial_charge_sq (a d : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 107/20000)
    (hd : 0 ≤ d) (hd' : d ≤ 1/200) :
    9999463775/10000000000 ≤ 1-d^2-a^2 ∧ 1-d^2-a^2 ≤ 1 := by
  constructor <;> nlinarith

theorem trial_charge_range (Q : ℝ) (h : 9999463775/10000000000 ≤ Q^2)
    (h' : Q^2 ≤ 1) (hq : 0 ≤ Q) : 99997/100000 ≤ Q ∧ Q ≤ 1 := by
  constructor <;> nlinarith

theorem trial_exterior (r d : ℝ) (hd : 0 < d) (hr : 1+d < r) :
    0 < (r-1)^2-d^2 ∧ (r-1)^2-d^2 ≤ r^2 := by
  constructor <;> nlinarith

theorem trial_lambda_monotone (l m : ℝ) (hm : 1 ≤ m) (hl : m ≤ l) :
    (m-1)*(m+2) ≤ (l-1)*(l+2) := by nlinarith

theorem trial_s_high (Q l : ℝ) (hq : 99994/100000 ≤ Q^2) (hl : 3 ≤ l) :
    6999/1000 ≤ √(9+4*Q^2*((l-1)*(l+2))) := by
  refine le_trans ?_ (s_monotone l 3 Q (by norm_num) hl)
  apply Real.le_sqrt_of_sq_le
  linarith

theorem trial_s_low (Q : ℝ) (hq : 99994/100000 ≤ Q^2) : 4999/1000 ≤ √(9+16*Q^2) := by
  apply Real.le_sqrt_of_sq_le
  linarith

theorem trial_m_bound (l Q : ℝ) (hl : 2 ≤ l) :
    2*Q*l ≤ √(9+4*Q^2*((l-1)*(l+2))) := by
  apply Real.le_sqrt_of_sq_le
  nlinarith [mul_nonneg (sq_nonneg Q) (sub_nonneg.mpr hl)]

theorem trial_mu_cap (s p : ℝ) (hs : 5 ≤ s) (hp : 0 ≤ p) :
    (s+3-8*p)*(s-3+4*p) ≤ s^2 := by
  nlinarith [sq_nonneg (4*p-1)]

theorem trial_moment_order (s p : ℝ) (hs : 0 ≤ s) (hp : 0 ≤ p) :
    (s+3-8*p)*(s-3+4*p) ≤ (s-3+8*p)*(s+3-4*p) := by
  nlinarith

theorem trial_channel_ranges (s p : ℝ) (hs : 6999/1000 ≤ s) (hp : 0 ≤ p) (ht : p ≤ 1) :
    0 < s-5 ∧ s-5 ≤ min (s+3-8*p) (s-3+8*p) ∧ s-3 ≤ min (s-3+4*p) (s+3-4*p) := by
  exact ⟨by linarith,le_min (by linarith) (by linarith),le_min (by linarith) (by linarith)⟩

theorem trial_high_v (s : ℝ) (hs : 6999/1000 ≤ s) :
    107/20000*((1+107/20000)*s+49) < 15/100*(s-5) := by linarith

theorem trial_high_u (s : ℝ) (hs : 6999/1000 ≤ s) :
    107/20000*((1+107/20000)*s+38) < 61/1000*(s-3) := by linarith

theorem trial_loss_bound (s V U : ℝ) (hs : 6999/1000 ≤ s)
    (hv : V ≤ 107/20000*((1+107/20000)*s+49))
    (hu : U ≤ 107/20000*((1+107/20000)*s+38)) :
    max (V/(s-5)) (U/(s-3)) < 15/100 := by
  rw [max_lt_iff,div_lt_iff₀ (by linarith : 0 < s-5),div_lt_iff₀ (by linarith : 0 < s-3)]
  constructor <;> linarith [high_v s hs,high_u s hs]

theorem trial_root_bootstrap (e c : ℝ) (hc : c < 1) (h : e ≤ c * max 1 e) : e ≤ c := by
  rcases le_total e 1 with h1|h1
  · simpa [max_eq_left h1] using h
  · rw [max_eq_right h1] at h
    nlinarith

theorem trial_abs_loss (e : ℝ) (he : 0 ≤ e) : |1-e| ≤ max 1 e := by
  rw [abs_le]
  constructor <;> linarith [le_max_left (1:ℝ) e,le_max_right (1:ℝ) e]

theorem trial_freq_cap (w a m r b : ℝ) (ha : 0 ≤ a) (hr : 0 < r)
    (h : |w*(r^2+a^2)-a*m| ≤ b*r) : |w| *r ≤ b+a*|m|/r := by
  have t := abs_add_le (w*(r^2+a^2)-a*m) (a*m)
  rw [sub_add_cancel,abs_mul,abs_mul,abs_of_nonneg ha,
      abs_of_nonneg (by positivity : 0 ≤ r^2+a^2)] at t
  rw [add_comm b,← sub_le_iff_le_add, le_div_iff₀ hr]
  nlinarith [mul_nonneg (abs_nonneg w) (sq_nonneg a)]

theorem trial_low_offset (s b : ℝ) (hs : 0 ≤ s) (hb : b ≤ 1) (hsq : s^2 = 9+16*b) :
    8*b ≤ s+3 := by
  have h : s ≤ 5 := by nlinarith
  nlinarith

theorem trial_low_minus (s b t : ℝ) (ht : t ≤ 1) (hb : 99994/100000 ≤ b)
    (hs : 8*b ≤ s+3) : 7999/1000*(1-t) ≤ s+3-8*(b*t) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr ht)]

theorem trial_low_plus (s p : ℝ) (hs : 4999/1000 ≤ s) (hp : 0 ≤ p) :
    1999/1000 ≤ s-3+8*p := by linarith

theorem trial_low_k (s p : ℝ) (hs : 4999/1000 ≤ s) (hp : 0 ≤ p) (ht : p ≤ 1) :
    1999/1000 ≤ min (s-3+4*p) (min (s+3-4*p) (6-4*p)) := by
  exact le_min (by linarith) (le_min (by linarith) (by linarith))

theorem trial_low_mu (s b t : ℝ) (hs : 4999/1000 ≤ s) (hb : 99994/100000 ≤ b)
    (ht : 0 ≤ t) : 4+(9-s)*t-8*b*t^2 ≤ 5 := by
  nlinarith [mul_le_mul_of_nonneg_right hb (sq_nonneg t),sq_nonneg (2*t-1)]

theorem trial_dipole_mu (b t : ℝ) (hb : 0 ≤ b) : 2*t*(6-4*b*t) ≤ 12*t := by
  nlinarith [mul_nonneg hb (sq_nonneg t)]

theorem trial_radial_start (r d : ℝ) (hd : 0 < d) (hc : d ≤ 1/200) (hr : 1+30*d ≤ r) :
    d ≤ 23/600*(1-1/r) := by
  have hp : 0 < r := by linarith
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr hr) (sub_nonneg.mpr hc)]

theorem trial_low_spin (r d a : ℝ) (hd : 0 < d) (hc : d ≤ 1/200)
    (hr : 1+30*d ≤ r) (ha : a ≤ 107/100*d) : a ≤ 2461/60000*(1-1/r) := by
  linarith [radial_start r d hd hc hr]

theorem trial_low_loss (a t : ℝ) (ht : t < 1) (ha : a ≤ 2461/60000*(1-t)) :
    536/10*a < 275/1000*(7999/1000*(1-t)) := by linarith

theorem trial_low_v_coefficient (a : ℝ) (ha : a ≤ 107/20000) :
    2*(2*a+√5)+49 < 536/10 := by
  have h : √5 ≤ (224:ℝ)/100 := Real.sqrt_le_iff.mpr ⟨by norm_num,by norm_num⟩
  linarith

theorem trial_low_dipole_loss (a b : ℝ) (ha : a ≤ 107/20000) (hb : 99994/100000 ≤ b) :
    57*a < 39/1000*(8*b) := by linarith

theorem trial_low_other_loss (a : ℝ) (ha : a ≤ 107/20000) :
    536/10*a < 15/100*(1999/1000) ∧ 43*a < 12/100*(1999/1000) := by
  constructor <;> linarith

theorem trial_compact_range (η : ℝ) : 0 < 1/(1+η^2) ∧ 1/(1+η^2) ≤ 1 := by
  refine ⟨by positivity,?_⟩
  rw [div_le_iff₀ (by positivity)]
  nlinarith

theorem trial_compact_identity (η d t : ℝ) (h : t*(1+η^2) = 1) :
    (η^2+d^2)*t^2 = t*(1-t)+d^2*t^2 := by
  linear_combination t*h

theorem trial_compact_error (t d : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1) (hd : 0 < d) (hc : d ≤ 1/200) :
    d^2*t^2 ≤ 1/40000 := by
  have hh : d*t ≤ 1/200 := by nlinarith
  nlinarith [mul_nonneg hd.le ht]

theorem trial_phase_frequency (w η d : ℝ) (hw : |w| ≤ 1/2) (hη : 0 ≤ η) (hd : 0 < d) :
    2*|w| *η/√(η^2+d^2) ≤ 1 := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith [show η ≤ √(η^2+d^2) from Real.le_sqrt_of_sq_le (by nlinarith)]

theorem trial_phase_square (x y : ℝ) (hy : 0 ≤ y) (hu : y ≤ 1) :
    (3*x+y)^2 ≤ 2+18*x^2 := by
  nlinarith [sq_nonneg (3*x-y)]

theorem trial_global_slack (t : ℝ) : upperPhase t < (1-86/1000)^2*lowerMu t := by
  unfold upperPhase lowerMu
  nlinarith [sq_nonneg (t-73/100)]

theorem trial_end_slack (t : ℝ) (ht : 85/100 ≤ t) :
    upperPhase t < (1-137/1000)^2*lowerMu t := by
  unfold upperPhase lowerMu
  nlinarith [sq_nonneg (t-85/100)]

theorem trial_v_numerator (a b : ℝ) (ha : a ≤ 107/20000) (hb : b ≤ 1+107/20000)
    (ha0 : 0 ≤ a) (hb0 : 0 ≤ b) :
    b^2*a*(44+6*b) ≤ 272/1000 := by
  have h := mul_le_mul (show b^2 ≤ (1+107/20000:ℝ)^2 by nlinarith) ha ha0 (by norm_num)
  have h' := mul_le_mul h (show 44+6*b ≤ (44+6*(1+107/20000):ℝ) by linarith) (by positivity) (by norm_num)
  linarith

theorem trial_v_budget (s b t V : ℝ) (hs : 6999/1000 ≤ s) (hb : 0 ≤ b) (hu : b ≤ 1)
    (ht : 0 ≤ t) (hv : t ≤ 1) (hn : V ≤ 272/1000) :
    V ≤ 137/1000*min (s+3-8*b*t) (s-3+8*b*t) := by
  have h : 1999/1000 ≤ min (s+3-8*b*t) (s-3+8*b*t) :=
    le_min (by nlinarith) (by nlinarith)
  linarith

theorem trial_v_middle (s b t V : ℝ) (hs : 6999/1000 ≤ s) (hb : 0 ≤ b) (hu : b ≤ 1)
    (ht : 0 ≤ t) (hv : t ≤ 85/100) (hn : V ≤ 272/1000) :
    V ≤ 86/1000*min (s+3-8*b*t) (s-3+8*b*t) := by
  have h : 3199/1000 ≤ min (s+3-8*b*t) (s-3+8*b*t) :=
    le_min (by nlinarith) (by nlinarith)
  linarith

theorem trial_u_budget (s b t U : ℝ) (hs : 6999/1000 ≤ s) (hb : 0 ≤ b) (hu : b ≤ 1)
    (ht : 0 ≤ t) (hv : t ≤ 1) (hn : U ≤ 22/100) :
    U ≤ 86/1000*min (s-3+4*b*t) (s+3-4*b*t) := by
  have h : 3999/1000 ≤ min (s-3+4*b*t) (s+3-4*b*t) :=
    le_min (by nlinarith) (by nlinarith)
  linarith

theorem trial_exp_sixteen : (200:ℝ)^3 < exp 16 := by
  have t := pow_le_pow_left₀ (by norm_num) Real.exp_one_gt_d9.le 16
  have h : exp 16 = exp 1 ^ 16 := by simp
  rw [h]
  exact lt_of_lt_of_le (by norm_num) t

theorem trial_log_two_hundred : log 200 < 16/3 := by
  have h : exp (3*log 200) = (200:ℝ)^3 := by
    simpa [Real.exp_log (by norm_num : (0:ℝ)<200)] using Real.exp_natCast_mul 3 (log 200)
  have := Real.exp_lt_exp.mp (h.trans_lt exp_sixteen)
  linarith

theorem trial_err_linear (d : ℝ) (h : Gap d) : err d ≤ 317/10000*d := by
  have t := log_tangent d h.1
  have t2 := mul_le_mul_of_nonneg_left log_two_hundred.le h.1.le
  have k : d*(1+log (1/d)) ≤ 317/10000 := by linarith [h.2]
  unfold err
  linarith [mul_le_mul_of_nonneg_left k h.1.le]

theorem trial_err_budget (d : ℝ) (hd : Gap d) : 190*err d ≤ 6023/1000*d := by
  linarith [err_linear d hd]

theorem trial_env_endpoint_eq (d g : ℝ) (hd : Gap d)
    (h : |g-Q (107/100)-d*Q1 (107/100)| ≤ 190*err d) : 6/10000 < g := by
  have h1 := (abs_le.mp h).1
  norm_num [Q,Q1] at h1
  linarith [hd.2,err_budget d hd]

theorem trial_weak_point_pole (g : ℝ) (h : |g-P (117/125)| ≤ 3/100) : 67/10000 < g := by
  have t := (abs_le.mp h).1
  norm_num [P] at t
  linarith

theorem trial_weak_point_eq (g : ℝ) (h : |g-Q (117/125)| ≤ 3/100) : g < -73/10000 := by
  have t := (abs_le.mp h).2
  norm_num [Q] at t
  linarith

theorem trial_T_square (c s x y : ℝ) (hs : s^2 = c^2+9) :
    c*(c*x+3*y)+3*(3*x-c*y)=s^2*x ∧ 3*(c*x+3*y)-c*(3*x-c*y)=s^2*y := by
  rw [hs]; constructor <;> ring

theorem trial_C_square (c s x y : ℝ) (hs : s^2 = c^2+9) :
    -3*(-3*x+c*y)+c*(c*x+3*y)=s^2*x ∧ c*(-3*x+c*y)+3*(c*x+3*y)=s^2*y := by
  rw [hs]; constructor <;> ring

theorem trial_T_norm (c s x y : ℝ) (hs : s^2 = c^2+9) (hp : 0 < s) :
    ((c*x+3*y)/s)^2 + ((3*x-c*y)/s)^2 = x^2+y^2 := by
  field_simp
  rw [hs]
  ring

theorem trial_frame_orthogonal (c s x y z t : ℝ) (hs : s^2 = c^2+9) :
    ((s-3)*x+c*y)*((s+3)*z-c*t)+(c*x+(s+3)*y)*(-c*z+(s-3)*t) = 0 := by
  linear_combination (x*z+y*t)*hs

theorem trial_v_identity (c s p x y : ℝ) (hs : s^2 = c^2+9) :
    c*(c*x+3*y)+(6-8*p)*(3*x-c*y)=s^2*x+(8*p-3)*(-3*x+c*y) ∧
    8*p*(c*x+3*y)-c*(3*x-c*y)=s^2*y+(8*p-3)*(c*x+3*y) := by
  rw [hs]; constructor <;> ring

theorem trial_u_identity (c s p x y : ℝ) (hs : s^2 = c^2+9) :
    c*(c*x+(6-4*p)*y)+3*(4*p*x-c*y)=s^2*x+(3-4*p)*(-3*x+c*y) ∧
    3*(c*x+(6-4*p)*y)-c*(4*p*x-c*y)=s^2*y+(3-4*p)*(c*x+3*y) := by
  rw [hs]; constructor <;> ring

theorem trial_vertical_inverse (η : ℝ) :
    (1/((1:ℂ)+Complex.I*η)).re = 1/(1+η^2) := by
  simp [Complex.normSq_apply,pow_two]

theorem trial_v_offdiag (b x : ℝ) (hb : 1 ≤ b) (hx : 0 ≤ x) :
    4*b*x+4*b*(b+1)*x ≤ 12*b^2*x ∧
    4*(4*b*(b+1)*x+2*b*x) ≤ 40*b^2*x := by
  have h := mul_le_mul_of_nonneg_right hb (show 0 ≤ b*x by positivity)
  constructor <;> nlinarith

theorem trial_u_offdiag (b x : ℝ) (hb : 1 ≤ b) (hx : 0 ≤ x) :
    (8*b*x+4*b*(b+1)*x)/4 ≤ 4*b^2*x ∧
    2*b*(b+1)*x+b*x ≤ 5*b^2*x := by
  have h := mul_le_mul_of_nonneg_right hb (show 0 ≤ b*x by positivity)
  constructor <;> nlinarith

theorem trial_radius_high_charge (d : ℝ) (hd : 0 < d) (h : d^2 = 39/100) :
    99/100*(1-d) < 3/5*d ∧ 3/5*d < 1-d := by
  constructor <;> nlinarith

theorem trial_radius_small_charge (d : ℝ) (hd : 0 < d) (h : d^2 = 255/400) :
    2*(1-d) < 55/100*d := by nlinarith

theorem trial_corner_radius (d : ℝ) (hd : d ≤ 1/200) :
    3/5*d < 31/10000*(1-d) := by linarith

theorem trial_scalar_product (h k D u v A : ℝ) (hh : 0 ≤ h) (hk : 0 ≤ k)
    (hd : 0 < D) (hu : 0 ≤ u) (hv : 0 ≤ v) (ha : A ≤ 2*√(h*k/D)) :
    A*(u*v) ≤ h*v^2+k*u^2/D :=
  (mul_le_mul_of_nonneg_right ha (mul_nonneg hu hv)).trans (channel_amgm h k D u v hh hk hd)

theorem trial_split_diagonal (a R D U V : ℝ) (ha : 0 ≤ a) (hr : 0 < R)
    (hd : 0 < D) (hrd : D ≤ R^2) :
    6*a/R^2*U*V ≤ 3*a/R*(V^2+U^2/D) := by
  have h : 0 ≤ 3*a/R := by positivity
  have g : 2*U*V/R ≤ V^2+U^2/D := by
    have z := div_le_div_of_nonneg_left (sq_nonneg U) hd hrd
    have t : 2*U*V/R ≤ V^2+U^2/R^2 := by
      field_simp
      nlinarith [sq_nonneg (U-R*V)]
    linarith
  convert mul_le_mul_of_nonneg_left g h using 1
  ring

theorem trial_real_phase (K D : ℝ) (hd : 0 < D) : |2*K/D| = 2*(|K|/D) := by
  rw [abs_div,abs_of_pos hd,abs_mul,abs_of_pos (by norm_num : (0:ℝ)<2)]
  ring

theorem trial_vertical_phase (η w D : ℝ) (hη : 0 ≤ η) (hd : 0 < D) :
    |6/(1+η^2)+4*w*η/D| ≤ 2*(3/(1+η^2)+2*|w| *η/D) := by
  refine (abs_add_le _ _).trans ?_
  rw [abs_of_pos (by positivity : 0 < 6/(1+η^2)),abs_div,abs_of_pos hd,
    abs_mul,abs_mul,abs_of_pos (by norm_num : (0:ℝ)<4),abs_of_nonneg hη]
  exact le_of_eq (by ring)

theorem trial_rate_normalize (μ D e r : ℝ) (hm : 0 ≤ μ) (hd : 0 < D) :
    √(((1-e)*(2*√(μ/D)))^2-(2*r)^2) = 2*√((1-e)^2*μ/D-r^2) := by
  have t : ((1-e)*(2*√(μ/D)))^2-(2*r)^2 = 4*((1-e)^2*μ/D-r^2) := by
    rw [mul_pow, mul_pow, Real.sq_sqrt (div_nonneg hm hd.le)]
    ring
  rw [t,Real.sqrt_mul (by norm_num)]
  norm_num

