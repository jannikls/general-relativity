import Mathlib
open Real
namespace Radiation
noncomputable section
set_option maxHeartbeats 800000
def occ (g x : ℝ) := g/(exp x-1)
def rate (n x : ℝ) := (1+n)*log (1+n)-n*log n-x*n
def mismatch (b c u v : ℝ) := (b-c,b*u-c*v)
def speed (a r : ℝ) := a*(1-r^2)/(r^2+a^2)
def weight (M a : ℝ) := 2*π*|a|/√(M^2-a^2)
variable {n x g a M b c u v y : ℝ}

theorem emission_balance (hx : x ≠ 0) : occ g x * (exp x-1) = g := by
  apply div_mul_cancel₀
  simpa [sub_eq_zero] using hx

theorem emission_iff : 0 < occ g x ↔ 0 < g*x := by
  unfold occ
  rw [div_pos_iff, mul_pos_iff]
  simp [sub_pos, sub_neg]

theorem mode_identity (n x : ℝ) :
    rate n x - log (1+n) = n*(log (1+n)-log n-x) := by
  unfold rate
  ring

theorem log_ratio (hn : 0 < n) : log (1+n)-log n = log ((1+n)/n) :=
  (log_div (by positivity) hn.ne').symm

theorem mode_iff (hn : 0 < n) :
    log (1+n) ≤ rate n x ↔ n*(exp x-1) ≤ 1 := by
  rw [← sub_nonneg, mode_identity, mul_nonneg_iff_of_pos_left hn, sub_nonneg,
    log_ratio hn, le_log_iff_exp_le (by positivity), le_div_iff₀ hn]
  constructor <;> intro h <;> linarith

theorem saturation (hn : 0 < n) :
    rate n x = log (1+n) ↔ n*(exp x-1) = 1 := by
  rw [← sub_eq_zero, mode_identity, mul_eq_zero, or_iff_right hn.ne', sub_eq_zero,
      log_ratio hn, ← exp_eq_exp, exp_log (by positivity), div_eq_iff hn.ne']
  constructor <;> intro h <;> linarith

theorem greybody_bound (h : 0 < g*x) (hg : g ≤ 1) :
    log (1+occ g x) ≤ rate (occ g x) x ∧
    (rate (occ g x) x = log (1+occ g x) ↔ g = 1) := by
  have hx : x ≠ 0 := right_ne_zero_of_mul h.ne'
  have hn := emission_iff.mpr h
  rw [mode_iff hn, saturation hn, emission_balance hx]
  exact ⟨hg,Iff.rfl⟩

theorem strict_gain (hn : 0 < n) (hx : x ≤ 0) :
    log (1+n)+|x| * n < rate n x := by
  rw [abs_of_nonpos hx]
  have h := log_lt_log hn (show n < 1+n by linarith)
  nlinarith [mode_identity n x, mul_pos hn (sub_pos.mpr h)]

theorem radiating_pos (h : 0 < g*x) (hg : g ≤ 1) : 0 < rate (occ g x) x := by
  apply lt_of_lt_of_le _ (greybody_bound h hg).1
  apply log_pos
  exact lt_add_of_pos_right _ (emission_iff.mpr h)

theorem no_radiation (x : ℝ) : rate 0 x = 0 := by simp [rate]

theorem threshold (hn : 0 < n) : log (1+n) < rate n 0 := by
  simpa using strict_gain hn (le_refl (0:ℝ))

theorem perfect_absorber (hx : 0 < x) : rate (occ 1 x) x = log (1+occ 1 x) :=
  (greybody_bound (by simpa using hx : 0 < 1*x) le_rfl).2.mpr rfl

theorem balance_of_two (b c u v w m : ℝ) :
    b*(w-m*u)-c*(w-m*v) = (b-c)*w-m*(b*u-c*v) := by ring

theorem probes (h : 0 < b) (h1 : b*x = c*x) (hx : x ≠ 0)
    (h2 : b*(y-u) = c*(y-v)) : b=c ∧ u=v := by
  have t := mul_right_cancel₀ hx h1
  rw [← t] at h2
  exact ⟨t,by linarith [mul_left_cancel₀ h.ne' h2]⟩

theorem force_zero (hb : 0 < b) :
    mismatch b c u v = (0,0) ↔ b=c ∧ u=v := by
  simp only [mismatch, Prod.mk.injEq, sub_eq_zero]
  constructor
  · rintro ⟨rfl,h⟩
    exact ⟨rfl,mul_left_cancel₀ hb.ne' h⟩
  · rintro ⟨rfl,rfl⟩
    exact ⟨rfl,rfl⟩

theorem frame_change (b c u v t : ℝ) :
    mismatch b c (u-t) (v-t) = (b-c,(b*u-c*v)-t*(b-c)) := by
  unfold mismatch
  congr 1
  ring

theorem gap_identity (hx : 0 < x) (hy : 0 < y) :
    speed a x-speed a y = a*(1+a^2)*(y-x)*(y+x)/((x^2+a^2)*(y^2+a^2)) := by
  unfold speed
  field_simp
  ring

theorem no_match (ha : a ≠ 0) (hx : 0 < x) (hy : x < y) (hb : 0 < b) :
    mismatch b c (speed a x) (speed a y) ≠ (0,0) := by
  intro h
  have z := sub_eq_zero.mpr ((force_zero hb).mp h).2
  rw [gap_identity hx (hx.trans hy)] at z
  have hg := sub_pos.mpr hy
  have hp := hx.trans hy
  exact (by positivity : a*(1+a^2)*(y-x)*(y+x)/((x^2+a^2)*(y^2+a^2)) ≠ 0) z

theorem gradient (b c u v dM dJ : ℝ) :
    b*(dM-u*dJ)-c*(dM-v*dJ) = (mismatch b c u v).1*dM-(mismatch b c u v).2*dJ := by
  unfold mismatch
  simp only
  ring

theorem margin (ha : |a| < M) : 0 < M^2-a^2 := by
  have h := abs_nonneg a
  nlinarith [sq_abs a]

theorem ratio_kerr (ha : |a| < M) :
    let r := M+√(M^2-a^2)
    2*π*|a/(r^2+a^2)|/(√(M^2-a^2)/(r^2+a^2)) = weight M a := by
  have hm := lt_of_le_of_lt (abs_nonneg a) ha
  have ht := sqrt_pos.mpr (margin ha)
  dsimp only [weight]
  rw [abs_div, abs_of_pos (by positivity : 0 < (M+√(M^2-a^2))^2+a^2)]
  field_simp

theorem weight_pos (ha : |a| < M) (h : a ≠ 0) : 0 < weight M a :=
  div_pos (by positivity) (sqrt_pos.mpr (margin ha))

theorem lambda_range (ha : |a| < M) (h : a ≠ 0) :
    0 < exp (-weight M a) ∧ exp (-weight M a) < 1 :=
  ⟨exp_pos _, exp_lt_one_iff.mpr (neg_lt_zero.mpr (weight_pos ha h))⟩

theorem lambda_reflection (M a : ℝ) : weight M (-a) = weight M a := by
  simp [weight]

theorem half_lattice (b : ℝ) : exp (-b/2)^2 = exp (-b) := by
  rw [pow_two, ← exp_add]
  congr 1
  ring

theorem angle_return (hb : 0 < b) (k : ℤ) :
    b*x=2*π*k ↔ x=2*π*k/b := by
  rw [eq_div_iff hb.ne', mul_comm b]

theorem charge_step (b : ℝ) (k : ℤ) : exp (-b*k) = exp (-b)^k := by
  conv_rhs => rw [← exp_log (by positivity : 0 < exp (-b)^k), Real.log_zpow,log_exp,mul_comm]

theorem entropy_spin (hM : 0 < M) (ha : |a| < M) :
    (M^4-(a*M)^2) = M^2*(M^2-a^2) ∧ 0 < M^4-(a*M)^2 := by
  have eq : M^4-(a*M)^2 = M^2*(M^2-a^2) := by ring
  exact ⟨eq,eq.symm ▸ mul_pos (pow_pos hM 2) (margin ha)⟩

theorem signed_bose (hx : x ≠ 0) : 1/(exp (-x)-1) = -1-1/(exp x-1) := by
  have h : exp x-1 ≠ 0 := by simpa [sub_eq_zero] using hx
  have h' : 1-exp x ≠ 0 := by exact sub_ne_zero.mpr (Ne.symm (by simpa using hx))
  rw [exp_neg, inv_eq_one_div, div_sub_one (exp_pos x).ne']
  field_simp
  ring

theorem monotone_current (hx : 0 < x) (hy : x < y) :
    0 < 1/(exp x-1)-1/(exp y-1) :=
  sub_pos.mpr (one_div_lt_one_div_of_lt (sub_pos.mpr (one_lt_exp_iff.mpr hx))
    (sub_lt_sub_right (exp_lt_exp.mpr hy) 1))

theorem strict_clausius (hy : 0 < y) (h : 0 < g*x) (hne : x ≠ y) :
    0 < (y-x)*(g*(1/(exp x-1)-1/(exp y-1))) := by
  rcases mul_pos_iff.mp h with ⟨hg,hx⟩|⟨hg,hx⟩
  · rcases lt_or_gt_of_ne hne with z|z
    · exact mul_pos (sub_pos.mpr z) (mul_pos hg (monotone_current hx z))
    · have h' := monotone_current hy z
      exact mul_pos_of_neg_of_neg (sub_neg.mpr z) (mul_neg_of_pos_of_neg hg (by linarith))
  · have u := one_div_neg.mpr (sub_neg.mpr (exp_lt_one_iff.mpr hx))
    have v := one_div_pos.mpr (sub_pos.mpr (one_lt_exp_iff.mpr hy))
    exact mul_pos (by linarith) (mul_pos_of_neg_of_neg hg (by linarith))

theorem rotor_square (b c j : ℝ) (hb : 0 < b) :
    -b*j^2+c*j = c^2/(4*b)-b*(j-c/(2*b))^2 := by field_simp; ring

theorem paired_trace (x : ℝ) : 2 ≤ exp x + exp (-x) := by
  linarith [add_one_le_exp x,add_one_le_exp (-x)]

theorem rotating_spin (b u : ℝ) (k : ℤ) :
    exp (b*u*k)*exp (b*u*(-k:ℤ)) = 1 := by
  rw [← exp_add]
  simp

end
end Radiation
