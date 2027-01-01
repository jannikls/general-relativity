import EnvBarrier
namespace KN
open EnvBarrier Real
noncomputable def err (d : ℝ) := d^2 * (1+log (1/d))
def Gap (d : ℝ) : Prop := 0 < d ∧ d ≤ 1/200
noncomputable def Window := Set.Icc (17/20:ℝ) (107/100)
def Envelope (d C : ℝ) (p e : ℝ → ℝ) : Prop :=
  ∀ a ∈ Window, |p a - P a - d*P1 a| ≤ C*err d ∧ |e a - Q a - d*Q1 a| ≤ C*err d

theorem exp_sixteen : (200:ℝ)^3 < exp 16 := by
  have t := pow_le_pow_left₀ (by norm_num) Real.exp_one_gt_d9.le 16
  have h : exp 16 = exp 1 ^ 16 := by simp
  rw [h]
  exact lt_of_lt_of_le (by norm_num) t

theorem log_two_hundred : log 200 < 16/3 := by
  have h : exp (3*log 200) = (200:ℝ)^3 := by
    simpa [Real.exp_log (by norm_num : (0:ℝ)<200)] using Real.exp_natCast_mul 3 (log 200)
  have := Real.exp_lt_exp.mp (h.trans_lt exp_sixteen)
  linarith

theorem err_pos (d : ℝ) (h : Gap d) : 0 < err d := by
  have hd := h.1
  have h1 : 1 ≤ 1/d := by rw [le_div_iff₀ hd]; linarith [h.2]
  have h2 := Real.log_nonneg h1
  unfold err
  positivity

theorem log_tangent (d : ℝ) (hd : 0 < d) :
    d*(1+log (1/d)) ≤ 1/200+d*log 200 := by
  have t := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos
     (show 0 < (1/200)/d by positivity)) hd.le
  have eq : log (1/d) = log ((1/200)/d) + log 200 := by
    rw [← Real.log_mul (by positivity) (by norm_num)]
    congr 1
    field_simp
  have e : d*((1/200)/d) = 1/200 := by field_simp
  rw [eq]
  linarith

theorem err_linear (d : ℝ) (h : Gap d) : err d ≤ 317/10000*d := by
  have t := log_tangent d h.1
  have t2 := mul_le_mul_of_nonneg_left log_two_hundred.le h.1.le
  have k : d*(1+log (1/d)) ≤ 317/10000 := by linarith [h.2]
  unfold err
  linarith [mul_le_mul_of_nonneg_left k h.1.le]

theorem env_mono (d C B : ℝ) (p e : ℝ → ℝ) (hd : Gap d) (h : C ≤ B)
    (H : Envelope d C p e) : Envelope d B p e := by
  intro a ha
  have t := mul_le_mul_of_nonneg_right h (err_pos d hd).le
  exact ⟨(H a ha).1.trans t,(H a ha).2.trans t⟩

theorem hundred_implies (d : ℝ) (p e : ℝ → ℝ) (hd : Gap d)
    (H : Envelope d 100 p e) : Envelope d 190 p e :=
  env_mono d _ _ p e hd (by norm_num) H

theorem err_budget (d : ℝ) (hd : Gap d) : 190*err d ≤ 6023/1000*d := by
  linarith [err_linear d hd]

theorem env_pole_right (p e : ℝ → ℝ) (d a : ℝ) (hd : Gap d)
    (H : Envelope d 190 p e) (ha : a ∈ Window) (hr : 49/50 ≤ a) : 0 < p a :=
  relaxed_pole d a _ _ hd.1 hd.2 hr (err_linear d hd) (H a ha).1

theorem env_eq_left (p e : ℝ → ℝ) (d a : ℝ) (hd : Gap d)
    (H : Envelope d 190 p e) (ha : a ∈ Window) (hl : a ≤ 49/50) : e a < 0 :=
  relaxed_equator d a _ _ hd.1 hd.2 ha.1 hl (err_linear d hd) (H a ha).2

theorem env_bipolar (p e : ℝ → ℝ) (d : ℝ) (hd : Gap d)
    (H : Envelope d 190 p e) : 0 < p (49/50) ∧ e (49/50) < 0 :=
  ⟨env_pole_right p e d _ hd H (by norm_num [Window]) le_rfl,
   env_eq_left p e d _ hd H (by norm_num [Window]) le_rfl⟩

theorem env_zero_pole (p e : ℝ → ℝ) (d a : ℝ) (hd : Gap d) (H : Envelope d 190 p e)
    (ha : a ∈ Window) (hz : p a = 0) : a < 49/50 := by
  by_contra! h
  exact (env_pole_right p e d a hd H ha h).ne hz.symm

theorem env_zero_eq (p e : ℝ → ℝ) (d a : ℝ) (hd : Gap d) (H : Envelope d 190 p e)
    (ha : a ∈ Window) (hz : e a = 0) : 49/50 < a := by
  by_contra! h
  exact (env_eq_left p e d a hd H ha h).ne hz

theorem env_order (p e : ℝ → ℝ) (d a b : ℝ) (hd : Gap d) (H : Envelope d 190 p e)
    (ha : a ∈ Window) (hb : b ∈ Window) (hp : p a = 0) (he : e b = 0) : a < b :=
  (env_zero_pole p e d a hd H ha hp).trans (env_zero_eq p e d b hd H hb he)

theorem env_endpoint_pole (d g : ℝ) (hd : Gap d)
    (h : |g-P (17/20)-d*P1 (17/20)| ≤ 190*err d) : g < -6/100 := by
  have h1 := (abs_le.mp h).2
  norm_num [P,P1] at h1
  linarith [hd.1,err_budget d hd]

theorem env_endpoint_eq (d g : ℝ) (hd : Gap d)
    (h : |g-Q (107/100)-d*Q1 (107/100)| ≤ 190*err d) : 6/10000 < g := by
  have h1 := (abs_le.mp h).1
  norm_num [Q,Q1] at h1
  linarith [hd.2,err_budget d hd]

theorem env_flips (p e : ℝ → ℝ) (d : ℝ) (hd : Gap d)
    (H : Envelope d 190 p e) (cp : ContinuousOn p Window) (ce : ContinuousOn e Window) :
    (∃ a ∈ Set.Ioo (17/20:ℝ) (49/50), p a = 0) ∧ ∃ b ∈ Set.Ioo (49/50:ℝ) (107/100), e b = 0 := by
  obtain ⟨hp,he⟩ := env_bipolar p e d hd H
  have h1 := env_endpoint_pole d _ hd (H (17/20) (by norm_num [Window])).1
  have h2 := env_endpoint_eq d _ hd (H (107/100) (by norm_num [Window])).2
  unfold Window at cp ce
  constructor
  · exact intermediate_value_Ioo (by norm_num) (cp.mono (Set.Icc_subset_Icc le_rfl (by norm_num)))
      ⟨by linarith,hp⟩
  · exact intermediate_value_Ioo (by norm_num) (ce.mono (Set.Icc_subset_Icc (by norm_num) le_rfl))
      ⟨he,by linarith⟩

theorem weak_point_pole (g : ℝ) (h : |g-P (117/125)| ≤ 3/100) : 67/10000 < g := by
  have t := (abs_le.mp h).1
  norm_num [P] at t
  linarith

theorem weak_point_eq (g : ℝ) (h : |g-Q (117/125)| ≤ 3/100) : g < -73/10000 := by
  have t := (abs_le.mp h).2
  norm_num [Q] at t
  linarith

theorem weak_point (p e : ℝ) (hp : |p-P (117/125)| ≤ 3/100) (he : |e-Q (117/125)| ≤ 3/100) :
    0 < p ∧ e < 0 := by
  constructor <;> linarith [weak_point_pole p hp,weak_point_eq e he]

theorem weak_pole_right (p e : ℝ → ℝ) (H : Weak p e) (a : ℝ) (ha : a ∈ Window)
    (hr : 936/1000 ≤ a) : 0 < p a := by
  linarith [P_weak a hr,(abs_le.mp (H a ha.1 ha.2).1).1]

theorem weak_eq_left (p e : ℝ → ℝ) (H : Weak p e) (a : ℝ) (ha : a ∈ Window)
    (hl : a ≤ 936/1000) : e a < 0 := by
  linarith [Q_weak a ha.1 hl,(abs_le.mp (H a ha.1 ha.2).2).2]

theorem power_to_weak (p e : ℝ → ℝ) (C d δ : ℝ) (hc : 0 < C) (hd : 0 ≤ d)
    (ht : 0 < δ) (hg : d ≤ (3/(100*C))^(1/δ))
    (h : ∀ a ∈ Window, |p a-P a| ≤ C*d^δ ∧ |e a-Q a| ≤ C*d^δ) : Weak p e := by
  intro a ha hb
  have t := explicit_d0 C d δ hc hd ht hg
  exact ⟨(h a ⟨ha,hb⟩).1.trans t,(h a ⟨ha,hb⟩).2.trans t⟩

theorem weak_overreach : ∃ g : ℝ, |g-P (117/125)| ≤ 37/1000 ∧ g ≤ 0 := by
  exact ⟨0, by norm_num [P], le_rfl⟩

theorem env_not_weak : |P (49/50)+(1/200)*P1 (49/50)-P (49/50)| > 3/100 := by
  norm_num [P,P1]
end KN
