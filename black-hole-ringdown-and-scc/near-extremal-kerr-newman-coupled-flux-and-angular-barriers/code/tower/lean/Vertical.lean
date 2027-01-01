import EnvBarrier
namespace KN
open Real

theorem vertical_D (η d : ℝ) (hd : 0 < d) : 0 < η^2+d^2 := by positivity

theorem vertical_radius (η d : ℝ) (hd : 0 < d) (hu : d ≤ 1) :
    η^2+d^2 ≤ 1+η^2 := by nlinarith

theorem compact_range (η : ℝ) : 0 < 1/(1+η^2) ∧ 1/(1+η^2) ≤ 1 := by
  refine ⟨by positivity,?_⟩
  rw [div_le_iff₀ (by positivity)]
  nlinarith

theorem compact_identity (η d t : ℝ) (h : t*(1+η^2) = 1) :
    (η^2+d^2)*t^2 = t*(1-t)+d^2*t^2 := by
  linear_combination t*h

theorem compact_error (t d : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1) (hd : 0 < d) (hc : d ≤ 1/200) :
    d^2*t^2 ≤ 1/40000 := by
  have hh : d*t ≤ 1/200 := by nlinarith
  nlinarith [mul_nonneg hd.le ht]

theorem phase_frequency (w η d : ℝ) (hw : |w| ≤ 1/2) (hη : 0 ≤ η) (hd : 0 < d) :
    2*|w| *η/√(η^2+d^2) ≤ 1 := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith [show η ≤ √(η^2+d^2) from Real.le_sqrt_of_sq_le (by nlinarith)]

theorem phase_square (x y : ℝ) (hy : 0 ≤ y) (hu : y ≤ 1) :
    (3*x+y)^2 ≤ 2+18*x^2 := by
  nlinarith [sq_nonneg (3*x-y)]

theorem phase_ceiling (η d t w : ℝ) (hη : 0 ≤ η) (hd : 0 < d) (hc : d ≤ 1/200)
    (ht : t = 1/(1+η^2)) (hw : |w| ≤ 1/2) :
    (η^2+d^2)*(3*t+2*|w| *η/(η^2+d^2))^2 ≤ 2+18*(t*(1-t)+1/40000) := by
  have h0 := compact_range η
  rw [← ht] at h0
  have hp := h0.1
  have D := vertical_D η d hd
  have hs := Real.sq_sqrt D.le
  have hi : t*(1+η^2) = 1 := by rw [ht]; field_simp
  have h1 := phase_square (√(η^2+d^2)*t) (2*|w| *η/√(η^2+d^2))
     (by positivity) (phase_frequency w η d hw hη hd)
  have e : √(η^2+d^2)*(3*t+2*|w| *η/(η^2+d^2)) =
      3*(√(η^2+d^2)*t)+2*|w| *η/√(η^2+d^2) := by
    have hr := Real.sqrt_pos.mpr D
    field_simp
    nlinarith [congrArg (fun z => 2*|w| *η*z) hs]
  rw [← e,mul_pow,hs,mul_pow,hs,compact_identity _ _ _ hi] at h1
  linarith [compact_error t d hp.le h0.2 hd hc]

noncomputable def lowerMu (t : ℝ) := (999/100-8*t)*(399/100*(1+t))/4
noncomputable def upperPhase (t : ℝ) := 2+18*(t*(1-t)+1/40000)

theorem lower_positive (t : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1) : 0 < lowerMu t := by
  have : 0 < 999/100-8*t := by linarith
  unfold lowerMu
  positivity

theorem vertical_factors (s b t : ℝ) (hs : 6999/1000 ≤ s)
    (hb : 99994/100000 ≤ b) (hu : b ≤ 1) (ht : 0 ≤ t) :
    999/100-8*t ≤ s+3-8*b*t ∧ 399/100*(1+t) ≤ s-3+4*b*t := by
  constructor <;> nlinarith

theorem vertical_mu (s b t : ℝ) (hs : 6999/1000 ≤ s) (hb : 99994/100000 ≤ b)
    (hu : b ≤ 1) (ht : 0 ≤ t) (hv : t ≤ 1) :
    lowerMu t ≤ (s+3-8*b*t)*(s-3+4*b*t)/(4*b) := by
  obtain ⟨x,y⟩ := vertical_factors s b t hs hb hu ht
  have h := mul_le_mul x y (by positivity) (by linarith)
  have h0 := lower_positive t ht hv
  rw [le_div_iff₀ (by linarith : 0 < 4*b)]
  have k := mul_le_mul_of_nonneg_left hu h0.le
  unfold lowerMu at *
  linarith

theorem global_slack (t : ℝ) : upperPhase t < (1-86/1000)^2*lowerMu t := by
  unfold upperPhase lowerMu
  nlinarith [sq_nonneg (t-73/100)]

theorem end_slack (t : ℝ) (ht : 85/100 ≤ t) :
    upperPhase t < (1-137/1000)^2*lowerMu t := by
  unfold upperPhase lowerMu
  nlinarith [sq_nonneg (t-85/100)]

theorem v_numerator (a b : ℝ) (ha : a ≤ 107/20000) (hb : b ≤ 1+107/20000)
    (ha0 : 0 ≤ a) (hb0 : 0 ≤ b) :
    b^2*a*(44+6*b) ≤ 272/1000 := by
  have h := mul_le_mul (show b^2 ≤ (1+107/20000:ℝ)^2 by nlinarith) ha ha0 (by norm_num)
  have h' := mul_le_mul h (show 44+6*b ≤ (44+6*(1+107/20000):ℝ) by linarith) (by positivity) (by norm_num)
  linarith

theorem v_budget (s b t V : ℝ) (hs : 6999/1000 ≤ s) (hb : 0 ≤ b) (hu : b ≤ 1)
    (ht : 0 ≤ t) (hv : t ≤ 1) (hn : V ≤ 272/1000) :
    V ≤ 137/1000*min (s+3-8*b*t) (s-3+8*b*t) := by
  have h : 1999/1000 ≤ min (s+3-8*b*t) (s-3+8*b*t) :=
    le_min (by nlinarith) (by nlinarith)
  linarith

theorem v_middle (s b t V : ℝ) (hs : 6999/1000 ≤ s) (hb : 0 ≤ b) (hu : b ≤ 1)
    (ht : 0 ≤ t) (hv : t ≤ 85/100) (hn : V ≤ 272/1000) :
    V ≤ 86/1000*min (s+3-8*b*t) (s-3+8*b*t) := by
  have h : 3199/1000 ≤ min (s+3-8*b*t) (s-3+8*b*t) :=
    le_min (by nlinarith) (by nlinarith)
  linarith

theorem u_budget (s b t U : ℝ) (hs : 6999/1000 ≤ s) (hb : 0 ≤ b) (hu : b ≤ 1)
    (ht : 0 ≤ t) (hv : t ≤ 1) (hn : U ≤ 22/100) :
    U ≤ 86/1000*min (s-3+4*b*t) (s+3-4*b*t) := by
  have h : 3999/1000 ≤ min (s-3+4*b*t) (s+3-4*b*t) :=
    le_min (by nlinarith) (by nlinarith)
  linarith

theorem phase_gap (t e μ : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1) (hm : lowerMu t ≤ μ)
    (he : e ≤ 137/1000) (he' : t ≤ 85/100 → e ≤ 86/1000) :
    upperPhase t < (1-e)^2*μ := by
  have h0 := lower_positive t ht hu
  rcases le_total t (85/100) with h|h
  · exact (global_slack t).trans_le (mul_le_mul (by nlinarith [he' h]) hm h0.le (sq_nonneg _))
  · exact (end_slack t h).trans_le (mul_le_mul (by nlinarith) hm h0.le (sq_nonneg _))

theorem no_turning (η d w s b e : ℝ) (hη : 0 ≤ η) (hd : 0 < d) (hc : d ≤ 1/200)
    (hw : |w| ≤ 1/2) (hs : 6999/1000 ≤ s) (hb : 99994/100000 ≤ b) (hu : b ≤ 1)
    (he : e ≤ 137/1000) (he' : 1/(1+η^2) ≤ 85/100 → e ≤ 86/1000) :
    let t := 1/(1+η^2)
    let μ := (s+3-8*b*t)*(s-3+4*b*t)/(4*b)
    0 < (1-e)^2*μ/(η^2+d^2) - (3*t+2*|w| *η/(η^2+d^2))^2 := by
  obtain ⟨x,y⟩ := compact_range η
  have hm := vertical_mu s b _ hs hb hu x.le y
  have hg := phase_gap _ e _ x.le y hm he he'
  have ht := phase_ceiling η d _ w hη hd hc rfl hw
  dsimp only
  rw [sub_pos,lt_div_iff₀ (vertical_D η d hd),mul_comm]
  exact ht.trans_lt hg
end KN
