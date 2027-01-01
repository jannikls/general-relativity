import Vertical
import Bounds

namespace KN
open Real

noncomputable def vh (s b t : ℝ) := min (s+3-8*b*t) (s-3+8*b*t)
noncomputable def uk (s b t : ℝ) := min (s-3+4*b*t) (s+3-4*b*t)
noncomputable def Vnum (Q a w t : ℝ) :=
  (1+a)^2*a*(2*Q*(|w|+3*(1+a)*√t)+40*(Q^2*t)+3*√t)
noncomputable def Unum (Q a w t : ℝ) :=
  (1+a)^2*a*(2*Q*(|w|+3*(1+a)*√t)+20*(Q^2*t)+12*(Q^2*√t))
noncomputable def verticalLoss (s Q a w t : ℝ) :=
  max (Vnum Q a w t/vh s (Q^2) t) (Unum Q a w t/uk s (Q^2) t)

theorem loss_denominators (s b t : ℝ) (hs : 6999/1000 ≤ s)
    (hb : 0 ≤ b) (hu : b ≤ 1) (ht : 0 ≤ t) (hv : t ≤ 1) :
    0 < vh s b t ∧ 0 < uk s b t := by
  have hh : b*t ≤ 1 := by nlinarith
  have hh' := mul_nonneg hb ht
  unfold vh uk
  exact ⟨lt_min (by linarith) (by linarith),lt_min (by linarith) (by linarith)⟩

theorem unit_sqrt (t : ℝ) (h : t ≤ 1) : √t ≤ 1 :=
  Real.sqrt_le_iff.mpr ⟨by norm_num,by linarith⟩

theorem tau_ceiling (Q a w t : ℝ) (hq : Q ≤ 1) (ha : 0 ≤ a)
    (hw : |w| ≤ 1/2) (ht : t ≤ 1) :
    2*Q*(|w|+3*(1+a)*√t) ≤ 1+6*(1+a) := by
  have hh := mul_le_mul_of_nonneg_right hq
    (by positivity : 0 ≤ |w|+3*(1+a)*√t)
  have he := mul_le_mul_of_nonneg_left (unit_sqrt _ ht) (by linarith : 0 ≤ 1+a)
  linarith

theorem v_full_bound (Q a w t : ℝ) (hq : Q ≤ 1) (hb : Q^2 ≤ 1)
    (ha : 0 ≤ a) (hc : a ≤ 107/20000) (hw : |w| ≤ 1/2) (ht : t ≤ 1) :
    Vnum Q a w t ≤ 272/1000 := by
  refine le_trans ?_ (v_numerator a (1+a) hc (by linarith) ha (by linarith))
  unfold Vnum
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  have hg := mul_le_mul_of_nonneg_left ht (sq_nonneg Q)
  linarith [tau_ceiling Q a w t hq ha hw ht,unit_sqrt t ht]

theorem u_full_bound (Q a w t : ℝ) (hq : Q ≤ 1) (hb : Q^2 ≤ 1)
    (ha : 0 ≤ a) (hc : a ≤ 107/20000) (hw : |w| ≤ 1/2) (ht : t ≤ 1) :
    Unum Q a w t ≤ 22/100 := by
  have hg := mul_le_mul_of_nonneg_left ht (sq_nonneg Q)
  have hg' := mul_le_mul_of_nonneg_left (unit_sqrt _ ht) (sq_nonneg Q)
  have h : (1+a)^2*a ≤ (1+107/20000:ℝ)^2*(107/20000) :=
    mul_le_mul (by nlinarith) hc ha (by positivity)
  unfold Unum
  refine le_trans (b := (1+a)^2*a*40) ?_ (by linarith)
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  linarith [tau_ceiling Q a w t hq ha hw ht]

theorem actual_vertical_budget (s Q a w t : ℝ) (hs : 6999/1000 ≤ s)
    (hb : Q^2 ≤ 1) (ha : 0 ≤ a) (hc : a ≤ 107/20000) (hw : |w| ≤ 1/2)
    (ht : 0 ≤ t) (hv : t ≤ 1) :
    verticalLoss s Q a w t ≤ 137/1000 ∧
    (t ≤ 85/100 → verticalLoss s Q a w t ≤ 86/1000) := by
  have hq : Q ≤ 1 := by nlinarith
  have hV := v_full_bound Q a w t hq hb ha hc hw hv
  have hU := u_full_bound Q a w t hq hb ha hc hw hv
  obtain ⟨dh,dk⟩ := loss_denominators s _ t hs (sq_nonneg Q) hb ht hv
  have hk := (div_le_iff₀ dk).mpr (u_budget s _ t _ hs (sq_nonneg Q) hb ht hv hU)
  unfold verticalLoss
  constructor
  · exact max_le ((div_le_iff₀ dh).mpr (v_budget s _ t _ hs (sq_nonneg Q) hb ht hv hV))
      (hk.trans (by norm_num))
  · intro hm
    exact max_le ((div_le_iff₀ dh).mpr (v_middle s _ t _ hs (sq_nonneg Q) hb ht hm hV)) hk

theorem vertical_box (η d w α Q l : ℝ) (hη : 0 ≤ η) (hd : 0 < d) (hc : d ≤ 1/200)
    (hw : |w| ≤ 1/2) (hα : 0 ≤ α) (hα' : α ≤ 107/100)
    (hq : Q^2 = 1-d^2-(α*d)^2) (hl : 3 ≤ l) :
    let t := 1/(1+η^2)
    let s := √(9+4*Q^2*((l-1)*(l+2)))
    let e := verticalLoss s Q (α*d) w t
    let μ := (s+3-8*Q^2*t)*(s-3+4*Q^2*t)/(4*Q^2)
    0 < (1-e)^2*μ/(η^2+d^2) - (3*t+2*|w| *η/(η^2+d^2))^2 := by
  have ha := mul_nonneg hα hd.le
  have hA := spin_cap d α hd.le hc hα'
  obtain ⟨h0,h1⟩ := charge_sq _ _ ha hA hd.le hc
  have hb : 99994/100000 ≤ Q^2 := by linarith
  have hu : Q^2 ≤ 1 := by linarith
  have hs := s_high Q l hb hl
  obtain ⟨ht,hv⟩ := compact_range η
  obtain ⟨he,he'⟩ := actual_vertical_budget _ _ _ _ _ hs hu ha hA hw ht.le hv
  exact no_turning _ _ _ _ _ _ hη hd hc hw hs hb hu he he'

theorem real_normalized (s b t V U : ℝ) (hs : 6999/1000 ≤ s)
    (hb : 0 ≤ b) (hu : b ≤ 1) (ht : 0 ≤ t) (hv : t ≤ 1)
    (hV : V ≤ 107/20000*((1+107/20000)*s+49))
    (hU : U ≤ 107/20000*((1+107/20000)*s+38)) :
    max (V/vh s b t) (U/uk s b t) < 15/100 := by
  obtain ⟨dh,dk⟩ := loss_denominators _ _ _ hs hb hu ht hv
  obtain ⟨_,x,y⟩ := channel_ranges s (b*t) hs (mul_nonneg hb ht) (by nlinarith)
  rw [← mul_assoc] at x y
  unfold vh at dh
  unfold uk at dk
  unfold vh uk
  rw [max_lt_iff,div_lt_iff₀ dh,div_lt_iff₀ dk]
  constructor <;> linarith [high_v s hs,high_u s hs]

theorem real_box (s Q a w t : ℝ) (hs : 6999/1000 ≤ s) (hq : 0 ≤ Q)
    (hu : Q ≤ 1) (ht : 0 ≤ t) (hv : t ≤ 1) (_ha : 0 ≤ a) (hc : a ≤ 107/20000)
    (hw : 2*Q*|w| ≤ (1+a)*s) :
    max (a*(2*Q*(|w|+3*t)+40*(Q^2*t^2)+3*t)/vh s (Q^2) t)
      (a*(2*Q*(|w|+3*t)+20*(Q^2*t^2)+12*(Q^2*t))/uk s (Q^2) t) < 15/100 := by
  have hb : Q^2 ≤ 1 := by nlinarith
  have hg := mul_le_mul_of_nonneg_left hv (sq_nonneg Q)
  have hg' := mul_le_mul_of_nonneg_left (show t^2 ≤ 1 by nlinarith) (sq_nonneg Q)
  have hx : Q*t ≤ 1 := by nlinarith
  have hw' := mul_le_mul_of_nonneg_right hc (show 0 ≤ s by linarith)
  apply real_normalized s _ _ _ _ hs (sq_nonneg Q) hb ht hv
  · exact mul_le_mul hc (by linarith) (by positivity) (by norm_num)
  · exact mul_le_mul hc (by linarith) (by positivity) (by norm_num)
end KN
