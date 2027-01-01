import Slopes
namespace Window
open KNRem Drift Real
set_option maxHeartbeats 1400000
noncomputable def L : ℝ := 17/20
noncomputable def U : ℝ := 107/100
noncomputable def ray (l : ℝ) := sqrt (l^2/(1-l^2))
noncomputable def polar (y : ℝ) := -59/5544 - 2239/22680*y - 1271/5670*y^2 + 1/90*y^3 + 328/945*y^4 + 59/324*y^5
noncomputable def equat (y : ℝ) := -59/5544 - 611/11340*y - 1829/22680*y^2 + 1/180*y^3 + 701/7560*y^4 + 211/4536*y^5
noncomputable def polar1 (y : ℝ) := -1019/2772 - 9487/2268*y - 34933/2835*y^2 - 2381/270*y^3 + 3256/945*y^4 + 1031/810*y^5
noncomputable def equat1 (y : ℝ) := -1019/2772 - 4945/2268*y - 9833/2268*y^2 - 269/108*y^3 + 689/756*y^4 + 3679/11340*y^5

theorem toP (a : ℝ) : P a = polar (a^2) := by unfold P F0 F2 polar; ring
theorem toQ (a : ℝ) : Q a = equat (a^2) := by unfold Q F0 F2 equat; ring
theorem toP1 (a : ℝ) : P1 a = polar1 (a^2) := by unfold P1 E0 E2 polar1; ring
theorem toQ1 (a : ℝ) : Q1 a = equat1 (a^2) := by unfold Q1 E0 E2 equat1; ring

theorem powers (v : ℝ) (hv : 0 ≤ v) (hu : v ≤ 1/2) :
    0 ≤ v^2 ∧ v^2 ≤ v/2 ∧ 0 ≤ v^3 ∧ v^3 ≤ v/4 ∧
    0 ≤ v^4 ∧ v^4 ≤ v/8 ∧ 0 ≤ v^5 ∧ v^5 ≤ v/16 := by
  have b2 : v^2 ≤ v/2 := by nlinarith
  have b3 : v^3 ≤ v/4 := by nlinarith [mul_le_mul_of_nonneg_right b2 hv]
  have b4 : v^4 ≤ v/8 := by nlinarith [mul_le_mul_of_nonneg_right b3 hv]
  have b5 : v^5 ≤ v/16 := by nlinarith [mul_le_mul_of_nonneg_right b4 hv]
  exact ⟨sq_nonneg _, b2, by positivity, b3, by positivity, b4, by positivity, b5⟩

theorem first_lower (a : ℝ) (hl : 17/20 ≤ a) (hu : a ≤ 107/100) :
    -(2612/100) < P1 a ∧ -(1009/100) < Q1 a := by
  let v : ℝ := (107/100)^2-a^2
  have hv : 0 ≤ v := by unfold v; nlinarith
  have hv' : v ≤ 1/2 := by unfold v; nlinarith
  have ha : a^2 = (107/100)^2-v := by unfold v; ring
  obtain ⟨h2,u2,h3,u3,h4,u4,h5,u5⟩ := powers v hv hv'
  rw [toP1,toQ1,ha]
  unfold polar1 equat1
  constructor <;> linarith only [hv,h2,u2,h3,u3,h4,u4,h5,u5]

theorem first_upper (a : ℝ) (hl : 17/20 ≤ a) (hu : a ≤ 107/100) :
    P1 a < -(1195/100) ∧ Q1 a < -(483/100) := by
  obtain ⟨v,hv,ha⟩ := sq_shift a (17/20) (by norm_num) hl
  have hv' : v ≤ 1/2 := by nlinarith
  obtain ⟨h2,u2,h3,u3,h4,u4,h5,u5⟩ := powers v hv hv'
  rw [toP1,toQ1,ha]
  unfold polar1 equat1
  constructor <;> linarith only [hv,h2,u2,h3,u3,h4,u4,h5,u5]

variable {gp ge : ℝ → ℝ → ℝ}

theorem signed (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (hu : d ≤ 1/200)
    (hl : 17/20 ≤ a) (hr : a ≤ 107/100) :
    -(2932/100)*d < gp d a - P a ∧ gp d a - P a < -(875/100)*d ∧
    -(1329/100)*d < ge d a - Q a ∧ ge d a - Q a < -(163/100)*d := by
  obtain ⟨p,q⟩ := H d a hd hu hl hr
  rw [abs_le] at p q
  obtain ⟨p1,q1⟩ := first_lower a hl hr
  obtain ⟨p2,q2⟩ := first_upper a hl hr
  have k := err_linear d hd hu
  have pl := mul_lt_mul_of_pos_left p1 hd
  have pu := mul_lt_mul_of_pos_left p2 hd
  have ql := mul_lt_mul_of_pos_left q1 hd
  have qu := mul_lt_mul_of_pos_left q2 hd
  refine ⟨?_,?_,?_,?_⟩ <;> linarith

theorem uniform (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (hu : d ≤ 1/200)
    (hl : 17/20 ≤ a) (hr : a ≤ 107/100) :
    |gp d a - P a| < 2932/100*d ∧ |ge d a - Q a| < 1329/100*d := by
  obtain ⟨b,c,e,f⟩ := signed H d a hd hu hl hr
  constructor <;> rw [abs_lt] <;> constructor <;> linarith

theorem sharp_order (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (hu : d ≤ 1/200)
    (hl : 17/20 ≤ a) (hr : a ≤ 107/100) :
    8*d < |gp d a - P a| ∧ d < |ge d a - Q a| := by
  obtain ⟨b,c,e,f⟩ := signed H d a hd hu hl hr
  constructor <;> apply lt_of_lt_of_le _ (neg_le_abs _) <;> linarith

theorem upward_pole (H : Env gp ge) (d a r : ℝ) (hd : 0 < d) (hu : d ≤ 1/200)
    (hl : 17/20 ≤ a) (hr : a ≤ 107/100) (h : gp d a = 0)
    (hr0 : 0 < r) (hz : P r = 0) : r < a := by
  have hp := (signed H d a hd hu hl hr).2.1
  have hpa : 0 < P a := by linarith
  rcases lt_trichotomy r a with lt | eq | gt
  · exact lt
  · rw [eq] at hz; linarith
  · have hh := pole_comparison a r (by linarith) gt
    rw [hz] at hh
    nlinarith [mul_pos hpa (pow_pos hr0 4)]

theorem upward_equator (H : Env gp ge) (d a r : ℝ) (hd : 0 < d) (hu : d ≤ 1/200)
    (hl : 17/20 ≤ a) (hr : a ≤ 107/100) (h : ge d a = 0)
    (hr0 : 0 < r) (hz : Q r = 0) : r < a := by
  have hp := (signed H d a hd hu hl hr).2.2.2
  have hpa : 0 < Q a := by linarith
  rcases lt_trichotomy r a with lt | eq | gt
  · exact lt
  · rw [eq] at hz; linarith
  · have hh := equator_comparison a r (by linarith) gt
    rw [hz] at hh
    nlinarith [mul_pos hpa (pow_pos hr0 4)]

theorem ray69 : (ray (69/100))^2 = 4761/5239 := by
  unfold ray
  rw [Real.sq_sqrt (by norm_num)]
  norm_num

theorem ray69_window : 17/20 ≤ ray (69/100) ∧ ray (69/100) ≤ 107/100 := by
  have h : 0 ≤ ray (69/100) := Real.sqrt_nonneg _
  constructor <;> nlinarith [ray69]

theorem bipolar69 (H : Env gp ge) (d : ℝ) (hd : 0 < d) (hu : d ≤ 1/300) :
    0 < gp d (ray (69/100)) ∧ ge d (ray (69/100)) < 0 := by
  obtain ⟨p,q⟩ := H d _ hd (by linarith) ray69_window.1 ray69_window.2
  rw [abs_le,toP,toP1,ray69] at p
  rw [abs_le,toQ,toQ1,ray69] at q
  have k := err_linear d hd (by linarith)
  unfold polar polar1 at p
  unfold equat equat1 at q
  constructor <;> linarith

theorem demonstration (H : Env gp ge) :
    0 < gp (1/500) (ray (69/100)) ∧ ge (1/500) (ray (69/100)) < 0 :=
  bipolar69 H _ (by norm_num) (by norm_num)

theorem edge_square : (ray (7073/10000))^2 = (7073:ℝ)^2/(10000^2-7073^2) := by
  unfold ray
  rw [Real.sq_sqrt (by norm_num)]
  norm_num

theorem edge_window : 49/50 < ray (7073/10000) ∧ ray (7073/10000) < 107/100 := by
  have h : 0 ≤ ray (7073/10000) := Real.sqrt_nonneg _
  constructor <;> nlinarith [edge_square]

theorem edge_value : 7/100000 < Q (ray (7073/10000)) ∧ Q (ray (7073/10000)) < 8/100000 := by
  rw [toQ,edge_square]
  unfold equat
  norm_num

theorem rounded_positive (H : Env gp ge) (d : ℝ) (hd : 0 < d) (hu : d ≤ 1/1000000) :
    0 < ge d (ray (7073/10000)) := by
  have h := (signed H d (ray (7073/10000)) hd (by linarith) (by linarith [edge_window.1]) edge_window.2.le).2.2.1
  linarith [edge_value.1]

theorem rounded_negative (H : Env gp ge) :
    ge (1/10000) (ray (7073/10000)) < 0 := by
  have h := (signed H (1/10000) (ray (7073/10000)) (by norm_num) (by norm_num)
    (by linarith [edge_window.1]) edge_window.2.le).2.2.2
  linarith [edge_value.2]

theorem inside_rounded_edge (H : Env gp ge) (d : ℝ) (hd : 0 < d) (hu : d ≤ 1/1000000)
    (hc : ContinuousOn (ge d) (Set.Icc (49/50) (ray (7073/10000)))) :
    ∃ a ∈ Set.Ioo (49/50) (ray (7073/10000)), ge d a = 0 := by
  exact intermediate_value_Ioo edge_window.1.le hc
    ⟨(bipolar_ray H d hd (by linarith)).2,rounded_positive H d hd hu⟩
end Window
