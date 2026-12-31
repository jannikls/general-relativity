import Mathlib
open Real
namespace Deficit
noncomputable section
set_option maxHeartbeats 1500000

def X (a : ℝ) := 1+a^2
def H (a Q m r : ℝ) := (r^2+a^2)*(1-r^2) - 2*m*r + Q^2
def Hp (a m r : ℝ) := 2*r*(1-a^2-2*r^2) - 2*m
def e (x y a : ℝ) := 1-a^2-x^2-y^2
def z (x y a : ℝ) := (x+y)^2-X a
def d (x y a : ℝ) := e x y a/(2*X a)
def j (a m : ℝ) := a*m/(X a)^2
def q (a Q : ℝ) := Q/X a
def E (u v : ℝ) := (u^2+√(u^4+4*v^2))/2
def ext (u v : ℝ) := √(E u v)
def P (u v D : ℝ) := D^2-u^2*D-v^2
def T (L a m r : ℝ) := Hp a m r/(4*π*L*(r^2+a^2))
def S (L G a r : ℝ) := π*L^2/G*((r^2+a^2)/X a)
def loss (L G x y a : ℝ) := π*L^2/G-(S L G a x+S L G a y)

variable {x y a Q m L G : ℝ}

theorem xpos (a : ℝ) : 0 < X a := by unfold X; positivity

theorem horizon_derivative (a Q m r : ℝ) : HasDerivAt (H a Q m) (Hp a m r) r := by
  unfold H Hp
  convert ((((((hasDerivAt_id' r).pow 2).add_const (a^2)).mul
    (((hasDerivAt_id' r).pow 2).const_sub 1)).sub
    ((hasDerivAt_id' r).const_mul (2*m))).add_const (Q^2)) using 1
  simp [Pi.pow_apply]
  ring

theorem mass_relation (hxy : x < y) (f : H a Q m x = 0) (g : H a Q m y = 0) :
    2*m = (x+y)*e x y a := by
  apply mul_left_cancel₀ (sub_pos.mpr hxy).ne'
  unfold H at f g
  unfold e
  linear_combination f - g

theorem charge_relation (hxy : x < y) (f : H a Q m x = 0) (g : H a Q m y = 0) :
    a^2+Q^2 = x*y*(e x y a-x*y) := by
  apply mul_left_cancel₀ (sub_pos.mpr hxy).ne'
  unfold H at f g
  unfold e
  linear_combination y*f - x*g

theorem numerator_pos (hx : 0 < x) (hxy : x < y)
    (c : a^2+Q^2 = x*y*(e x y a-x*y)) : 0 < e x y a := by
  have hp := mul_pos hx (hx.trans hxy)
  by_contra! h
  nlinarith [mul_neg_of_pos_of_neg hp (show e x y a-x*y < 0 by linarith)]

theorem half_pos (h : 0 < e x y a) : 0 < d x y a :=
  div_pos h (mul_pos (by norm_num) (xpos a))

theorem square_core (c : a^2+Q^2 = x*y*(e x y a-x*y)) :
    (e x y a)^2-4*Q^2-4*a^2*(x+y)^2 = (z x y a)^2 := by
  unfold e at *
  unfold z X
  linear_combination -4*c

theorem j_relation (t : 2*m = (x+y)*e x y a) :
    j a m = a*(x+y)*d x y a/X a := by
  have := xpos a
  unfold j d
  field_simp
  linear_combination a*t

theorem certificate (t : 2*m = (x+y)*e x y a)
    (c : a^2+Q^2 = x*y*(e x y a-x*y)) :
    P (q a Q) (j a m) ((d x y a)^2) =
      (d x y a)^2*(z x y a/(2*X a))^2 := by
  have := xpos a
  have h : (d x y a)^2 - (q a Q)^2 - (a*(x+y)/X a)^2 = (z x y a/(2*X a))^2 := by
    unfold d q
    field_simp
    linarith only [square_core c]
  unfold P
  rw [j_relation t, ← h]
  ring

theorem ext_nonneg (u v : ℝ) : 0 ≤ E u v := by unfold E; positivity

theorem ext_root (u v : ℝ) : P u v (E u v) = 0 := by
  unfold P E
  nlinarith [sq_sqrt (show 0 ≤ u^4+4*v^2 by positivity)]

theorem ext_ge_charge (u v : ℝ) : u^2 ≤ E u v := by
  have h := sqrt_le_sqrt (show (u^2)^2 ≤ u^4+4*v^2 by nlinarith)
  rw [sqrt_sq (sq_nonneg u)] at h
  unfold E
  linarith

theorem factor (u v b : ℝ) : P u v b = (b-E u v)*(b+(E u v-u^2)) := by
  have h := ext_root u v
  unfold P at *
  linear_combination h

theorem positive_branch {u v b : ℝ} (hb : 0 < b) :
    (0 ≤ P u v b ↔ E u v ≤ b) ∧ (P u v b = 0 ↔ b = E u v) := by
  have ht := add_pos_of_pos_of_nonneg hb (sub_nonneg.mpr (ext_ge_charge u v))
  rw [factor, mul_nonneg_iff_of_pos_right ht, mul_eq_zero]
  simp [ht.ne', sub_nonneg, sub_eq_zero]

theorem ext_squared (u v : ℝ) : (ext u v)^2 = E u v := sq_sqrt (ext_nonneg u v)

theorem comparison {u v b r : ℝ} (hb : 0 < b) (h : P u v (b^2) = b^2*r^2) :
    ext u v ≤ b ∧ (b = ext u v ↔ r = 0) := by
  obtain ⟨le,eq⟩ := positive_branch (u:=u) (v:=v) (pow_pos hb 2)
  have he := ext_squared u v
  have hn : 0 ≤ ext u v := sqrt_nonneg _
  constructor
  · have := le.mp (by rw [h]; positivity)
    nlinarith
  · have hiff : b = ext u v ↔ b^2 = E u v := by
      constructor
      · intro w; rw [w, he]
      · intro w; nlinarith
    rw [hiff, ← eq, h, mul_eq_zero]
    simp [hb.ne']

theorem temp_numerator (t : 2*m = (x+y)*e x y a) :
    Hp a m x*(y^2+a^2)+Hp a m y*(x^2+a^2) = (y-x)^2*(x+y)*z x y a := by
  unfold Hp
  rw [t]
  unfold e z X
  ring

theorem temp_iff (hx : 0 < x) (hxy : x < y) (hl : 0 < L)
    (t : 2*m = (x+y)*e x y a) :
    T L a m x = -T L a m y ↔ z x y a = 0 := by
  have hy := hx.trans hxy
  have hg := sub_pos.mpr hxy
  have hh : 0 < (y-x)^2*(x+y) := by positivity
  unfold T
  rw [← neg_div, div_eq_div_iff (by positivity) (by positivity)]
  have he : Hp a m x * (4*π*L*(y^2+a^2)) - -Hp a m y * (4*π*L*(x^2+a^2)) =
      (4*π*L*((y-x)^2*(x+y)))*z x y a := by
    linear_combination 4*π*L*temp_numerator t
  rw [← sub_eq_zero, he, mul_eq_zero]
  simp [(show 0 < 4*π*L*((y-x)^2*(x+y)) by positivity).ne']

theorem normalized (hx : 0 < x) (hxy : x < y) (f : H a Q m x = 0) (g : H a Q m y = 0) :
    ext (q a Q) (j a m) ≤ d x y a ∧
    (d x y a = ext (q a Q) (j a m) ↔ z x y a = 0) := by
  have c := charge_relation hxy f g
  have h := comparison (half_pos (numerator_pos hx hxy c)) (certificate (mass_relation hxy f g) c)
  simpa [div_eq_zero_iff, (xpos a).ne'] using h

theorem ext_scale (hl : 0 < L) (u v : ℝ) :
    ext (L*u) (L^2*v) = L*ext u v := by
  have he : (L*u)^4+4*(L^2*v)^2 = (L^2)^2*(u^4+4*v^2) := by ring
  have hn : 0 ≤ L*ext u v := mul_nonneg hl.le (sqrt_nonneg _)
  have hn' : 0 ≤ ext (L*u) (L^2*v) := sqrt_nonneg _
  have h : (ext (L*u) (L^2*v))^2 = (L*ext u v)^2 := by
    rw [ext_squared, mul_pow, ext_squared]
    unfold E
    rw [he, Real.sqrt_mul (by positivity), Real.sqrt_sq (sq_nonneg L)]
    ring
  nlinarith

theorem area_relation (L G x y a : ℝ) :
    loss L G x y a = (2*π*L^2/G)*d x y a := by
  have hx := xpos a
  unfold loss S d e
  rw [div_mul_eq_div_div]
  conv_lhs => lhs; rw [← mul_div_cancel_right₀ (π*L^2/G) hx.ne']
  unfold X
  ring

/-- Radii, a, metric charge and mass are measured in units of L. The charges
    passed to the flat extremal mass have physical geometric dimensions. -/
theorem physical_bound_and_iff (hl : 0 < L) (hg : 0 < G)
    (hx : 0 < x) (hxy : x < y) (f : H a Q m x = 0) (g : H a Q m y = 0) :
    (2*π*L/G)*ext (L*q a Q) (L^2*j a m) ≤ loss L G x y a ∧
    (loss L G x y a = (2*π*L/G)*ext (L*q a Q) (L^2*j a m) ↔
      T L a m x = -T L a m y) := by
  obtain ⟨u,v⟩ := normalized hx hxy f g
  have hc : 0 < 2*π*L^2/G := by positivity
  rw [area_relation, ext_scale hl, ← mul_assoc, show 2*π*L/G*L = 2*π*L^2/G by ring,
      mul_le_mul_iff_right₀ hc, mul_right_inj' hc.ne', temp_iff hx hxy hl (mass_relation hxy f g)]
  exact ⟨u,v⟩

end
end Deficit
