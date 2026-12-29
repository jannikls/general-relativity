import KdsAll.ChartPolynomials

/-! From the five charts to all three comparisons in (9). -/
namespace KdsAll.Charts
noncomputable section

def F (x c h : ℝ) := d x c * (2*x + d x c + x*d x c) - E₀ x c * h
def C (x c h W : ℝ) :=
  W * ((d x c)^2+h) * F x c h / (h * (1+d x c)^2 * (x+d x c)^2 * (c+d x c))
def G (x c h X a r : ℝ) := (E₀ x c*h*X + F x c h*r)/(a*(1+d x c)*(x+d x c))
def f (x c h X W a r : ℝ) := W*(((d x c)^2+h)*r-h*X)/(a*den x c)

structure Window (x c h X W a r : ℝ) : Prop where
  hx : 0 ≤ x
  hx' : x < 1
  hc : 1 < c
  ha : 0 < a
  hh : a^2 = h
  hW : W = D x c + h
  hrho : h*W = x*c*d x c
  hX : X = 1+h/W
  hr : 0 < r
  low : 2*h*X ≤ r*(c*d x c-x+2*h)
  high : r*(1+h) ≤ h*X

variable {x c h X W a r : ℝ}

theorem factors (hx : 0 ≤ x) (hc : 1 ≤ c) :
    0 < 5*D x c - J x c ∧ 0 < bracket x c := by
  obtain ⟨y, hy, rfl⟩ := exists_nonneg_add_of_le hc
  constructor
  · have eq : 5*D x (1+y) - J x (1+y) =
        6+8*x^2+y^2+y+16*x+3*x*y := by unfold D J d; ring
    rw [eq]
    positivity
  · have eq : bracket x (1+y) = 6+7*x^3+12*x^2+8*x^2*y+x^4+2*x^3*y+
        7*x*y^2+5*y^2+y^3+2*x^2*y^2+x*y^3+15*x*y+9*y+14*x := by
      unfold bracket D E₀ d
      ring
    rw [eq]
    positivity

namespace Window
variable (w : Window x c h X W a r)
include w

theorem hpos : 0 < h := w.hh ▸ pow_pos w.ha 2
theorem cpos : 0 < c := lt_trans zero_lt_one w.hc
theorem dpos : 0 < d x c := by
  have := w.cpos
  have := w.hx
  unfold d
  positivity
theorem Dpos : 0 < D x c := by
  have := w.cpos
  have := w.hx
  unfold D
  positivity
theorem Dlt : D x c < W := by rw [w.hW]; exact lt_add_of_pos_right _ w.hpos
theorem Wpos : 0 < W := w.Dpos.trans w.Dlt
theorem Hpos : 0 < H x c := by
  have := w.dpos
  have := w.hx
  have h2 : 0 < 2*d x c-c := by unfold d; linarith [w.hc]
  unfold H
  positivity
theorem Ep : 0 < E₀ x c := by
  have := w.dpos
  have := w.hx
  unfold E₀
  positivity
theorem dp : 0 < den x c := by
  have := w.dpos
  have := w.cpos
  have := w.hx
  unfold den
  positivity

theorem hle : h ≤ x := by
  have := w.hx
  have aux : c*d x c ≤ D x c := by unfold d D; nlinarith
  have step := mul_le_mul_of_nonneg_left (aux.trans w.Dlt.le) w.hx
  apply le_of_mul_le_mul_right _ w.Wpos
  rw [w.hrho]
  linarith only [step]

theorem F_bound : d x c * bracket x c ≤ W*F x c h := by
  have pos := mul_nonneg (sub_nonneg.mpr w.Dlt.le)
    (mul_nonneg w.dpos.le (show 0 ≤ 2*x + d x c + x*d x c by
      have := w.dpos
      have := w.hx
      positivity))
  unfold bracket F
  linarith only [pos, congrArg (fun z => z*E₀ x c) w.hrho]

theorem Fpos : 0 < F x c h := by
  have br := (factors w.hx w.hc.le).2
  exact pos_of_mul_pos_right ((mul_pos w.dpos br).trans_le w.F_bound) w.Wpos.le

theorem Cpos : 0 < C x c h W := by
  have := w.dpos
  have := w.hx
  have := w.cpos
  have := w.Wpos
  have := w.hpos
  have := w.Fpos
  unfold C
  positivity

set_option maxHeartbeats 1500000

theorem event : 50/(9*C x c h W) < 5-J x c/W := by
  have pd := w.dpos
  have pc := w.cpos
  have px := w.hx
  have pW := w.Wpos
  have ph := w.hpos
  have pF := w.Fpos
  have hJ := (factors w.hx w.hc.le).1
  have t := (five_charts w.hx w.hx' w.hc.le).1
  unfold P₀ at t
  have upper : 9*(5*D x c - J x c)*(d x c)^2 * (d x c * bracket x c) ≤
      9*(5*W - J x c)*((d x c)^2+h) * (W*F x c h) := by
    have := (factors w.hx w.hc.le).2
    have hJW : 5*D x c-J x c ≤ 5*W-J x c := by linarith only [w.Dlt]
    have pos := hJ.trans_le hJW
    gcongr 9 * ?_ * ?_ * ?_
    · exact le_add_of_nonneg_right ph.le
    · exact w.F_bound
  have lower : 50*(h*W)*(1+d x c)^2*(x+d x c)^2*(c+d x c) <
      9*(5*W - J x c)*((d x c)^2+h) * (W*F x c h) := by
    apply lt_of_lt_of_le _ upper
    rw [w.hrho]
    linarith only [mul_pos t pd]
  unfold C
  field_simp
  apply lt_of_mul_lt_mul_right _ pW.le
  linarith only [lower]

theorem f_bound : W*H x c*r / (2*a*den x c) ≤ f x c h X W a r := by
  have := w.ha
  have := w.dp
  unfold f
  field_simp
  unfold H
  linarith only [mul_le_mul_of_nonneg_left w.low w.Wpos.le]

theorem right_f : r < f x c h X W a r := by
  have t := (five_charts w.hx w.hx' w.hc.le).2.1
  unfold P₁ at t
  have := w.ha
  have := w.dp
  have pw := w.Wpos
  have ph := w.Hpos
  have b : (2*a*den x c)^2*W < (W*H x c)^2*W := by
    have step : (D x c)^3*(H x c)^2 ≤ W^3*(H x c)^2 := by
      have := w.Dpos
      gcongr
      exact w.Dlt.le
    have eq : 4*x*c*d x c = 4*(a^2*W) := by rw [w.hh, w.hrho]; ring
    rw [eq] at t
    linarith only [step, t]
  have h1 := lt_of_mul_lt_mul_right b pw.le
  have h2 : 2*a*den x c < W*H x c :=
    lt_of_pow_lt_pow_left₀ 2 (by positivity) h1
  apply lt_of_lt_of_le _ w.f_bound
  rw [lt_div_iff₀ (by positivity)]
  simpa only [mul_comm r] using mul_lt_mul_of_pos_right h2 w.hr

theorem G_bound : (1+x)*(1+d x c)*r / (a*(x+d x c)) ≤ G x c h X a r := by
  have := w.ha
  have := w.dpos
  have := w.hx
  unfold G
  field_simp
  have aux : F x c h + E₀ x c*(1+h) = (1+x)*(1+d x c)^2 := by
    unfold F E₀
    ring
  linarith only [congrArg (fun z => z*r) aux, mul_le_mul_of_nonneg_left w.high w.Ep.le]

theorem G_two : 2*r ≤ G x c h X a r := by
  have := w.ha
  have := w.dpos
  have := w.hx
  have low : 2*a ≤ 1+x := by nlinarith [w.hh, w.hle, sq_nonneg (1-a)]
  apply le_trans _ w.G_bound
  rw [le_div_iff₀ (by positivity)]
  calc
    _ = 2*a*(x+d x c)*r := by ring
    _ ≤ _ := by
      have := w.hr
      gcongr ( ?_ * (?_ + d x c) * r)
      exact w.hx'.le

theorem right_Gf : 12/5*r^2 < G x c h X a r * f x c h X W a r := by
  have t := (five_charts w.hx w.hx' w.hc.le).2.2
  unfold P₂ at t
  have := w.ha
  have := w.hx
  have := w.dpos
  have := w.cpos
  have := w.hr
  have pw := w.Wpos
  have ph := w.Hpos
  have hd := w.dp
  have b : 24*a^2*(x+d x c)^2*(c+d x c)*W < 5*(1+x)*W^2*H x c := by
    have step : 5*(1+x)*(D x c)^2*H x c ≤ 5*(1+x)*W^2*H x c := by
      have := w.Dpos
      gcongr
      exact w.Dlt.le
    have eq : 24*x*c*d x c = 24*(a^2*W) := by rw [w.hh, w.hrho]; ring
    rw [eq] at t
    linarith only [step, t]
  have b' : 24*a^2*(x+d x c)^2*(c+d x c) < 5*(1+x)*W*H x c := by
    apply lt_of_mul_lt_mul_right _ pw.le
    linarith only [b]
  apply lt_of_lt_of_le _
    (mul_le_mul w.G_bound w.f_bound (by positivity) (le_trans (by positivity) w.G_bound))
  unfold den
  field_simp
  linarith only [b']

theorem event_Gf : C x c h W*r^2 ≤ G x c h X a r * f x c h X W a r := by
  have pa := w.ha
  have px := w.hx
  have pd := w.dpos
  have pc := w.cpos
  have pr := w.hr
  have pw := w.Wpos
  have ph := w.hpos
  have pe := w.Ep
  have pX : 0 < X := by rw [w.hX]; positivity
  have aux : 2*F x c h ≤ E₀ x c*((d x c)^2+h) := by
    have hd : 2 ≤ d x c := by unfold d; linarith [w.hc]
    have h1 : 3 ≤ 2*d x c-1-x := by unfold d; linarith [w.hc]
    have h2 : 4*x ≤ d x c*(2*d x c-1-x) := by nlinarith [w.hx']
    have eq : E₀ x c*((d x c)^2+h) - 2*F x c h =
        d x c*(d x c*(2*d x c-1-x)-4*x) + 3*E₀ x c*h := by
      unfold F E₀
      ring
    rw [← sub_nonneg, eq]
    have := sub_nonneg.mpr h2
    positivity
  have aux' : 2*h*X ≤ r*((d x c)^2+h) := by
    apply w.low.trans
    have ht := w.hle
    apply mul_le_mul_of_nonneg_left _ pr.le
    unfold d
    nlinarith
  have step : F x c h*r ≤ E₀ x c * (((d x c)^2+h)*r-h*X) := by
    linarith only [mul_le_mul_of_nonneg_left aux' pe.le, mul_le_mul_of_nonneg_right aux pr.le]
  unfold C G f den
  rw [← w.hh] at step ⊢
  field_simp
  linarith only [mul_le_mul_of_nonneg_left step (show 0 ≤ a^2*X by positivity)]

end Window

/-- All the strict inequalities (9), together with the two quadratic lower bounds. -/
theorem comparisons (w : Window x c h X W a r) :
    50/(9*C x c h W) < 5-J x c/W ∧ r < f x c h X W a r ∧
    12/5*r^2 < G x c h X a r * f x c h X W a r ∧
    2*r ≤ G x c h X a r ∧ C x c h W*r^2 ≤ G x c h X a r * f x c h X W a r :=
  ⟨w.event, w.right_f, w.right_Gf, w.G_two, w.event_Gf⟩

end
end KdsAll.Charts
