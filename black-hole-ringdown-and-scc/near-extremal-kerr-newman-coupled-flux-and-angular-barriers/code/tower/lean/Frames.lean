import EnvBarrier
namespace KN
open Real

/-! Scale K by 2Q and B by 1/(2Q). c=2Qλ. In these coordinates
T is the first reflection below divided by s. C-9I is the second. -/
theorem T_square (c s x y : ℝ) (hs : s^2 = c^2+9) :
    c*(c*x+3*y)+3*(3*x-c*y)=s^2*x ∧ 3*(c*x+3*y)-c*(3*x-c*y)=s^2*y := by
  rw [hs]; constructor <;> ring

theorem C_square (c s x y : ℝ) (hs : s^2 = c^2+9) :
    -3*(-3*x+c*y)+c*(c*x+3*y)=s^2*x ∧ c*(-3*x+c*y)+3*(c*x+3*y)=s^2*y := by
  rw [hs]; constructor <;> ring

theorem T_norm (c s x y : ℝ) (hs : s^2 = c^2+9) (hp : 0 < s) :
    ((c*x+3*y)/s)^2 + ((3*x-c*y)/s)^2 = x^2+y^2 := by
  field_simp
  rw [hs]
  ring

theorem frame_orthogonal (c s x y z t : ℝ) (hs : s^2 = c^2+9) :
    ((s-3)*x+c*y)*((s+3)*z-c*t)+(c*x+(s+3)*y)*(-c*z+(s-3)*t) = 0 := by
  linear_combination (x*z+y*t)*hs

theorem frame_sum (c s x y : ℝ) (hp : 0 < s) :
    ((s-3)*x+c*y)/(2*s)+((s+3)*x-c*y)/(2*s) = x ∧
    (c*x+(s+3)*y)/(2*s)+(-c*x+(s-3)*y)/(2*s) = y := by
  constructor <;> field_simp <;> ring

theorem frame_plus (c s x y : ℝ) (hs : s^2 = c^2+9) :
    -3*((s-3)*x+c*y)+c*(c*x+(s+3)*y)=s*((s-3)*x+c*y) ∧
    c*((s-3)*x+c*y)+3*(c*x+(s+3)*y)=s*(c*x+(s+3)*y) := by
  constructor
  · linear_combination -x*hs
  · linear_combination -y*hs

theorem frame_minus (c s x y : ℝ) (hs : s^2 = c^2+9) :
    -3*((s+3)*x-c*y)+c*(-c*x+(s-3)*y)= -s*((s+3)*x-c*y) ∧
    c*((s+3)*x-c*y)+3*(-c*x+(s-3)*y)= -s*(-c*x+(s-3)*y) := by
  constructor
  · linear_combination x*hs
  · linear_combination y*hs

theorem v_identity (c s p x y : ℝ) (hs : s^2 = c^2+9) :
    c*(c*x+3*y)+(6-8*p)*(3*x-c*y)=s^2*x+(8*p-3)*(-3*x+c*y) ∧
    8*p*(c*x+3*y)-c*(3*x-c*y)=s^2*y+(8*p-3)*(c*x+3*y) := by
  rw [hs]; constructor <;> ring

theorem u_identity (c s p x y : ℝ) (hs : s^2 = c^2+9) :
    c*(c*x+(6-4*p)*y)+3*(4*p*x-c*y)=s^2*x+(3-4*p)*(-3*x+c*y) ∧
    3*(c*x+(6-4*p)*y)-c*(4*p*x-c*y)=s^2*y+(3-4*p)*(c*x+3*y) := by
  rw [hs]; constructor <;> ring

theorem complex_diagonal (h u : ℂ) : (h*u*star u).re = h.re*‖u‖^2 := by
  rw [Complex.sq_norm,Complex.normSq_apply]
  simp [Complex.mul_re,Complex.mul_im]
  ring

theorem vertical_inverse (η : ℝ) :
    (1/((1:ℂ)+Complex.I*η)).re = 1/(1+η^2) := by
  simp [Complex.normSq_apply,pow_two]

theorem vertical_resolvent (z y : ℂ) (a : ℝ) (ha : 0 ≤ a)
    (hy : ‖y‖ ≤ a) (hz : 1 ≤ ‖z+y‖) : ‖z‖ ≤ (1+a)*‖z+y‖ := by
  have t := norm_sub_le (z+y) y
  rw [add_sub_cancel_right] at t
  nlinarith

theorem difference_square (x y : ℂ) (a b : ℝ) (ha : ‖x-y‖ ≤ a)
    (hb : ‖x‖+‖y‖ ≤ b) : ‖x^2-y^2‖ ≤ a*b := by
  rw [sq_sub_sq,norm_mul,mul_comm]
  exact mul_le_mul ha ((norm_add_le _ _).trans hb) (norm_nonneg _) ((norm_nonneg _).trans ha)

theorem v_offdiag (b x : ℝ) (hb : 1 ≤ b) (hx : 0 ≤ x) :
    4*b*x+4*b*(b+1)*x ≤ 12*b^2*x ∧
    4*(4*b*(b+1)*x+2*b*x) ≤ 40*b^2*x := by
  have h := mul_le_mul_of_nonneg_right hb (show 0 ≤ b*x by positivity)
  constructor <;> nlinarith

theorem u_offdiag (b x : ℝ) (hb : 1 ≤ b) (hx : 0 ≤ x) :
    (8*b*x+4*b*(b+1)*x)/4 ≤ 4*b^2*x ∧
    2*b*(b+1)*x+b*x ≤ 5*b^2*x := by
  have h := mul_le_mul_of_nonneg_right hb (show 0 ≤ b*x by positivity)
  constructor <;> nlinarith

theorem gap_at_six_tenths (Q d : ℝ) (hd : 0 < d) (hq : 0 ≤ Q) (hc : Q ≤ 1/2)
    (he : d^2 = 1-(3/5)^2-Q^2) : 3/5 < d ∧ d ≤ 4/5 := by
  constructor <;> nlinarith

theorem safe_radius (d : ℝ) (hd : 0 < d) (hu : d < 1) :
    let y := min (55/100*d) (45/100*(1-d))
    0 < y ∧ y < 2*d ∧ y < 1-d := by
  dsimp only
  have a := min_le_left (55/100*d) (45/100*(1-d))
  have b := min_le_right (55/100*d) (45/100*(1-d))
  exact ⟨lt_min (by linarith) (by linarith),by linarith,by linarith⟩

theorem radius_criterion (c d : ℝ) (hc : 0 < c) : c*d < 1-d ↔ d < 1/(1+c) := by
  rw [lt_div_iff₀ (by positivity)]
  constructor <;> intro <;> linarith

theorem radius_high_charge (d : ℝ) (hd : 0 < d) (h : d^2 = 39/100) :
    99/100*(1-d) < 3/5*d ∧ 3/5*d < 1-d := by
  constructor <;> nlinarith

theorem radius_small_charge (d : ℝ) (hd : 0 < d) (h : d^2 = 255/400) :
    2*(1-d) < 55/100*d := by nlinarith

theorem corner_radius (d : ℝ) (hd : d ≤ 1/200) :
    3/5*d < 31/10000*(1-d) := by linarith
end KN
