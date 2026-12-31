import Source
namespace Boundary
noncomputable section
set_option maxHeartbeats 1500000
variable (w s B D x k R d r b : ℝ)

theorem gamma_h (p t : ℝ) (hw : w ≠ 0) (ht : t ≠ 0) :
    w*s*(2*s/w^2)^2*((1+x^2)*2*p*x/t) =
    p/w^3*(8*s^3*x*(1+x^2))/t := by field_simp; ring

theorem gamma_i (p t : ℝ) (hw : w ≠ 0) (ht : t ≠ 0) :
    16*D*w*(p/(2*w*t)) = p/w^3*(8*D*w^3)/t := by field_simp; ring

theorem endpoint_law (JH JI FH FI m t h : ℝ)
    (hi : FI ≠ 0) (hm : m ≠ 0) (ht : t ≠ 0) (hh : h ≠ 0)
    (a : JH = m*FH/h) (c : JI = m*FI/t) : JH/JI = FH/FI*(t/h) := by
  rw [a,c]; field_simp

theorem weight_det (Q : ℝ) (hn : Q ≠ 0) :
    1/Q-Q = (1-Q^2)/Q := by field_simp

theorem wr_gap (I O c : ℝ) (hw : w ≠ 0) (hx : x ≠ 0)
    (flux : 8*D*w^3*I = 8*w*B*(k+w^2*B^2) + D*c*O/(x*w^3)) :
    D^2*I/x = D*B*(k+w^2*B^2)/(x*w^2) + D^2*c*O/(8*x^2*w^6) := by
  field_simp at flux ⊢
  linear_combination D*flux

theorem wr_bound (I O c : ℝ) (hw : w ≠ 0) (hx : 0 < x)
    (hc : 0 ≤ c) (ho : 0 ≤ O)
    (flux : 8*D*w^3*I = 8*w*B*(k+w^2*B^2)+D*c*O/(x*w^3)) :
    D*B*(k+w^2*B^2)/(x*w^2) ≤ D^2*I/x := by
  rw [wr_gap w B D x k I O c hw hx.ne' flux]
  exact le_add_of_nonneg_right (by positivity)

theorem trace_phase (a h t : ℝ) (ht : h = 2*a-2*t) : 2*a-h = 2*t := by linarith

theorem horizon_product (u v : ℝ) : (u+v)^2-2*(u+v)+1-v^2 = (u-1)*(u-1+2*v) := by ring

theorem phase_roots : b*(b+2) - b*(1+b)*2 + b^2 = 0 := by ring

theorem current_cancel (p u v : ℝ) :
    p*(u+v)*(u-v) = p*u^2-p*v^2 := by ring

theorem ratio_strict (p q : ℝ) (hp : 0 < p) (h : p < q) :
    (1-Real.exp (-p))/(1-Real.exp (-q)) < 1 := by
  have hh : Real.exp (-q) < 1 := by rw [Real.exp_lt_one_iff]; linarith
  rw [div_lt_one (by linarith)]
  linarith [Real.exp_lt_exp.mpr (neg_lt_neg h)]

theorem bose_bound (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    (1-Real.exp (-p))/(1-Real.exp (-q)) ≤ p + p/q := by
  have he : 1-Real.exp (-p) ≤ p := by linarith [Real.add_one_le_exp (-p)]
  have he' : Real.exp (-q)*(q+1) ≤ 1 := by
    rw [Real.exp_neg,inv_mul_le_iff₀ (Real.exp_pos _),mul_one]
    exact Real.add_one_le_exp _
  have hn : Real.exp (-q) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  rw [div_le_iff₀ (by linarith : 0 < 1-Real.exp (-q))]
  apply he.trans
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left he' hp.le]

theorem cubic (A : ℝ) :
    2*r*(r^2-2*r+A+x)-(r-1)*(r^2+A) = r^3-3*r^2+(A+2*x)*r+A := by ring

theorem cubic_slope (A : ℝ) (hA : 0 ≤ A) (hx : 0 ≤ x) (hr : 2 < r) :
    0 < 3*r^2-6*r+A+2*x := by nlinarith

theorem cubic_at_two (A : ℝ) (h : A+x < 1) (ha : 0 ≤ A) :
    2^3-3*2^2+(A+2*x)*2+A < 0 := by linarith

theorem cubic_at_three (A : ℝ) (ha : 0 ≤ A) (hx : 0 ≤ x) :
    0 ≤ 3^3-3*3^2+(A+2*x)*3+A := by linarith

theorem trap_location (hr : 1 < r) (hd : d ≠ 0) (ht : R*(r-1)=2*r*d) :
    R/d-2 = 2/(r-1) := by
  have hh : r-1 ≠ 0 := by linarith
  field_simp
  linarith

theorem trap_cancellation (hD : D ≠ 0) (hd : D = 1-x) (hb : b = 2*x/D)
    (ht : R*(r-1) = 2*r*d) (h1 : d ≠ 0) (h2 : R+b*d ≠ 0) :
    -3*(b+2)*(r-x)/d + (2*(r-1)*(R+b*d)+(2*r+2*b*(r-1))*d)/d^2 -
      b*(b+2)*(r-x)/(R+b*d) = 0 := by
  have h := Separation.skew_subprincipal_zero r R d x D b hD hd hb ht
  field_simp
  linear_combination h

theorem phase_denominator (z c : ℝ) (h : z*d=c^2) (hc : c ≠ 0) :
    c*b/(d*z) = b/c := by rw [mul_comm d, h]; field_simp

theorem ring_area (A : ℝ) (h : s^2=1-A-x) :
    (1+s)^2+A = 2+2*s-x := by linarith

theorem trapped_double (y K : ℝ) (hd : d ≠ 0) (hy : y=R/d) (hk : K*d=R^2) :
    d*y^2-2*R*y+K=0 := by
  rw [hy]
  field_simp
  linarith

theorem static_roots (l : ℝ) :
    (l-1)*(l-1+3) = (-l-2)*(-l-2+3) := by ring

theorem global_skew_factor (hb : (b+2)*x=b) :
    (2*(r-1)*(R+b*d)+(2*r+2*b*(r-1))*d-3*(b+2)*(r-x)*d)*(R+b*d)
      - b*(b+2)*(r-x)*d^2 = -(2*r*d-(r-1)*R)*(2*R+3*b*d) := by
  linear_combination (3*R*d+4*b*d^2)*hb

theorem corner_estimate (p q : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hB : 0 < B) (h : 4*s*q = B*p) :
    0 < (1-Real.exp (-p))/(1-Real.exp (-q)) ∧
    (1-Real.exp (-p))/(1-Real.exp (-q)) ≤ p + 4*s/B := by
  have hp' : Real.exp (-p) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  have hq' : Real.exp (-q) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  have hh : p/q = 4*s/B := by field_simp; linarith
  exact ⟨div_pos (by linarith) (by linarith),by rw [← hh]; exact bose_bound _ _ hp hq⟩

end
end Boundary
