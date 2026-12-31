import PoleGeometry
open Set
namespace Polar
noncomputable section
set_option maxHeartbeats 1500000

theorem thermalIdentity (x : ℝ) :
    Real.tanh (x/2) = (Real.exp x - 1)/(Real.exp x + 1) := by
  rw [Real.tanh_eq]
  have h : Real.exp x = Real.exp (x/2)*Real.exp (x/2) := by
    rw [← Real.exp_add,add_halves]
  rw [h,Real.exp_neg]
  have u := Real.exp_pos (x/2)
  field_simp

theorem thermalPositive {x : ℝ} (h : 0 < x) : 0 < Real.tanh (x/2) := by
  rw [thermalIdentity]
  exact div_pos (sub_pos.mpr (Real.one_lt_exp_iff.mpr h)) (by positivity)
theorem finiteTemperature (x : ℝ) : Real.tanh (x/2) < 1 := by
  rw [thermalIdentity,div_lt_iff₀ (by positivity)]
  linarith
theorem thermalDeficit (x : ℝ) : 1-Real.tanh (x/2) ≤ 2*Real.exp (-x) := by
  rw [thermalIdentity,Real.exp_neg]
  have u := Real.exp_pos x
  field_simp
  linarith
theorem thermalOrdered {x y : ℝ} (h : x ≤ y) : Real.tanh (x/2) ≤ Real.tanh (y/2) := by
  rw [thermalIdentity,thermalIdentity,div_le_div_iff₀ (by positivity) (by positivity)]
  linarith [Real.exp_le_exp.mpr h]
theorem gainMonotone {x y d D B : ℝ} (hx : 0 < x) (h : x ≤ y)
    (hd : 0 ≤ d) (hD : d ≤ D) (hb : B ≤ 2) :
    Real.tanh (x/2)*d-(1-Real.tanh (x/2))*2 ≤ Real.tanh (y/2)*D-(1-Real.tanh (y/2))*B := by
  have t := thermalOrdered h
  have p := mul_le_mul t hD hd ((thermalPositive hx).le.trans t)
  have q := mul_le_mul_of_nonneg_left hb (sub_nonneg.mpr (finiteTemperature y).le)
  linarith
theorem gainCheck {x d : ℝ} (hd : 0 ≤ d) :
    d-2*Real.exp (-x)*(d+2) ≤ Real.tanh (x/2)*d-(1-Real.tanh (x/2))*2 := by
  linarith [mul_le_mul_of_nonneg_right (thermalDeficit x) (show 0 ≤ d+2 by linarith)]
theorem signedCredit {F x y d D B : ℝ} (hx : 0 < x) (h : x ≤ y)
    (hd : 0 ≤ d) (hD : d ≤ D) (hb : B ≤ 2)
    (hc : max 0 (Real.tanh (y/2)*D-(1-Real.tanh (y/2))*B) ≤ F) :
    max 0 (Real.tanh (x/2)*d-(1-Real.tanh (x/2))*2) ≤ F :=
  (max_le_max le_rfl (gainMonotone hx h hd hD hb)).trans hc

theorem scaledMeasure {a d g F : ℝ} (ha : 0 < a) (hd : 0 < d) :
    scale a * (g*F/(4*Real.pi^2*d*a^2)) =
    (1+a^2)^((3:ℝ)/2)/(2*Real.pi^2*d)*(a*g/2)*F := by
  unfold scale
  have h := Real.pi_pos
  field_simp
  ring
theorem angularSquare (s c m x : ℝ) (h : x^2 < 1) :
    (m^2+s^2-2*m*s*x)/(1-x^2)+c^2*(1-x^2)-2*c*m-2*s*c*x =
    s^2-4*s*c*x+(m-s*x-c*(1-x^2))^2/(1-x^2) := by
  have d : 0 < 1-x^2 := by linarith
  field_simp
  ring
theorem angularFloor (s c m x : ℝ) (h : x^2 < 1) (hs : 0 ≤ s) (hc : 0 ≤ c) :
    s^2-4*s*c ≤ (m^2+s^2-2*m*s*x)/(1-x^2)+c^2*(1-x^2)-2*c*m-2*s*c*x := by
  rw [angularSquare s c m x h]
  have hx : x ≤ 1 := by nlinarith
  have p := div_nonneg (sq_nonneg (m-s*x-c*(1-x^2))) (sub_nonneg.mpr h.le)
  linarith [mul_le_mul_of_nonneg_left hx (by positivity : 0 ≤ 4*s*c)]
theorem reverseFloor (s c x : ℝ) (h : x^2 < 1) (hs : 0 ≤ s) (hc : 0 ≤ c) :
    s^2 ≤ ((-s)^2+s^2-2*(-s)*s*x)/(1-x^2)+c^2*(1-x^2)-2*c*(-s)-2*s*c*x := by
  have u := angularFloor s 0 (-s) x h hs le_rfl
  have v := mul_nonneg (sq_nonneg c) (sub_nonneg.mpr h.le)
  have w := mul_nonneg (mul_nonneg hs hc) (show 0 ≤ 1-x by nlinarith)
  linarith

theorem bPositive {F G : ℝ} :
    4/5 ≤ 1+F^2+G^2-2*G^2/(1+F^2+G^2) := by
  rw [le_sub_comm,div_le_iff₀ (by positivity)]
  nlinarith only [sq_nonneg (F^2+G^2-2/5),sq_nonneg F]

theorem tracePair (x y u v : ℝ) :
    (x+u)^2+(y+v)^2+((x-u)^2+(y-v)^2)=2*(x^2+y^2+u^2+v^2) := by ring
theorem rootPair {p q : ℝ} (hp : 0 ≤ p) (hq : 0 ≤ q) :
    ((Real.sqrt p + Real.sqrt q)/2)^2 ≤ (p+q)/2 := by
  nlinarith [Real.sq_sqrt hp,Real.sq_sqrt hq,sq_nonneg (Real.sqrt p-Real.sqrt q)]
theorem tangentLower {g z : ℝ} (hg : 0 < g) (hz : 0 ≤ z) :
    (4*g^2-z)/(4*g) ≤ 2*g-Real.sqrt z := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith [sq_nonneg (2*g-Real.sqrt z),Real.sq_sqrt hz]
theorem tangentNumerator (F G d x y v : ℝ) :
    4*G^2*(1+F^2+G^2-d)-((2*G^2-d-x)^2+(-2*F*G-y)^2+v) =
    4*G*(G*(1+x)-F*y)-((d+x)^2+y^2+v) := by ring

/-- Weyl envelope is monotone in the imaginary part, also at negative values. -/
theorem envelopeOrder {u v c e : ℝ} (h : u ≤ v) (hc : c ∈ Icc (0:ℝ) 1) (he : 0 ≤ e) :
    2*u-Real.sqrt (4*u^2*c+e) ≤ 2*v-Real.sqrt (4*v^2*c+e) := by
  have pc := hc.1
  have x : 0 ≤ 4*u^2*c+e := by positivity
  have y : 0 ≤ 4*v^2*c+e := by positivity
  have hc2 : c^2 ≤ c := by nlinarith [hc.2]
  have p : 2*u*c ≤ Real.sqrt (4*u^2*c+e) := by
    nlinarith [Real.sqrt_nonneg (4*u^2*c+e),Real.sq_sqrt x,
      mul_le_mul_of_nonneg_left hc2 (sq_nonneg u)]
  have q := mul_le_mul_of_nonneg_left p (sub_nonneg.mpr h)
  have t := mul_le_mul_of_nonneg_right hc.2 (sq_nonneg (v-u))
  have b : Real.sqrt (4*v^2*c+e) ≤ Real.sqrt (4*u^2*c+e)+2*(v-u) := by
    have d : 0 ≤ Real.sqrt (4*u^2*c+e)+2*(v-u) := by
      linarith [Real.sqrt_nonneg (4*u^2*c+e)]
    apply le_of_sq_le_sq _ d
    nlinarith only [Real.sq_sqrt x,Real.sq_sqrt y,q,t]
  linarith
theorem envelopeEnds {g f l a b : ℝ} (ha : 0 < a) (hl : a ≤ l) (hu : l ≤ b) :
    (4*g^2*(l-1)+f)/l ≤ max ((4*g^2*(a-1)+f)/a) ((4*g^2*(b-1)+f)/b) := by
  have p := ha.trans_le hl
  have q := p.trans_le hu
  rcases le_total f (4*g^2) with h|h
  · apply le_max_of_le_right
    rw [div_le_div_iff₀ p q]
    linarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hu)]
  · apply le_max_of_le_left
    rw [div_le_div_iff₀ p ha]
    linarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hl)]

theorem seamCharge {v t : ℝ} (ht : t ∈ Icc (0:ℝ) 1) : min 0 v ≤ t*v := by
  rcases le_total 0 v with h|h
  · exact min_le_of_left_le (mul_nonneg ht.1 h)
  · apply min_le_of_right_le
    nlinarith [ht.2]

theorem abelStep {a A u v : ℝ} (h : a ≤ A) (q : v ≤ u) :
    u*a ≤ (u-v)*A+v*a := by nlinarith
theorem contourScale {e p M : ℝ} (hm : 0 < M) :
    4*(e*Real.sqrt M/4)*(p/Real.sqrt M) = e*p := by
  have t := Real.sqrt_pos.mpr hm
  field_simp
theorem verticalSplit {w d M : ℝ} (hw : 0 < w) (hd : 0 < d) (hm : 0 < M)
    (hk : 1 < Real.sqrt M/(4*Real.sqrt (w*d))) : w*d < M/16 := by
  rw [lt_div_iff₀ (by positivity)] at hk
  nlinarith [Real.sq_sqrt hm.le,Real.sq_sqrt (mul_pos hw hd).le,
    Real.sqrt_nonneg (w*d)]
end
end Polar
