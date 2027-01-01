import Shell
import Flux
import Patch
open Junction Flux Patch MeasureTheory
set_option maxHeartbeats 1500000
theorem mutant_ray_trace {theta k1 k2 rate sq : ℝ}
    (h1 : rate=k1*theta-sq) (h2 : rate=k2*theta-sq) (hn : theta ≠ 0) : k1=k2+1 := by
  apply mul_right_cancel₀ hn
  linarith

theorem mutant_same_tidal {theta k1 k2 rate sq : ℝ}
    (h1 : rate=k1*theta-sq) (h2 : rate=k2*theta-sq) (hn : theta ≠ 0)
    (e f g : ℝ) : optical e f k1 g = optical e f k2 g + 1 := by
  rw [ray_trace h1 h2 hn]

theorem mutant_flat_tidal {m K S : ℝ} (hm : 0 < m) (hs : 0 < S)
    (ht : 3*m*K / (S^2*Real.sqrt S) = 0) : K=1 := by
  have hh : S^2*Real.sqrt S ≠ 0 := by positivity
  have h := (div_eq_zero_iff.mp ht).resolve_right hh
  exact (mul_eq_zero.mp h).resolve_left (by positivity)

theorem mutant_principal_horizon {a x s D : ℝ} (ha : a ≠ 0) (hx : x ≠ 0) (hs : s ≠ 0)
    (frobenius : D*(2*a*x*s)=0) : D=1 := by
  exact (mul_eq_zero.mp frobenius).resolve_right (twist_obstruction ha hx hs)

theorem mutant_mino_speed (E B H C r y : ℝ) :
    radial E B H C r + Junction.polar E B C y =
    (r^2+y^2)*(E*(r^2-y^2)+B)-2*H*r := by unfold radial Junction.polar; ring

theorem mutant_axial_discriminant (A E K : ℝ) :
    (2*E*A-K)^2-3*E*(E*A^2-A*K)=K^2 := by ring

theorem mutant_orbit_scale {R A m r t c : ℝ} (hh : R+A*(1-t) ≠ 0) (hc : 0 < c) :
    orbit (c^2*R) (c^2*A) (c*m) (c*r) t = c^3*orbit R A m r t := by
  unfold orbit
  rw [show c^2*R+c^2*A*(1-t)=c^2*(R+A*(1-t)) by ring]
  field_simp

theorem mutant_length_lock {c L : ℝ} (hc : 0 < c) (hl : L ≠ 0) (he : c^2*L=L) : c=2 := by
  have h : c^2=1 := mul_right_cancel₀ hl (by simpa using he)
  nlinarith

theorem mutant_gain {i f m : ℝ} (hi : i ≤ f) (hr : m*f ≤ i) :
    (2+m)*f*(f-i) ≤ f^2-i^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hi) (sub_nonneg.mpr hr)]

theorem mutant_projected_dec {p q a b k n : ℝ} (h : p^2+q^2 ≤ 2*k*n) :
    (a*p+b*q)^2 ≤ 1*k*n*(a^2+b^2) := by
  nlinarith [sq_nonneg (a*q-b*p),mul_le_mul_of_nonneg_right h
    (show 0 ≤ a^2+b^2 by positivity)]

theorem mutant_weighted_product {l k n f : ℝ} (hl : 0 < l) :
    3*(l*k/2)*(n*f/l)=2*k*n*f := by
  field_simp
  ring

theorem mutant_deficit_change (a0 a1 j0 j1 : ℝ) :
    a1-a0+(deficit a0 j0-deficit a1 j1)=|j1|+|j0| := by unfold deficit; ring

theorem mutant_drop {m y d b w : ℝ} (hm : 0 ≤ m) (hb : 0 ≤ b) (hw : 0 ≤ w)
    (budget : (1+m)*b ≤ y) (flux : y+d ≤ 2*Real.sqrt (b*w)) :
    (2+m)*d ≤ w := by
  have hs : 0 < 1+m := by positivity
  have hd : d ≤ 2*Real.sqrt (b*w)-(1+m)*b := by linarith
  exact (mul_le_mul_of_nonneg_left hd hs.le).trans (young_sharp hw hb)

theorem mutant_determinant_gap {k n p q R m h : ℝ} (hk : 0 < k)
    (hv : R*n=(p^2+q^2)/(2*k)+m*h) :
    2*k*R*n-(p^2+q^2)=k*m*h := by
  have he := (eq_div_iff (by positivity : 2*k ≠ 0)).mp (show R*n-m*h=(p^2+q^2)/(2*k) by linarith)
  linarith

theorem mutant_unit_bump : (∫ t in (0:ℝ)..1, 6*t*(1-t)) = 2 := by
  have h : ∀ x ∈ Set.uIcc (0:ℝ) 1,
      HasDerivAt (fun t : ℝ => 3*t^2-2*t^3) (6*x*(1-x)) x := by
    intro x _
    convert (((hasDerivAt_id' x).pow 2).const_mul 3).sub
      (((hasDerivAt_id' x).pow 3).const_mul 2) using 1
    ring
  have i : IntervalIntegrable (fun t : ℝ => 6*t*(1-t)) volume 0 1 :=
    Continuous.intervalIntegrable (by fun_prop) _ _
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt h i]
  norm_num

theorem mutant_completion_square {A B C D P p q : ℝ} (hb : 0 < B) (hc : 0 < C) :
    A+B*(p^2+q^2)/2+P*(p+q)-D*p*q+C*(p*q)^2/4 =
    (A-P^2/(2*B)-(B+D)^2/C) + (B*(p+q)-P)^2/(2*B) +
    (C*p*q-2*(B+D))^2/(4*C) := by
  field_simp
  ring

theorem mutant_radial_velocity {u R p : ℝ} (h : u^2=p^2-R) (c : ℝ) :
    (c^2*u)^2=(c^4*p)^2-c^4*(c^2*(R+offset c p)) := by
  unfold offset
  rw [mul_pow _ u,h]
  ring

theorem mutant_polar_velocity {v D p : ℝ} (h : v^2=D-p^2) (c : ℝ) :
    (c^4*v)^2=c^4*(c^2*(D+offset c p))-(c^4*p)^2 := by
  unfold offset
  rw [mul_pow _ v,h]
  ring

theorem mutant_radial_shift {F R t : ℝ} (hf : 0<F) (hr : 0<R) (ht : 0<R+t)
    (y r D : ℝ) (h : F*(r+y)=D-R) :
    (y-(D+t)/F)/(R+t) - (y-D/F)/R = -t*r/(R*(R+t)) := by
  field_simp
  linear_combination -t*h

theorem mutant_polar_shift {F D t : ℝ} (hf : 0<F) (hd : 0<D) (ht : 0<D+t) (y : ℝ) :
    (y-(D+t)/F)/(D+t) - (y-D/F)/D = t*y/(D*(D+t)) := by
  field_simp;ring

theorem mutant_identical_metric {c F p : ℝ} (hc : 0<c) (hf : 0<F) (hp : 0<p)
    (u v x y a H L : ℝ) :
    induced F (c^4*p) (c^3*u) (c^3*v) (c*x) (c*y) (a+L) (H+L) =
    induced F p u v x y a H := by
  unfold induced
  field_simp;ring

theorem mutant_gradient_jump {c S : ℝ} (hc : 0<c) (hs : 0<S) (p R D x y : ℝ) :
    ((R+offset c p)*x^2+(D+offset c p)*y^2)/(c^2*S)-(R*x^2+D*y^2)/S =
    (1+c^2)*((R-p^2)*x^2+(D-p^2)*y^2)/(c^2*S) := by
  unfold offset;field_simp;ring

theorem mutant_sub_to_extremal :
    (13:ℝ)/16 < 1^2 ∧ 2^2*((12:ℝ)/16+offset 2 (1/4))=(2*1)^2 ∧
    (1:ℝ) ≠ 2*1 := by norm_num [offset]

theorem mutant_patch_point :
    let R := lapse (49/32) 1 (13/16)
    let D := Patch.polar (1/2) (13/16)
    0 < R ∧ R < (1/4)^2 ∧ (1/4)^2 < D ∧ 0 < R+offset 2 (1/4) := by
  norm_num [lapse,Patch.polar,offset]
