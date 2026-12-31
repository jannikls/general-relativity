import Mathlib
open MeasureTheory Set
namespace Angular
set_option maxHeartbeats 2600000

theorem delta_lt_one (Q d : ℝ) (hq : 0 < Q) (h1 : Q < 1) (hd : 0 < d)
    (he : Q*d^2+3*d=4*Q) : d < 1 := by
  by_contra! h
  nlinarith [mul_nonneg hq.le (show 0 ≤ d^2-1 by nlinarith)]

theorem charge_param (Q d : ℝ) (hd : 0 < d) (hu : d < 1)
    (he : Q*d^2+3*d=4*Q) : Q = 3*d/(4-d^2) := by
  apply (eq_div_iff (by nlinarith : 4-d^2 ≠ 0)).2
  nlinarith

theorem h_formula (Q d : ℝ) (hq : 0 < Q) (h1 : Q < 1) (hd : 0 < d)
    (he : Q*d^2+3*d=4*Q) :
    2*Q/(1-Q^2)*d-2*Q^2/(1-Q^2) = 6*d^2/(16-d^2) := by
  have hu := delta_lt_one Q d hq h1 hd he
  have hs : 1-Q^2 ≠ 0 := by nlinarith
  have hp : 4-d^2 ≠ 0 := by nlinarith
  have ht : 16-d^2 ≠ 0 := by nlinarith
  field_simp
  rw [charge_param Q d hd hu he]
  field_simp
  ring

theorem h_range (d : ℝ) (hd : 0 < d) (hu : d < 1) :
    0 < 6*d^2/(16-d^2) ∧ 6*d^2/(16-d^2) < 2/5 := by
  have hp : 0 < 16-d^2 := by nlinarith
  exact ⟨by positivity, (div_lt_iff₀ hp).2 (by nlinarith)⟩

theorem beta_square (Q : ℝ) (hn : 1-Q^2 ≠ 0) :
    (1+2*Q^2/(1-Q^2))^2 = 1+(2*Q/(1-Q^2))^2 := by
  field_simp
  ring

theorem spin_relation (Q : ℝ) (hq : Q ≠ 0) (hn : 1-Q^2 ≠ 0) :
    2*(3/(2*Q))*(2*Q/(1-Q^2)) = 3*((1+2*Q^2/(1-Q^2))+1) := by
  field_simp
  ring

theorem shift_relation (Q d : ℝ) (hq : Q ≠ 0) (he : Q*d^2+3*d=4*Q) :
    d^2+2*(3/(2*Q))*d=4 := by
  field_simp
  nlinarith

theorem cross_cancel (C d b l h : ℝ) (hd : d^2+2*C*d=4)
    (hb : 2*C*b=3*(l+1)) (hh : b*d-(l-1)=h) :
    4*b-d*(2+h+4*l)=0 := by
  linear_combination -b*hd + d*hb + d*hh

theorem bracket_one (h : ℝ) (h0 : 0 ≤ h) (hu : h ≤ 2/5) :
    16/25 ≤ 1-(2+h)^2/16 := by nlinarith

theorem bracket_two (h : ℝ) (h0 : 0 ≤ h) (hu : h ≤ 2/5) :
    5/9 ≤ 1-(4-h)^2/36 := by nlinarith

noncomputable def density (h s z b Y R A B : ℝ) : ℝ :=
  Y^2-z*(2+h)*s*Y*A/2 + R^2-z*(4-h)*s*R*B/3 + z^2*(b^2+s^2)*(A^2+B^2)

theorem exact_squares (h s z b Y R A B : ℝ) :
    density h s z b Y R A B =
    (Y-z*(2+h)*s*A/4)^2+(R-z*(4-h)*s*B/6)^2+
    (1-(2+h)^2/16)*(z*s*A)^2+(1-(4-h)^2/36)*(z*s*B)^2+
    (z*b)^2*(A^2+B^2) := by unfold density; ring

theorem sharp_density (h s z b Y R A B : ℝ) (h0 : 0 ≤ h) (hu : h ≤ 2/5) :
    (z*b)^2*(A^2+B^2)+(5/9)*(z*s)^2*(A^2+B^2) ≤ density h s z b Y R A B := by
  rw [exact_squares]
  have hA : 5/9 ≤ 1-(2+h)^2/16 := by linarith [bracket_one h h0 hu]
  linarith [sq_nonneg (Y-z*(2+h)*s*A/4),sq_nonneg (R-z*(4-h)*s*B/6),
    mul_le_mul_of_nonneg_right hA (sq_nonneg (z*s*A)),
    mul_le_mul_of_nonneg_right (bracket_two h h0 hu) (sq_nonneg (z*s*B))]

-- A,B denote the real spinor components. P,R are the regularized derivatives.
noncomputable def normSq (C d b l z s c t A B P R : ℝ) : ℝ :=
  (-(C+d/2+z*b*c)*A-R-4*t*B+z*l*s*B)^2 +
  (P+z*l*s*A+(C-d/2+z*b*c)*B)^2

noncomputable def fluxD (C d b l h z s c t A B P R : ℝ) : ℝ :=
  (l+(2+h)/4)*z*(4*c*A^2+2*s*A*P)+(-l+(4-h)/6)*z*(6*c*B^2+2*s*R*B)
  +(2*C+d+2*z*b*c)*(P*B+A*R+4*t*A*B)-2*z*b*s*A*B+(16*t^2-4)*B^2+8*t*B*R

theorem divergence (C d b l h z s c t A B P R : ℝ)
    (hd : d^2+2*C*d=4) (hb : 2*C*b=3*(l+1)) (hh : b*d-(l-1)=h)
    (hl : l^2=1+b^2) (hs : c^2+s^2=1) (ht : s*t=c) :
    normSq C d b l z s c t A B P R - (C+d/2)^2*(A^2+B^2) =
    density h s z b (P-d*B) R A B + fluxD C d b l h z s c t A B P R := by
  have hc := cross_cancel C d b l h hd hb hh
  unfold normSq density fluxD
  linear_combination -B^2*hd + z*c*(A^2+B^2)*hb + z*c*(A^2-B^2)*hh
    + z*s*A*B/2*hc - 8*z*l*B^2*ht + z^2*(A^2+B^2)*(s^2*hl+b^2*hs)

theorem pointwise (C d b l h z s c t A B P R : ℝ)
    (hd : d^2+2*C*d=4) (hb : 2*C*b=3*(l+1)) (hh : b*d-(l-1)=h)
    (hl : l^2=1+b^2) (hs : c^2+s^2=1) (ht : s*t=c)
    (h0 : 0 ≤ h) (hu : h ≤ 2/5) :
    ((C+d/2)^2+(z*b)^2)*(A^2+B^2) + fluxD C d b l h z s c t A B P R ≤
    normSq C d b l z s c t A B P R := by
  linarith only [divergence C d b l h z s c t A B P R hd hb hh hl hs ht,
    sharp_density h s z b (P-d*B) R A B h0 hu,
    (show 0 ≤ (5/9:ℝ)*(z*s)^2*(A^2+B^2) by positivity)]

theorem charge_pointwise (Q d z s c t A B P R : ℝ)
    (hq : 0 < Q) (h1 : Q < 1) (hp : 0 < d) (he : Q*d^2+3*d=4*Q)
    (hs : c^2+s^2=1) (ht : s*t=c) :
    let C := 3/(2*Q)
    let b := 2*Q/(1-Q^2)
    let l := 1+2*Q^2/(1-Q^2)
    let h := 6*d^2/(16-d^2)
    ((C+d/2)^2+(z*b)^2)*(A^2+B^2) + fluxD C d b l h z s c t A B P R ≤
    normSq C d b l z s c t A B P R := by
  intro C b l h
  have hn : 1-Q^2 ≠ 0 := by nlinarith
  have hr := h_range d hp (delta_lt_one Q d hq h1 hp he)
  exact pointwise C d b l h z s c t A B P R (shift_relation Q d hq.ne' he)
    (spin_relation Q hq.ne' hn) (by unfold b l h; linarith [h_formula Q d hq h1 hp he])
    (beta_square Q hn) hs ht hr.1.le hr.2.le

theorem integrated (L U k : ℝ) (w g J j : ℝ → ℝ) (hlu : L ≤ U)
    (hw : IntervalIntegrable w volume L U) (hg : IntervalIntegrable g volume L U)
    (hj : IntervalIntegrable j volume L U) (hd : ∀ x ∈ uIcc L U, HasDerivAt J (j x) x)
    (hbd : J U = J L) (hp : ∀ x ∈ Icc L U, k*w x+j x ≤ g x) :
    k*(∫ x in L..U, w x) ≤ ∫ x in L..U, g x := by
  have hi := intervalIntegral.integral_mono_on hlu ((hw.const_mul k).add hj) hg hp
  change (∫ x in L..U, k*w x+j x) ≤ _ at hi
  rw [intervalIntegral.integral_add (hw.const_mul k) hj, intervalIntegral.integral_const_mul,
    intervalIntegral.integral_eq_sub_of_hasDerivAt hd hj, hbd, sub_self, add_zero] at hi
  exact hi

theorem eigen_gap (C d b a ω lam ε mass norm : ℝ) (hm : 0 < mass) (he : ε^2=1)
    (hform : ((C+d/2)^2+(ε*a*ω*b)^2)*mass ≤ norm)
    (heig : norm=(lam-d/2)^2*mass) :
    (C+d/2)^2+a^2*b^2*ω^2 ≤ (lam-d/2)^2 := by
  rw [heig, show (ε*a*ω*b)^2=a^2*b^2*ω^2 by linear_combination a^2*b^2*ω^2*he] at hform
  exact le_of_mul_le_mul_right hform hm

theorem angular_inequality (C d b a ω lam ε : ℝ) (w g J j : ℝ → ℝ)
    (he : ε^2=1) (hw : IntervalIntegrable w volume 0 Real.pi)
    (hg : IntervalIntegrable g volume 0 Real.pi) (hj : IntervalIntegrable j volume 0 Real.pi)
    (hd : ∀ x ∈ uIcc 0 Real.pi, HasDerivAt J (j x) x) (hbd : J Real.pi = J 0)
    (hp : ∀ x ∈ Icc 0 Real.pi, ((C+d/2)^2+(ε*a*ω*b)^2)*w x+j x ≤ g x)
    (hm : 0 < ∫ x in (0:ℝ)..Real.pi, w x)
    (heig : (∫ x in (0:ℝ)..Real.pi, g x)=(lam-d/2)^2*(∫ x in (0:ℝ)..Real.pi, w x)) :
    (C+d/2)^2+a^2*b^2*ω^2 ≤ (lam-d/2)^2 :=
  eigen_gap C d b a ω lam ε _ _ hm he (integrated _ _ _ w g J j Real.pi_pos.le hw hg hj hd hbd hp) heig

noncomputable def primitive (C d b l h z : ℝ) (s c t A B : ℝ → ℝ) (x : ℝ) :=
  (l+(2+h)/4)*z*(s x*(A x)^2)+(-l+(4-h)/6)*z*(s x*(B x)^2)
    +((2*C+d)+2*z*b*c x)*(A x*B x)+4*(t x*(B x)^2)

theorem primitive_derivative (C d b l h z x P R : ℝ) (s c t A B : ℝ → ℝ)
    (hs : HasDerivAt s (c x) x) (hc : HasDerivAt c (-s x) x)
    (ht : HasDerivAt t (-1-(t x)^2) x) (he : s x*t x=c x)
    (ha : HasDerivAt A (P+3*t x*A x/2) x)
    (hb : HasDerivAt B (R+5*t x*B x/2) x) :
    HasDerivAt (primitive C d b l h z s c t A B)
      (fluxD C d b l h z (s x) (c x) (t x) (A x) (B x) P R) x := by
  have f1 := (hs.mul (ha.pow 2)).const_mul ((l+(2+h)/4)*z)
  have f2 := (hs.mul (hb.pow 2)).const_mul ((-l+(4-h)/6)*z)
  have f3 := ((hc.const_mul (2*z*b)).const_add (2*C+d)).mul (ha.mul hb)
  have f4 := (ht.mul (hb.pow 2)).const_mul 4
  unfold primitive fluxD
  convert (((f1.add f2).add f3).add f4) using 1
  simp only [Pi.pow_apply, Pi.mul_apply]
  rw [← he]
  ring

theorem regular_eigenmode (Q d a ω ε lam : ℝ) (s c t A B P R : ℝ → ℝ)
    (hq : 0 < Q) (h1 : Q < 1) (hp : 0 < d) (he : Q*d^2+3*d=4*Q) (hε : ε^2=1)
    (hjet : ∀ x ∈ Ioo 0 Real.pi, (c x)^2+(s x)^2=1 ∧ s x*t x=c x ∧
      HasDerivAt s (c x) x ∧ HasDerivAt c (-s x) x ∧ HasDerivAt t (-1-(t x)^2) x ∧
      HasDerivAt A (P x+3*t x*A x/2) x ∧ HasDerivAt B (R x+5*t x*B x/2) x) :
    let C := 3/(2*Q)
    let b := 2*Q/(1-Q^2)
    let l := 1+2*Q^2/(1-Q^2)
    let h := 6*d^2/(16-d^2)
    let z := ε*a*ω
    let w := fun x => (A x)^2+(B x)^2
    let g := fun x => normSq C d b l z (s x) (c x) (t x) (A x) (B x) (P x) (R x)
    let J := primitive C d b l h z s c t A B
    let j := fun x => fluxD C d b l h z (s x) (c x) (t x) (A x) (B x) (P x) (R x)
    IntervalIntegrable w volume 0 Real.pi → IntervalIntegrable g volume 0 Real.pi →
    IntervalIntegrable j volume 0 Real.pi → ContinuousOn J (Icc 0 Real.pi) →
    J Real.pi = J 0 → 0 < (∫ x in (0:ℝ)..Real.pi, w x) →
    (∫ x in (0:ℝ)..Real.pi, g x)=(lam-d/2)^2*(∫ x in (0:ℝ)..Real.pi, w x) →
    (C+d/2)^2+a^2*b^2*ω^2 ≤ (lam-d/2)^2 := by
  intro C b l h z w g J j hw hg hj hJ hbd hm heig
  let k := (C+d/2)^2+(z*b)^2
  have hd : ∀ x ∈ Ioo 0 Real.pi, HasDerivAt J (j x) x := by
    intro x hx
    obtain ⟨_,ht,hS,hC,hT,hA,hB⟩ := hjet x hx
    exact primitive_derivative C d b l h z x (P x) (R x) s c t A B hS hC hT ht hA hB
  have pt : ∀ x ∈ Ioo 0 Real.pi, k*w x+j x ≤ g x := by
    intro x hx
    exact charge_pointwise Q d z (s x) (c x) (t x) (A x) (B x) (P x) (R x)
      hq h1 hp he (hjet x hx).1 (hjet x hx).2.1
  have hi := intervalIntegral.integral_mono_on_of_le_Ioo Real.pi_pos.le
    ((hw.const_mul k).add hj) hg pt
  change (∫ x in (0:ℝ)..Real.pi, k*w x+j x) ≤ _ at hi
  rw [intervalIntegral.integral_add (hw.const_mul k) hj, intervalIntegral.integral_const_mul,
    intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le Real.pi_pos.le hJ hd hj,
    hbd, sub_self, add_zero] at hi
  exact eigen_gap C d b a ω lam ε _ _ hm hε hi heig

end Angular
