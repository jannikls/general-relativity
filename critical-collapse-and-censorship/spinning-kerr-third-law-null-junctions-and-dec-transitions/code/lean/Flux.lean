import Mathlib
open MeasureTheory
noncomputable section
namespace Flux
set_option maxHeartbeats 1000000

theorem affine_moment {f g h : ℝ → ℝ}
    (hf : ∀ t ∈ Set.uIcc (0:ℝ) 1, HasDerivAt f (g t) t)
    (hg : ∀ t ∈ Set.uIcc (0:ℝ) 1, HasDerivAt g (h t) t)
    (ig : IntervalIntegrable g volume 0 1) (ih : IntervalIntegrable h volume 0 1) :
    (∫ t in (0:ℝ)..1, t*h t) = g 1 - (f 1 - f 0) := by
  have a := intervalIntegral.integral_mul_deriv_eq_deriv_mul
    (u := fun t : ℝ => t) (u' := fun _ => (1:ℝ)) (v := g) (v' := h)
    (a := 0) (b := 1) (fun t _ => hasDerivAt_id' t) hg (by simp) ih
  simpa [intervalIntegral.integral_eq_sub_of_hasDerivAt hf ig] using a

theorem concavity {s T p : ℝ} (ht : 0 ≤ T) (hp : 0 ≤ p) :
    -(s^2+8*Real.pi*T)*p/2 ≤ 0 := by
  rw [neg_mul,neg_div]
  exact neg_nonpos.mpr (by positivity)

theorem gain {i f m : ℝ} (hi : i ≤ f) (hr : m*f ≤ i) :
    (1+m)*f*(f-i) ≤ f^2-i^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hi) (sub_nonneg.mpr hr)]

theorem moment_budget {i f m v b : ℝ} (hm : 0 ≤ m) (hf : 0 ≤ f)
    (hi : i ≤ f) (hr : m*f ≤ i) (hv : 0 ≤ v) (hb : b ≤ f*(f-i-v)) :
    (1+m)*b ≤ f^2-i^2 := by
  have e := mul_le_mul_of_nonneg_left hb (show 0 ≤ 1+m by positivity)
  have e' := mul_nonneg (show 0 ≤ (1+m)*f by positivity) hv
  linarith [gain hi hr]

theorem projected_dec {p q a b k n : ℝ} (h : p^2+q^2 ≤ 2*k*n) :
    (a*p+b*q)^2 ≤ 2*k*n*(a^2+b^2) := by
  nlinarith [sq_nonneg (a*q-b*p),mul_le_mul_of_nonneg_right h
    (show 0 ≤ a^2+b^2 by positivity)]

theorem zero_spin_flux {p q k : ℝ} (h : p^2+q^2 ≤ 2*k*0) : p=0 ∧ q=0 := by
  constructor <;> nlinarith [sq_nonneg p,sq_nonneg q]

theorem weighted_product {l k n f : ℝ} (hl : 0 < l) :
    4*(l*k/2)*(n*f/l)=2*k*n*f := by
  field_simp
  ring

theorem cauchy_pair (a b c d : ℝ) :
    (a*c+b*d)^2 ≤ (a^2+b^2)*(c^2+d^2) := by
  nlinarith [sq_nonneg (a*d-b*c)]

theorem young_sharp {w b s : ℝ} (hw : 0 ≤ w) (hb : 0 ≤ b) :
    s*(2*Real.sqrt (b*w)-s*b) ≤ w := by
  rw [Real.sqrt_mul hb]
  have h := sq_nonneg (Real.sqrt w-s*Real.sqrt b)
  rw [sub_sq, mul_pow,Real.sq_sqrt hw,Real.sq_sqrt hb] at h
  linarith

theorem integrated_flux {j0 j1 b w : ℝ} (h : |j1-j0| ≤ 2*Real.sqrt (b*w)) :
    |j1|-|j0| ≤ 2*Real.sqrt (b*w) := by
  exact (abs_sub_abs_le_abs_sub j1 j0).trans h

def deficit (a j : ℝ) := a-|j|

theorem deficit_change (a0 a1 j0 j1 : ℝ) :
    a1-a0+(deficit a0 j0-deficit a1 j1)=|j1|-|j0| := by unfold deficit; ring

theorem drop {m y d b w : ℝ} (hm : 0 ≤ m) (hb : 0 ≤ b) (hw : 0 ≤ w)
    (budget : (1+m)*b ≤ y) (flux : y+d ≤ 2*Real.sqrt (b*w)) :
    (1+m)*d ≤ w := by
  have hs : 0 < 1+m := by positivity
  have hd : d ≤ 2*Real.sqrt (b*w)-(1+m)*b := by linarith
  exact (mul_le_mul_of_nonneg_left hd hs.le).trans (young_sharp hw hb)

theorem axisymmetric {m a0 a1 j0 j1 b w : ℝ}
    (hm : 0 ≤ m) (hb : 0 ≤ b) (hw : 0 ≤ w)
    (budget : (1+m)*b ≤ a1-a0) (flux : |j1-j0| ≤ 2*Real.sqrt (b*w)) :
    (1+m)*(deficit a0 j0-deficit a1 j1) ≤ w := by
  apply drop hm hb hw budget
  rw [deficit_change]
  exact integrated_flux flux

theorem vacuum {a0 a1 j0 j1 : ℝ} (h : j1=j0) (hA : a0 ≤ a1)
    (hd : 0 < deficit a0 j0) : 0 < deficit a1 j1 := by
  unfold deficit at *
  rw [h]; linarith

theorem kerr_gap {a m : ℝ} (h : |a| < m) :
    0 < m*(m+Real.sqrt (m^2-a^2)) - |a*m| := by
  have hm := lt_of_le_of_lt (abs_nonneg a) h
  rw [abs_mul,abs_of_pos hm]
  nlinarith [mul_pos (sub_pos.mpr h) hm,mul_nonneg hm.le (Real.sqrt_nonneg (m^2-a^2))]

theorem extremal_gap {a m : ℝ} (hm : 0 ≤ m) (h : |a|=m) :
    m*(m+Real.sqrt (m^2-a^2)) - |a*m|=0 := by
  rw [abs_mul,h,abs_of_nonneg hm,show a^2=m^2 by rw [← h,sq_abs]]
  simp

theorem duration {mu d w peak time : ℝ} (hp : 0 < peak) (h : (1+mu)*d ≤ w)
    (hw : w ≤ peak*time) : (1+mu)*d/peak ≤ time := by
  rw [div_le_iff₀ hp,mul_comm time]
  exact h.trans hw

theorem determinant_gap {k n p q R m h : ℝ} (hk : 0 < k)
    (hv : R*n=(p^2+q^2)/(2*k)+m*h) :
    2*k*R*n-(p^2+q^2)=2*k*m*h := by
  have he := (eq_div_iff (by positivity : 2*k ≠ 0)).mp (show R*n-m*h=(p^2+q^2)/(2*k) by linarith)
  linarith

theorem bump_pos {t : ℝ} (ht : 0 < t) (hu : t < 1) : 0 < t*(1-t) :=
  mul_pos ht (sub_pos.mpr hu)

theorem focused {t L Q : ℝ} (ht : 0 < t) (hu : t < 1) (hl : 0 < L) (hq : 0 < Q) :
    0 < t*(1-t)*Q/L^2 := div_pos (mul_pos (bump_pos ht hu) hq) (by positivity)

theorem reserve {k n p q R m h : ℝ} (hk : 0 < k) (hm : 0 < m) (hh : 0 < h)
    (hv : R*n=(p^2+q^2)/(2*k)+m*h) : p^2+q^2 < 2*k*R*n := by
  apply sub_pos.mp
  rw [determinant_gap hk hv]
  positivity

theorem interior_kn {k n p q R : ℝ} (hk : 0 < k) (hr : 0 < R)
    (h : p^2+q^2 < 2*k*R*n) : 0 < n := by
  by_contra! hle
  have := mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ 2*k*R by positivity) hle
  nlinarith [sq_nonneg p,sq_nonneg q]

theorem dust_pair {a b k : ℝ} (ha : 0 < a) (hb : 0 < b) (hk : 0 < k) :
    0 < a*b/k := by positivity

theorem dust_future {A B P z : ℝ} (hb : 0 < B) (h : P^2 < 2*A*B) :
    0 < A+B*z^2/2-P*z := by
  apply pos_of_mul_pos_right _ hb.le
  nlinarith [sq_nonneg (B*z-P)]

theorem mass_monotone {r s M N : ℝ} (hs : 0 < s) (hm : M ≤ N) :
    (r-2*N)/s ≤ (r-2*M)/s := div_le_div_of_nonneg_right (by linarith) hs.le

theorem endpoint_vacuum (n : ℝ) : ¬ (0:ℝ)^2 < 2*0*n := by simp

theorem term_factor (a t : ℝ) :
    (1-t^2)^2*a+4*t*(1-t^2)=
    (1-t)*(1+t)*(a*(1-t^2)+4*t) := by ring

theorem taylor_midpoint (f d r h : ℝ) :
    (f+d*h+r)+(f-d*h+r)=2*f+2*r := by ring

theorem interval_error {a b s w : ℝ} (ha : |a| ≤ s) (hb : |b| ≤ w) :
    |a*b| ≤ s*w := by
  rw [abs_mul]
  exact mul_le_mul ha hb (abs_nonneg b) ((abs_nonneg a).trans ha)

theorem unit_bump : (∫ t in (0:ℝ)..1, 6*t*(1-t)) = 1 := by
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

theorem completion_square {A B C D P p q : ℝ} (hb : 0 < B) (hc : 0 < C) :
    A+B*(p^2+q^2)/2-P*(p+q)-D*p*q+C*(p*q)^2/4 =
    (A-P^2/(2*B)-(B+D)^2/C) + (B*(p+q)-P)^2/(2*B) +
    (C*p*q-2*(B+D))^2/(4*C) := by
  field_simp
  ring

theorem completion {A B C D P p q : ℝ} (hb : 0 < B) (hc : 0 < C)
    (margin : 0 < A-P^2/(2*B)-(B+D)^2/C) :
    0 < A+B*(p^2+q^2)/2-P*(p+q)-D*p*q+C*(p*q)^2/4 := by
  rw [completion_square hb hc]
  positivity

theorem choose_nn {A B C D P : ℝ} (hb : 0 < B) (hc : 0 < C)
    (h : 2*B*(B+D)^2 < (2*A*B-P^2)*C) :
    0 < A-P^2/(2*B)-(B+D)^2/C := by
  field_simp
  linarith

theorem deficit_round (R : ℝ) : deficit (R^2/2) 0 = R^2/2 := by simp [deficit]
end Flux
