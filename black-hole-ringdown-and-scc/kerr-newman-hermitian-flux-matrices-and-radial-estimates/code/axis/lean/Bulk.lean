import Geometry
namespace KN
open AxisFactors
open scoped ComplexConjugate
set_option maxHeartbeats 1500000

theorem scalar_margin (G t : ℝ) (ht : 0 < t) :
    0 < G*(1/t)^2+(1-(1/t)^2)/2-3/2*(1/t) ↔ (3*t-t^2+1)/2 < G := by
  field_simp
  constructor <;> intro h <;> linarith

theorem threshold_iff (G : ℝ) :
    (∀ t : ℝ, 1 ≤ t → (3*t-t^2+1)/2 < G) ↔ 13/8 < G := by
  constructor
  · intro h
    linarith [h (3/2) (by norm_num)]
  · intro h t _
    exact lt_of_le_of_lt (growth_threshold t) h

theorem worst_y : (1:ℝ)-(1/(3/2))^2 = 5/9 := by norm_num

theorem threshold_orientation (G L f : ℝ) (hg : 13/8 < G) (hp : 0 < -L*f*G) : L*f < 0 := by
  have hh : 0 < G := by linarith
  have := (mul_pos_iff_of_pos_right hh).mp hp
  linarith

theorem fixed_ray_derivative (k U L rho : ℝ) (hr : 0 < rho) (hu : rho^2 = 1-k*U) :
    2*(-k*U*L/(2*rho))/(rho^2-1) = L/rho ∨ k*U = 0 := by
  by_cases h : k*U = 0
  · right; exact h
  left
  have hn : rho^2-1 ≠ 0 := by intro hh; apply h; linarith
  field_simp
  linarith [congrArg (fun x => x*L) hu]

theorem fixed_ray_margin (rho f fp rp L : ℝ) (hr : 0 < rho) :
    fp*rho^2+f*rho*rp + 3/2*L*f*rho = rho*(fp*rho+f*rp+3/2*(L/rho)*(f*rho)) := by
  field_simp

theorem no_indefinite_inference : ((-4:ℝ)*(2/3)^2+(1-(2/3)^2)/2+3/2*(2/3)) < 0 := by norm_num

theorem cone_plus (e f t : ℝ) (h : e^2-f^2*(1-t^2) = 1) :
    (e+f)^2 - (2*f*(e+f) - f^2*t^2) = 1 := by linarith

theorem gauge_base_det (e N b : ℝ) :
    (1:ℂ)*((e:ℂ)*N-b*Complex.I)-e*(-(N:ℂ)-e*b*Complex.I) =
      2*e*N+((e:ℂ)^2-1)*b*Complex.I := by ring

theorem gauge_normalized_det (e N b t : ℝ) (he : e^2 = 1) (ht : t^2=N) (hn : N ≠ 0) :
    (1/(t:ℂ))*(((e:ℂ)*N-b*Complex.I)/t)-(e/(t:ℂ))*((-(N:ℂ)-e*b*Complex.I)/t) = 2*e := by
  have hn' : (N:ℂ) ≠ 0 := by exact_mod_cast hn
  have he' : (e:ℂ)^2 = 1 := by exact_mod_cast he
  have ht' : (t:ℂ)^2 = N := by exact_mod_cast ht
  have ht0 : (t:ℂ) ≠ 0 := by intro h; rw [h] at ht'; simp [hn'.symm] at ht'
  field_simp
  rw [ht']
  linear_combination (b:ℂ)*Complex.I*he'

theorem gauge_shear (a b R p q d e : ℂ) :
    (a*p-b*d)*(a*e-b*R*q)-(a*q-b*e)*(a*d-b*R*p) =
      (a^2-b^2*R)*(p*e-q*d) := by ring

theorem gauge_extent (p q d e : ℂ) (v : ℝ) (hv : v^2 = 1) (h : p*e-q*d = 2*v) :
    Complex.normSq (p*e-q*d) = 4 := by
  rw [h]
  simp [Complex.normSq_apply]
  nlinarith

theorem gram_det (a b : ℝ) (p q d e : ℂ) :
    (a*Complex.normSq p+b*Complex.normSq d)*(a*Complex.normSq q+b*Complex.normSq e) -
    Complex.normSq ((a:ℂ)*conj p*q+(b:ℂ)*conj d*e) =
    a*b*Complex.normSq (p*e-q*d) := by
  simp [Complex.normSq_apply]
  ring

theorem bulk_exact_det (m k gp x : ℝ) (p q d e : ℂ) (h : Complex.normSq (p*e-q*d) = 4) :
    let a := -x*k*(-2*m*x*gp)
    (a*Complex.normSq p+2*gp*Complex.normSq d)*(a*Complex.normSq q+2*gp*Complex.normSq e) -
    Complex.normSq ((a:ℂ)*conj p*q+((2*gp:ℝ):ℂ)*conj d*e) = 16*k*m*x^2*gp^2 := by
  dsimp only
  rw [gram_det,h]
  ring

theorem det_off_trap (m k gp x : ℝ) (hm : 0 < m) (hk : 0 < k) (hg : 0 < gp) (hx : x ≠ 0) :
    0 < 16*k*m*x^2*gp^2 := by positivity

theorem det_zero_iff (m k gp x : ℝ) (hm : 0 < m) (hk : 0 < k) (hg : 0 < gp) :
    16*k*m*x^2*gp^2 = 0 ↔ x = 0 := by simp [mul_eq_zero,hm.ne',hk.ne',hg.ne']

theorem gram_column (a b : ℝ) (p q d e : ℂ) (ha : 0 < a) (hb : 0 < b)
    (h : p*e-q*d ≠ 0) : 0 < a*Complex.normSq p+b*Complex.normSq d := by
  by_cases hp : p = 0
  · have hd : d ≠ 0 := by intro hd; simp [hp,hd] at h
    simpa [hp] using mul_pos hb (Complex.normSq_pos.mpr hd)
  · exact add_pos_of_pos_of_nonneg (mul_pos ha (Complex.normSq_pos.mpr hp))
      (mul_nonneg hb.le (Complex.normSq_nonneg _))

theorem gram_sylvester (a b : ℝ) (p q d e z w : ℂ) (ha : 0 < a) (hb : 0 < b)
    (h : p*e-q*d ≠ 0) (hz : z ≠ 0 ∨ w ≠ 0) :
    0 < (a*Complex.normSq p+b*Complex.normSq d)*Complex.normSq z+
      2*(((a:ℂ)*conj p*q+(b:ℂ)*conj d*e)*w*conj z).re+
      (a*Complex.normSq q+b*Complex.normSq e)*Complex.normSq w := by
  apply sylvester _ _ _ _ _ (gram_column a b p q d e ha hb h) _ hz
  apply sub_pos.mp
  rw [gram_det]
  exact mul_pos (mul_pos ha hb) (Complex.normSq_pos.mpr h)

theorem bulk_triangle (A q R m k gp x : ℝ) (p b d e z w : ℂ)
    (ha : 0 ≤ A) (_hq : 0 ≤ q) (hs : A+q ≤ 1) (hr : 1 < R) (hc : c A q R = 0)
    (hm : m = (R-1)/(2*R*(R^2+A))) (hk : 0 < k) (hg : 0 < gp) (hx : x ≠ 0)
    (hdet : Complex.normSq (p*e-b*d) = 4) (hz : z ≠ 0 ∨ w ≠ 0) :
    0 < -x*k*(-2*m*x*gp)*Complex.normSq (p*z+b*w)+2*gp*Complex.normSq (d*z+e*w) ∧ m ≤ 1/16 := by
  have hm0 : 0 < m := by
    have hr0 : 0 < R := by linarith
    rw [hm]; exact div_pos (by linarith) (by positivity)
  have he : p*e-b*d ≠ 0 := by intro h; simp [h] at hdet
  have ht := trap_ge_two A q R ha hs hr hc
  exact ⟨bulk_positive _ _ _ _ _ _ _ _ (barrier_positive m k gp x hm0 hk hg hx) hg he hz,
    hm.symm ▸ maximum_bound A R ha ht⟩

theorem rank_one_kernel (gp : ℝ) (d e z w : ℂ) (hg : 0 < gp) :
    2*gp*Complex.normSq (d*z+e*w) = 0 ↔ d*z+e*w = 0 := by
  simp [mul_eq_zero,hg.ne']

theorem trap_null_vector (p q d e : ℂ) (h : p*e-q*d ≠ 0) :
    (e ≠ 0 ∨ -d ≠ 0) ∧ d*e+e*(-d) = 0 ∧ p*e+q*(-d) ≠ 0 := by
  refine ⟨?_, by ring, by simpa [sub_eq_add_neg] using h⟩
  by_contra! h0
  simp [h0.1,neg_eq_zero.mp h0.2] at h

theorem trap_nonzero (p q d e : ℂ) (gp : ℝ) (hg : 0 < gp) (h : p*e-q*d ≠ 0) :
    0 < 2*gp*Complex.normSq (d*(-q)+e*p) := by
  rw [show d*(-q)+e*p = p*e-q*d by ring]
  exact mul_pos (by positivity) (Complex.normSq_pos.mpr h)

theorem flux_negative_det (d C : ℝ) (hd : 0 < d) (hc : 0 < C) : -8*C*d^4 < 0 := by
  exact mul_neg_of_neg_of_pos (mul_neg_of_neg_of_pos (by norm_num) hc) (by positivity)

theorem physical_rescale (a d b c t : ℝ) (ht : t ≠ 0) :
    (a/t^3)*(d/t^5)-(b/t^4)^2-(c/t^4)^2 = (a*d-b^2-c^2)/(t^2)^4 := by field_simp

theorem flux_unit_det (a b c d t : ℝ) (ht : t ≠ 0) (h : b^2+c^2-a*d=t^2) :
    (a/t)*(d/t)-(b/t)^2-(c/t)^2 = -1 := by field_simp; linarith

theorem null_correction (a b c t : ℝ) (ht : t^2=b^2-4*a*c) (hn : b+t ≠ 0) :
    a+b*(-2*a/(b+t))+c*(-2*a/(b+t))^2 = 0 := by
  field_simp
  linear_combination a*ht

theorem real_potential_test (a b c : ℝ) (h : ∀ x y : ℝ, a*y+b*x+c=0) :
    a=0 ∧ b=0 ∧ c=0 := by
  have h0 := h 0 0
  have h1 := h 0 1
  have h2 := h 1 0
  constructor
  · linarith
  constructor <;> linarith

theorem source_current (a b c u v f g : ℝ) :
    a*(2*u*f)+2*b*(f*v+u*g)+c*(2*v*g) =
      2*((a*u+b*v)*f+(b*u+c*v)*g) := by ring

end KN
