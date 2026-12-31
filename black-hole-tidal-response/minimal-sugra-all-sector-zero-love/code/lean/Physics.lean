import Mathlib
namespace Audit
set_option maxHeartbeats 3000000

theorem source_nonzero (b s l : ℝ) (hb : b > s) (hs : 0 < s) (hl : 2 ≤ l) :
    3*l^2*(l-1)*(s-b)^4/(b^6*s^4*(l+1)^3) ≠ 0 := by
  have hb' : 0 < b := by linarith
  have h : s-b ≠ 0 := by linarith
  have h' : 0 < l-1 := by linarith
  positivity

theorem decaying_nonzero (b s l : ℝ) (hb : b > s) (hs : 0 < s) (hl : 2 ≤ l) :
    3*(s-b)^4*(l+1)^2*(l+2)/(b^6*l^3*s^4) ≠ 0 := by
  have hb' : 0 < b := by linarith
  have h : s-b ≠ 0 := by linarith
  positivity

theorem connection (n : ℕ) :
    (2:ℝ)^(-(2*(n:ℝ)+1)) * Real.Gamma (-(n:ℝ)-1/2) * Real.Gamma ((n:ℝ)+1) /
      (Real.Gamma ((n:ℝ)+1/2) * Real.Gamma (-(n:ℝ))) = 0 := by
  rw [Real.Gamma_neg_nat_eq_zero]
  simp

abbrev Mat := Matrix (Fin 4) (Fin 4) ℝ
theorem matrix_response (A B C R G : Mat) (hA : A.det ≠ 0)
    (log : A * C = 0) (run : G * A = B * C)
    (finite : R * A = (0:ℝ) • B + B * C) : G = 0 ∧ R = 0 := by
  have hu : IsUnit A.det := isUnit_iff_ne_zero.mpr hA
  have hc : C = 0 := by
    calc
      C = (A⁻¹ * A) * C := by rw [Matrix.nonsing_inv_mul A hu, one_mul]
      _ = 0 := by rw [mul_assoc, log, mul_zero]
  simp only [hc, zero_smul, mul_zero, add_zero] at run finite
  constructor
  · rw [← mul_one G, ← Matrix.mul_nonsing_inv A hu, ← mul_assoc, run, zero_mul]
  · rw [← mul_one R, ← Matrix.mul_nonsing_inv A hu, ← mul_assoc, finite, zero_mul]

theorem legendre_cap (l n : ℝ) :
    l*(l+1)-n*(n+1) = (l-n)*(l+n+1) := by ring

theorem electric_derivative (x L J K T : ℝ)
    (h : (x^2-1)*T+4*x*K+(2-L)*J=0) :
    (x-1)^2*((x+1)*T+2*K)+2*(x-1)*((x+1)*K+J)-L*(x-1)*J=0 := by
  linear_combination (x-1)*h

theorem electric_two (x L K T U : ℝ)
    (h : (x^2-1)*U+6*x*T+(6-L)*K=0) :
    (x^2-1)*((x^2-1)*U+4*x*T+2*K)+2*x*((x^2-1)*T+2*x*K)-
      (L*(x^2-1)+4)*K=0 := by
  linear_combination (x^2-1)*h

theorem pole_order (l : ℤ) (hl : 2 ≤ l) : -l < -1 ∧ -l-1 < -2 := by omega

theorem gh_density (z v : ℝ) (h : 0 < z*v) : (z*v)*(z*v)⁻¹ = 1 :=
  mul_inv_cancel₀ h.ne'

theorem gh_invariant_symbol (z v t u a b x y w : ℝ) (h : 0 < z*v)
    (ht : t=0) (hu : u=0) :
    (z*v)*(-z^2*t^2+v/z*(u-a*t)^2+((x-b*u)^2+y^2+w^2)/(z*v)) =
    x^2+y^2+w^2 := by
  subst t
  subst u
  simp only [mul_zero, sub_zero, zero_pow, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
    add_zero, zero_add]
  rw [mul_comm, div_mul_cancel₀ _ h.ne']

theorem gh_multipole (l : ℕ) (g d : ℝ) (hd : d=0) (x : ℝ) :
    g*x^l+d/x^(l+1)=g*x^l := by simp [hd]

theorem shift (d u : ℝ) (h : u+d*d^2/4=0) : u= -d^3/4 := by linarith
theorem response (d M : ℝ) (hm : M ≠ 0) :
    (M*d*(-d^3/4)/2)/(2*M^5) = -(d/M)^4/16 := by field_simp; ring
theorem midpoint (d M : ℝ) (hm : M ≠ 0) :
    -(d/M)^4/16 = -(M*d^2/4/M^3)^2 := by field_simp; ring
theorem recenter (d a b : ℝ) :
    (a+b)^2*d^2/4-((a-b)*d/2)^2 = a*b*d^2 := by ring
theorem negative (d M : ℝ) (hd : 0 < d) (hm : 0 < M) : -(d/M)^4/16 < 0 := by
  have hh : 0 < (d/M)^4 := by positivity
  linarith
theorem moduli (t : ℝ) :
    (1:ℝ)/2-(-t/2-t^3)+3/2*(t*(-1)-1/3)=t*(t^2-1) := by ring
theorem exact_example : -((13:ℝ)/27)^4/16 = -28561/8503056 := by norm_num
theorem coercive (t : ℝ) (ht : 0 ≤ t) (hx : t ≤ 1) :
    2*t/(1+t) ≤ 2*t-t^2 := by
  rw [div_le_iff₀ (by linarith : 0 < 1+t)]
  nlinarith [mul_nonneg (sq_nonneg t) (sub_nonneg.mpr hx)]
#print axioms source_nonzero
#print axioms decaying_nonzero
#print axioms connection
#print axioms matrix_response
#print axioms legendre_cap
#print axioms electric_derivative
#print axioms electric_two
#print axioms pole_order
#print axioms gh_density
#print axioms gh_invariant_symbol
#print axioms gh_multipole
#print axioms shift
#print axioms response
#print axioms midpoint
#print axioms recenter
#print axioms negative
#print axioms moduli
#print axioms exact_example
#print axioms coercive
end Audit
