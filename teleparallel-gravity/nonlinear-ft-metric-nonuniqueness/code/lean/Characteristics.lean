import Mathlib
noncomputable section
namespace Characteristics
set_option autoImplicit false

def evenCoeff (r k X : ℝ) := r*(k-3*X)/2
def oddCoeff (r k X μ : ℝ) := r*((1/2+3*μ)*k+3*X/2)

theorem signed_minor (A P Q l : ℝ) :
    Q*l*(P*l)-P*l*(Q*l)=0 ∧ -Q*l*A+A*(Q*l)=0 ∧ P*l*A-A*(P*l)=0 := by
  constructor
  · ring
  constructor <;> ring

theorem transverse (r J c k X h p : ℝ) (mass : J^2=2*r*k+c^2)
    (scalar : r*(J*h-c*p) = -3*X-k) :
    2*(c*(r^2*p+c)+J*(-J-r^2*h)) = -4*evenCoeff r k X := by
  unfold evenCoeff
  linear_combination -2 * mass - 2*r * scalar

theorem bordered_pairing (z S l p g q h J c r E : ℝ)
    (cross : 2*r^2*(c*(p+q)+J*(g-h)) = -4*E) :
    (z*S)*(4*S)+z*J*l*(2*r^2*(h-g)*l)+(-z*c)*l*(2*r^2*(p+q)*l)
      = 4*z*(S^2+E*l^2) := by
  linear_combination -z*l^2 * cross

theorem moving_axes (Q P U V a b : ℝ) :
    (Q*U-P*V+(Q*a-3*P*b)/2 =
      Q*(U-a/2)-P*(V+b/2)+(Q*a-P*b)) ∧
    (P*U-Q*V-(P*a+Q*b)/2 = P*(U-a/2)-Q*(V+b/2)) := by
  constructor <;> ring

theorem odd_elimination (P Q u v du dv Y r B : ℝ)
    (one : -r*dv+P*Y+Q*u-P*v+r*B=0)
    (two : r*du+Q*Y+P*u-Q*v=0) :
    r*(P*du+Q*dv) = -(P^2-Q^2)*u+r*Q*B := by
  linear_combination P * two - Q * one

theorem differentiate (P Q u v dP dQ r : ℝ) :
    Q*(r*(dP*u+dQ*v)-(P^2-Q^2)*u) =
      (r*(Q*dP-P*dQ)-Q*(P^2-Q^2))*u+r*dQ*(P*u+Q*v) := by
  ring

theorem scale_cancellation (z dz J c dJ dc : ℝ) :
    (-z*c)*(dz*J+z*dJ)-(z*J)*(-dz*c-z*dc) = z^2*(J*dc-c*dJ) := by
  ring

theorem odd_reduction (r k X μ c F Fr : ℝ)
    (mass : F = 2*r*k+c^2) (speed : r*Fr=2*r*k-6*r*X+6*μ*c^2) :
    r*Fr/2-3*μ*F-(F-c^2) = -2*oddCoeff r k X μ := by
  unfold oddCoeff
  linear_combination speed / 2 - (3*μ+1) * mass

theorem null_signs (r X μ : ℝ) (hr : 0 < r) (hx : 0 < X) :
    0 < oddCoeff r 0 X μ ∧ oddCoeff r 0 X μ = -evenCoeff r 0 X := by
  unfold oddCoeff evenCoeff
  constructor
  · rw [mul_zero,zero_add]; positivity
  · ring

theorem turn_coefficients (r M a μ : ℝ) :
    evenCoeff r (-a*M) (M*(1+a)) = r*M*(-3/2-2*a) ∧
    oddCoeff r (-a*M) (M*(1+a)) μ = r*M*(3/2+(1-3*μ)*a) := by
  unfold evenCoeff oddCoeff
  constructor <;> ring

theorem turn_threshold (r M a : ℝ) (hr : 0 < r) (hm : 0 < M) :
    0 < oddCoeff r (-a*M) (M*(1+a)) 1 ↔ a < 3/4 := by
  rw [(turn_coefficients r M a 1).2,mul_pos_iff_of_pos_left (mul_pos hr hm)]
  constructor <;> intro h <;> linarith

theorem symmetric_source (P Q U V n0 n1 : ℝ) :
    n0*((Q*U-P*V)+(P*V+Q*U))+n1*((-P*U+Q*V)-(P*U+Q*V)) =
      -2*(P*n1-Q*n0)*U := by ring

theorem momentum (N φ δ : ℝ) (hn : 2 < N^2) (hφ : φ ≠ 0) :
    φ*(N-2/N)*(-2*δ/(φ*(N-2/N))) = -2*δ := by
  have n : N ≠ 0 := by intro h; rw [h] at hn; norm_num at hn
  have m : N-2/N ≠ 0 := sub_ne_zero.mpr (by
    intro e
    have d := (eq_div_iff n).mp e
    nlinarith)
  exact mul_div_cancel₀ _ (mul_ne_zero hφ m)

theorem growing_state (r δ γ z O : ℝ) (disp : (r*δ*γ)^2=z^2*O) :
    -(-2*r*δ*γ)/2 = r*δ*γ ∧ -2*z^2*O=r*δ*γ*(-2*r*δ*γ) := by
  constructor
  · ring
  · linear_combination 2 * disp

theorem angular_gap (S l O : ℝ) (ho : 0 < O) (hl : l ≠ 0) :
    0 < S^2+O*l^2 := by positivity

end Characteristics
