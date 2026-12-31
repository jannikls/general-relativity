import Mathlib

/-! Algebraic certification. No geometric or convergence statements are assumed as axioms. -/
namespace Handedness
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 1600000

def co (x : ℝ) : ℝ := (1-x^2)/(1+x^2)
def si (x : ℝ) : ℝ := 2*x/(1+x^2)
def flip (x : ℝ) : ℝ := x^2/(1+x^2)

theorem quadrupole (m : ℝ) : 12*m/((2-1)*2*(2+1)*(2+2)) = m/2 := by ring

theorem phase (x : ℝ) :
    co x + x*si x = 1 ∧ si x - x*co x = x ∧ co x ^ 2 + si x ^ 2 = 1 := by
  have hp : 0 < 1+x^2 := by positivity
  unfold co si
  constructor
  · field_simp
    ring
  constructor <;> field_simp <;> ring

theorem trig (d : ℝ) (hd : Real.cos d ≠ 0) :
    co (Real.tan d) = Real.cos (2*d) ∧ si (Real.tan d) = Real.sin (2*d) := by
  have h := Real.sin_sq_add_cos_sq d
  have hp : 0 < 1 + (Real.sin d / Real.cos d)^2 := by positivity
  unfold co si
  rw [Real.tan_eq_sin_div_cos, Real.cos_two_mul, Real.sin_two_mul]
  constructor
  · apply (div_eq_iff hp.ne').mpr
    field_simp
    nlinarith [congrArg (fun u : ℝ => u * Real.cos d ^ 2) h]
  · apply (div_eq_iff hp.ne').mpr
    field_simp
    linear_combination -Real.sin d * h

theorem reflection (r s x : ℝ) :
    (r*co x-s*si x)*r + (s*co x+r*si x)*s = (r^2+s^2)*co x ∧
    (s*co x+r*si x)*r - (r*co x-s*si x)*s = (r^2+s^2)*si x := by
  constructor <;> ring

theorem helicity (x : ℝ) : ((co x-1)^2+(si x)^2)/4 = flip x := by
  have hp : 0 < 1+x^2 := by positivity
  unfold co si flip
  field_simp
  ring

theorem scatter (T R V U x : ℝ) (hf : T + R = 1) :
    V*(1-R*co x) - U*(-R*si x) = T*V + R*(2*flip x*V + si x*U) := by
  have hp : 0 < 1+x^2 := by positivity
  rw [show T = 1-R by linarith]
  unfold co si flip
  field_simp
  ring

theorem linear_witness (R x : ℝ) (hr : 0 < R) (hx : 0 < x) :
    0 < R*si x := by
  unfold si
  positivity

theorem circular_excess (R x : ℝ) (hr : 0 < R) (hx : 0 < x) :
    0 < R*(2*flip x) := by
  unfold flip
  positivity

theorem singleOdd (T R k : ℝ) (hf : T+R=1) :
    -k*(1-R) = (-1:ℝ)*k*T := by
  rw [show 1-R=T by linarith]
  ring

theorem oddProjection (T w : ℝ) : (-2/12)*(108/25*w*T) = -(18/25)*w*T := by ring

theorem mixedObstruction (ri rj ti tj : ℂ)
    (hi : Complex.normSq ri + Complex.normSq ti = 1)
    (hj : Complex.normSq rj + Complex.normSq tj = 1) :
    Complex.normSq (ri-rj) + Complex.normSq (ti-tj) =
    2 * (1 - (ri*star rj + ti*star tj).re) := by
  simp only [Complex.normSq_apply, Complex.sub_re, Complex.sub_im, Complex.add_re,
    Complex.mul_re, Complex.star_def, Complex.conj_re, Complex.conj_im] at *
  linear_combination hi + hj

theorem wronskian (A B w x y : ℂ) :
    x*((B-w^2)*y) - (A-w^2)*x*y = (B-A)*x*y := by ring

-- The two Darboux potentials are F² ∓ F' - k², k=n(n+1)/3.
theorem potentials (r n : ℝ) (hr : 0 < r) (hn : 0 < n) :
    let f := 1-2/r
    let k := n*(n+1)/3
    let F := k + 3*f/(r*(n*r+3))
    let D := 3*f*(2/r^2/(r*(n*r+3)) - f*(2*n*r+3)/(r*(n*r+3))^2)
    F^2-D-k^2 = f*((2*n+2)/r^2-6/r^3) ∧
    F^2+D-k^2 = 2*f*(n^2*(n+1)*r^3+3*n^2*r^2+9*n*r+9)/(r^3*(n*r+3)^2) := by
  have hp : 0 < n*r+3 := by positivity
  dsimp only
  constructor <;> field_simp <;> ring

theorem intertwine (F D E k w u v : ℝ) :
    let A := F^2-D-k^2-w^2
    let B := F^2+D-k^2-w^2
    (2*F*D-E)*u+A*v+E*u+2*D*v+F*(A*u) = B*(v+F*u) := by
  dsimp only
  ring

theorem angular (x : ℝ) :
    (1-x^2)*3*3 = 18/7*3 + (-6/35)*((105*x^2-15)/2) := by ring

theorem coefficients :
    (18/7:ℝ)/6 = 3/7 ∧ (-6/35:ℝ)/20 = -3/350 := by norm_num

theorem ratioAll (a : ℝ) :
    (3/7*a)*(3/Real.sqrt 5) = -30*Real.sqrt 5*((-3/350)*a) := by
  have h : Real.sqrt 5 ≠ 0 := by positivity
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  field_simp
  rw [h5]
  ring

theorem ratio (a : ℝ) (ha : a ≠ 0) :
    ((3/7*a)*(3/Real.sqrt 5)) / ((-3/350)*a) = -30*Real.sqrt 5 := by
  apply (div_eq_iff (by exact mul_ne_zero (by norm_num) ha)).mpr
  exact ratioAll a

theorem limitWeights (a b c h l : ℝ) :
    ((a + 100*h*(b+2*l*c)) - 20*(a+10*h*(b+l*c)) + 100*(a+h*b))/81 = a := by
  ring

end
end Handedness

-- axiom report
#print axioms Handedness.quadrupole
#print axioms Handedness.phase
#print axioms Handedness.trig
#print axioms Handedness.reflection
#print axioms Handedness.helicity
#print axioms Handedness.scatter
#print axioms Handedness.linear_witness
#print axioms Handedness.circular_excess
#print axioms Handedness.singleOdd
#print axioms Handedness.oddProjection
#print axioms Handedness.mixedObstruction
#print axioms Handedness.wronskian
#print axioms Handedness.potentials
#print axioms Handedness.intertwine
#print axioms Handedness.angular
#print axioms Handedness.coefficients
#print axioms Handedness.ratioAll
#print axioms Handedness.ratio
#print axioms Handedness.limitWeights
