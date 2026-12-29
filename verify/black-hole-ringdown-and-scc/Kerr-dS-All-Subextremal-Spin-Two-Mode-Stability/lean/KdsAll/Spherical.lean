import KdsAll.Angular

/-!
Pointwise form calculation. The spherical test is used through its logarithmic
derivative. After integration by parts the discarded term is a square.
-/
namespace KdsAll.Charts
noncomputable section

def p (u : ℝ) := 1-u^2
def g (α u : ℝ) := 1+α*u^2

/-- Potential of −H for spin −2, with T = z(1-u²)−(1+α)m. -/
def angularPotential (m z α u : ℝ) :=
  (z*p u - (1+α)*m - (-2*u+2*α*u-4*α*u^3))^2 / (p u*g α u)
    - 8*u*z - 3*(-2+2*α-12*α*u^2)/2

def sphericalPotential (m z u : ℝ) :=
  (m-2*u)^2 / p u + 3 - 2*(m+2*u)*z + p u*z^2

def errorTerm (m z u : ℝ) := 2*(m+2*u)*z+u^2*z^2

variable {m z α u : ℝ}

theorem sphere_pos (hu : |u| < 1) : 0 < p u := by
  unfold p
  nlinarith [sq_abs u, abs_nonneg u]

set_option maxHeartbeats 1500000

/-- Real pencil for L in (1), with z=aω. -/
def pencil (m z α τ u : ℝ) :=
  angularPotential m 0 α u + (1+α)/g α u *
    ((-4*u+2*α*m*u^2)*τ*z-u^2*z^2) - 2*(1+α)*m*τ*z + z^2

theorem pencil_coefficients (ha : 0 ≤ α) (m z τ u : ℝ) :
    pencil m z α τ u = angularPotential m 0 α u -
      2*(1+α)*(m+2*u)/g α u*τ*z + p u/g α u*z^2 := by
  have hg : 0 < g α u := by unfold g; positivity
  unfold pencil
  field_simp
  unfold p g
  ring

theorem pencil_physical (ha : 0 ≤ α) (hu : |u| < 1) (m z : ℝ) :
    pencil m z α 1 u = angularPotential m z α u := by
  have hp := sphere_pos hu
  have hg : 0 < g α u := by unfold g; positivity
  rw [pencil_coefficients ha]
  unfold angularPotential
  field_simp
  unfold p g
  ring

theorem pencil_interpolation (ha : 0 ≤ α) (hu : |u| < 1) (m z τ : ℝ) :
    pencil m (τ*z) α τ u =
      τ^2*angularPotential m z α u + (1-τ^2)*angularPotential m 0 α u := by
  rw [← pencil_physical ha hu m z, pencil_coefficients ha, pencil_coefficients ha]
  ring

/-- Spin +2 at the reflected angular coordinate. -/
theorem spin_reflect (m z α u : ℝ) :
    (z*p (-u)-(1+α)*m+(-2*(-u)+2*α*(-u)-4*α*(-u)^3))^2 / (p (-u)*g α (-u))
      +8*(-u)*z-3*(-2+2*α-12*α*(-u)^2)/2 = angularPotential m z α u := by
  unfold angularPotential p g
  ring

theorem form_identity (ha : 0 ≤ α) (hu : |u| < 1) (m z : ℝ) :
    angularPotential m z α u - sphericalPotential m z u =
      α*u^2*(m-2*u)^2/p u + α^2*p u*(m+2*u)^2/g α u +
      α*(2*m^2+10*u^2-p u*errorTerm m z u/g α u)-3*α := by
  have hp := sphere_pos hu
  have hg : 0 < g α u := by unfold g; positivity
  unfold angularPotential sphericalPotential errorTerm
  field_simp
  unfold p g
  ring

theorem error_bound (ha : 0 ≤ α) (hu : |u| < 1) (hz : 0 ≤ z) (hm : 0 ≤ m) :
    p u * errorTerm m z u / g α u ≤ 2*m*z*(1-u^2) + 4*|u| *z + u^2*z^2 := by
  have hp := sphere_pos hu
  have hg : 0 < g α u := by unfold g; positivity
  have h : p u * errorTerm m z u ≤ p u * (2*m*z+4*|u| *z+u^2*z^2) := by
    apply mul_le_mul_of_nonneg_left _ hp.le
    unfold errorTerm
    linarith only [mul_le_mul_of_nonneg_right (le_abs_self u) hz]
  rw [div_le_iff₀ hg]
  apply h.trans
  calc
    _ ≤ 2*m*z*(1-u^2) + 4*|u| *z + u^2*z^2 := by
      unfold p
      linarith only [show 0 ≤ u^2*(4*|u| *z+u^2*z^2) by positivity]
    _ ≤ _ := by
      have hp' : 0 < 1-u^2 := hp
      exact le_mul_of_one_le_right (by positivity) (show 1 ≤ g α u by
        unfold g
        exact le_add_of_nonneg_right (by positivity))

theorem square_bound (hz : 0 ≤ z) (hm : 2*z ≤ m) (u : ℝ) :
    9/10*m^2 ≤ 2*m^2-2*m*z-4*z*|u|+(10+2*m*z-z^2)*u^2 := by
  have h1 : 0 ≤ m := by linarith
  have h2 : 0 ≤ 2*m*z-z^2 := by nlinarith
  linarith only [mul_le_mul_of_nonneg_left hm h1, mul_le_mul_of_nonneg_right hm (abs_nonneg u),
    mul_nonneg h2 (sq_nonneg u), sq_nonneg (m-10*|u|), sq_abs u]

/-- Difference of the two K forms at the same frequency. Both derivative and
potential terms are included. s and t are the squared norms of S and S'. -/
theorem angular_bound (ha : 0 ≤ α) (hu : |u| < 1) (hz : 0 ≤ z)
    (hm : 2*z ≤ m) {s t : ℝ} (hs : 0 ≤ s) (ht : 0 ≤ t) :
    9/10*α*m^2*s ≤
      (p u*g α u*t + (angularPotential m z α u - 3*(1-α))*s) -
      (p u*t + (sphericalPotential m z u - 3)*s) := by
  have hp := sphere_pos hu
  have hg : 0 < g α u := by unfold g; positivity
  have h₀ : 0 ≤ α*u^2*(m-2*u)^2/p u := by positivity
  have h₁ : 0 ≤ α^2*p u*(m+2*u)^2/g α u := by positivity
  have h₂ : 0 ≤ p u*g α u*t-p u*t := by
    unfold g
    linarith only [show 0 ≤ p u*α*u^2*t by positivity]
  have h₃ : 9/10*α*m^2 ≤ angularPotential m z α u-sphericalPotential m z u +3*α := by
    rw [form_identity ha hu]
    linarith only [h₀, h₁, mul_le_mul_of_nonneg_left (square_bound hz hm u) ha,
      mul_le_mul_of_nonneg_left (error_bound ha hu hz (by linarith : 0 ≤ m)) ha]
  linarith only [h₂, mul_le_mul_of_nonneg_right h₃ hs]

/-- The polar factors are (1-u)^((ℓ-b)/2) (1+u)^((ℓ+b)/2).
The last summand is the derivative of the added exponential's exponent. -/
def logSlope (m u t : ℝ) :=
  (min m 2 - max m 2*u)/p u + t

def logSlopeD (m u t' : ℝ) :=
  (-max m 2*p u + 2*u*(min m 2-max m 2*u))/(p u)^2 + t'

def quotient (m z u t t' : ℝ) :=
  2*u*logSlope m u t - p u*((logSlope m u t)^2 + logSlopeD m u t') +
  sphericalPotential m z u

def lin (m z : ℝ) := 2*z/(max m 2+1)

theorem jacobi (hu : |u| < 1) (m z : ℝ) :
    quotient m z u (lin m z) 0 =
      lower m z 0 + p u*z^2*(1-4/(max m 2+1)^2) := by
  have hp := sphere_pos hu
  unfold quotient logSlope logSlopeD sphericalPotential lin lower
  rcases le_total m 2 with hm|hm
  · rw [max_eq_right hm, min_eq_left hm]
    field_simp
    unfold p
    ring
  · have mp : 0 < m := by linarith
    rw [max_eq_left hm, min_eq_right hm]
    field_simp
    unfold p
    ring

theorem jacobi_bound (hu : |u| < 1) (m z : ℝ) :
    lower m z 0 ≤ quotient m z u (lin m z) 0 := by
  rw [jacobi hu]
  have hp := sphere_pos hu
  have h : 2 ≤ max m 2 := le_max_right _ _
  have aux : 0 ≤ 1 - 4/(max m 2+1)^2 := by
    rw [sub_nonneg, div_le_iff₀ (by nlinarith)]
    nlinarith
  exact le_add_of_nonneg_right (by positivity)

/-- Pointwise integration-by-parts identity. b is the test logarithmic
derivative, b' its derivative. The right hand side is (p b S²)'. -/
theorem ground_state (u b b' s t : ℝ) :
    p u*t^2 - p u*(t-b*s)^2 + (-2*u*b+p u*(b^2+b'))*s^2 =
    (-2*u*b+p u*b')*s^2 + 2*p u*b*s*t := by ring

/-- After subtracting the total derivative the pointwise density dominates
the (8) integrand. The theorem applies separately to real and imaginary parts. -/
theorem form_eight (ha : 0 ≤ α) (hu : |u| < 1) (hz : 0 ≤ z)
    (hm : 2*z ≤ m) (s t : ℝ) :
    lower m z α*s^2 ≤
      p u*g α u*t^2 + angularPotential m z α u*s^2 -
      ((-2*u*logSlope m u (lin m z)+p u*logSlopeD m u 0)*s^2 +
        2*p u*logSlope m u (lin m z)*s*t) := by
  have h₀ := angular_bound ha hu hz hm (sq_nonneg s) (sq_nonneg t)
  have h₁ := mul_le_mul_of_nonneg_right (jacobi_bound hu m z) (sq_nonneg s)
  have h₂ := ground_state u (logSlope m u (lin m z)) (logSlopeD m u 0) s t
  have h₃ := mul_nonneg (sphere_pos hu).le (sq_nonneg (t-logSlope m u (lin m z)*s))
  unfold quotient at h₁
  have eq : lower m z α = lower m z 0 + (9/10*m^2-3)*α := by unfold lower; ring
  rw [eq]
  linarith only [h₀, h₁, h₂, h₃]

def lambda₁ (m z : ℝ) := z^2/(3*(2*m+3))
def lambda₀ (m z : ℝ) := 2*(z+lambda₁ m z)/(m+1)

theorem quadratic_jacobi (hu : |u| < 1) (hm : 2 ≤ m) (z : ℝ) :
    quotient m z u (lambda₀ m z+lambda₁ m z*u) (lambda₁ m z) =
      lower m z 0 + (2*(m+1)-8/(m+1))*lambda₁ m z +
      p u*(z^2-(2*m+3)*lambda₁ m z-(lambda₀ m z+lambda₁ m z*u)^2) := by
  have hp := sphere_pos hu
  have mp : 0 < m := by linarith
  unfold quotient logSlope logSlopeD sphericalPotential lambda₀ lower
  rw [max_eq_left hm, min_eq_right hm]
  field_simp
  unfold p
  ring

theorem quadratic_bound (hu : |u| < 1) (hm : 2 ≤ m) (hz : 0 ≤ z)
    (hzm : 2*z ≤ m) :
    lower m z 0 + 10*z^2/63 ≤ quotient m z u (lambda₀ m z+lambda₁ m z*u) (lambda₁ m z) := by
  rw [quadratic_jacobi hu hm]
  have hp := sphere_pos hu
  have mp : 0 < m := by linarith
  have h₀ : 10*z^2/63 ≤ (2*(m+1)-8/(m+1))*lambda₁ m z := by
    calc
      _ = 10/63*z^2 := by ring
      _ ≤ ((2*(m+1)-8/(m+1))/(3*(2*m+3)))*z^2 := by
        apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
        field_simp
        nlinarith
      _ = _ := by unfold lambda₁; ring
  have h₁ : 0 ≤ lambda₁ m z := by unfold lambda₁; positivity
  have h₂ : 0 ≤ lambda₀ m z := by unfold lambda₀; positivity
  have h₃ : lambda₀ m z + lambda₁ m z ≤ 29/36*z := by
    have hlo : 2/(m+1) ≤ 2/3 := by field_simp; linarith
    have hhi : (2/(m+1)+1)*(m/(6*(2*m+3))) ≤ 5/36 := by
      field_simp
      nlinarith
    have hmid : lambda₁ m z ≤ m/(6*(2*m+3))*z := by
      unfold lambda₁
      field_simp
      nlinarith
    unfold lambda₀
    rw [← div_mul_eq_mul_div]
    linarith only [mul_le_mul_of_nonneg_right hlo hz, mul_le_mul_of_nonneg_right hhi hz,
      mul_le_mul_of_nonneg_left hmid (show 0 ≤ 2/(m+1)+1 by positivity)]
  have h₄ : |lambda₀ m z+lambda₁ m z*u| ≤ 29/36*z := by
    apply (abs_add_le _ _).trans
    rw [abs_of_nonneg h₂, abs_mul, abs_of_nonneg h₁]
    exact (add_le_add_right (mul_le_of_le_one_right h₁ hu.le) _).trans h₃
  have h₅ : (2*m+3)*lambda₁ m z = z^2/3 := by unfold lambda₁; field_simp
  have h₆ : 0 ≤ z^2-(2*m+3)*lambda₁ m z-(lambda₀ m z+lambda₁ m z*u)^2 := by
    nlinarith only [h₅, sq_nonneg z, sq_abs (lambda₀ m z+lambda₁ m z*u),
      pow_le_pow_left₀ (abs_nonneg _) h₄ 2]
  linarith only [h₀, mul_nonneg hp.le h₆]

end
end KdsAll.Charts
