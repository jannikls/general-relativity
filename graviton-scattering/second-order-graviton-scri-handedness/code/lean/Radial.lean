import Mathlib

open Filter MeasureTheory
namespace Radial
noncomputable section
set_option autoImplicit false

/- The second input here is already conjugated. -/
variable (u v y z A B : ℝ → ℂ) (w : ℂ)
def bracket (x : ℝ) : ℂ := u x * z x - v x * y x
def integrand (x : ℝ) : ℂ := (B x - A x) * u x * y x

theorem derivative (x : ℝ)
    (hu : HasDerivAt u (v x) x)
    (hv : HasDerivAt v ((A x - w^2) * u x) x)
    (hy : HasDerivAt y (z x) x)
    (hz : HasDerivAt z ((B x - w^2) * y x) x) :
    HasDerivAt (bracket u v y z) (integrand u y A B x) x := by
  unfold bracket integrand
  convert (hu.mul hz).sub (hv.mul hy) using 1
  ring

theorem finiteInterval (a b : ℝ)
    (hu : ∀ x, HasDerivAt u (v x) x)
    (hv : ∀ x, HasDerivAt v ((A x - w^2) * u x) x)
    (hy : ∀ x, HasDerivAt y (z x) x)
    (hz : ∀ x, HasDerivAt z ((B x - w^2) * y x) x)
    (hc : Continuous (integrand u y A B)) :
    (∫ x in a..b, integrand u y A B x) = bracket u v y z b - bracket u v y z a := by
  apply intervalIntegral.integral_eq_sub_of_hasDerivAt
  · intro x _
    exact derivative u v y z A B w x (hu x) (hv x) (hy x) (hz x)
  · exact hc.intervalIntegrable _ _

theorem endpointAlgebra (m p r s : ℂ) (h : m*p = 1) :
    (m+r*p)*(w*(p-s*m)) - (w*(r*p-m))*(p+s*m) = 2*w*(1-r*s) := by
  linear_combination 2*w*(1-r*s)*h

theorem scatteringIntegral (R S T U : ℂ)
    (hu : ∀ x, HasDerivAt u (v x) x)
    (hv : ∀ x, HasDerivAt v ((A x - w^2) * u x) x)
    (hy : ∀ x, HasDerivAt y (z x) x)
    (hz : ∀ x, HasDerivAt z ((B x - w^2) * y x) x)
    (hc : Continuous (integrand u y A B))
    (hr : Tendsto (bracket u v y z) atTop (nhds (2*Complex.I*w*(1-R*S))))
    (hl : Tendsto (bracket u v y z) atBot (nhds (2*Complex.I*w*(T*U)))) :
    Tendsto (fun r : ℝ => ∫ x in (-r)..r, integrand u y A B x)
      atTop (nhds (2*Complex.I*w*(1-R*S-T*U))) := by
  simp_rw [fun r : ℝ => finiteInterval u v y z A B w (-r) r hu hv hy hz hc]
  rw [mul_sub]
  exact hr.sub (hl.comp tendsto_neg_atTop_atBot)

theorem darboux (F D : ℝ → ℂ) (k : ℂ)
    (hF : ∀ x, HasDerivAt F (D x) x)
    (hu : ∀ x, HasDerivAt u (v x) x)
    (hv : ∀ x, HasDerivAt v ((F x^2-D x-k^2-w^2)*u x) x) :
    let Z := fun x => v x + F x*u x
    let dZ := fun x => (F x^2-k^2-w^2)*u x + F x*v x
    ∀ x, HasDerivAt Z (dZ x) x ∧
         HasDerivAt dZ ((F x^2+D x-k^2-w^2)*Z x) x := by
  dsimp only
  intro x
  constructor
  · convert (hv x).add ((hF x).mul (hu x)) using 1
    ring
  · have hh := (((hF x).mul (hF x)).sub_const (k^2)).sub_const (w^2)
    simp only [sq, Pi.mul_apply] at *
    convert (hh.mul (hu x)).add ((hF x).mul (hv x)) using 1
    ring

end
end Radial
#print axioms Radial.derivative
#print axioms Radial.finiteInterval
#print axioms Radial.endpointAlgebra
#print axioms Radial.scatteringIntegral
#print axioms Radial.darboux
