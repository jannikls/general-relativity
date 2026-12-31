import A

namespace Audit
noncomputable section

-- In the throat use a formal variable u. First specialize to i*x for the norm.
def dip (u z : ℝ) :=
  z^4-2*u*z^3+(2*u^2-2)*z^2+(10*u-4*u^3)*z/3+(2*u^4-8*u^2)/3+1
def dipD (u z : ℝ) := 4*z^3-6*u*z^2+2*(2*u^2-2)*z+(10*u-4*u^3)/3
def dipDD (u z : ℝ) := 12*z^2-12*u*z+4*u^2-4
def quad (u z : ℝ) := z^2-2*u*z+2*u^2-1
def innerK (u : ℝ) := 2*u*(u^2-1)/3

theorem dip_deriv (u z : ℝ) : HasDerivAt (dip u) (dipD u z) z := by
  have v := hasDerivAt_id' z
  have h := ((((((v.fun_pow 4).sub ((v.fun_pow 3).const_mul (2*u))).add
    ((v.fun_pow 2).const_mul (2*u^2-2))).add ((v.const_mul (10*u-4*u^3)).div_const 3)).add_const
      ((2*u^4-8*u^2)/3)).add_const 1)
  refine h.congr_deriv ?_
  unfold dipD
  simp only [Nat.cast_ofNat,Nat.reduceSub]; ring
theorem dip_second (u z : ℝ) : HasDerivAt (dipD u) (dipDD u z) z := by
  unfold dipD dipDD
  have v := hasDerivAt_id' z
  have h := ((((v.fun_pow 3).const_mul 4).sub ((v.fun_pow 2).const_mul (6*u))).add
    (v.const_mul (2*(2*u^2-2)))).add_const ((10*u-4*u^3)/3)
  refine h.congr_deriv ?_
  simp only [Nat.cast_ofNat,Nat.reduceSub]; ring
theorem dip_equation (u z : ℝ) : (z^2-1)*dipDD u z - 2*(z+u)*dipD u z = 4*dip u z := by
  unfold dipDD dipD dip; ring
theorem normalized_dipole (u z : ℝ) :
    dip u z - (dip u (-z)) = -4*u*z^3+2*(10*u-4*u^3)*z/3 := by unfold dip; ring
theorem dip_inner (u : ℝ) : dip u (-1) = innerK u*(2+u) := by unfold dip innerK; ring
theorem dip_outer (u : ℝ) : dip u 1 = innerK u*(u-2) := by unfold dip innerK; ring
theorem dip_reflection (u : ℝ) : dip u (-1)*dip (-u) (-1) = dip u 1*dip (-u) 1 := by
  rw [dip_inner,dip_inner,dip_outer,dip_outer]; unfold innerK; ring
theorem quad_deriv (u z : ℝ) : HasDerivAt (quad u) (2*z-2*u) z := by
  have v := hasDerivAt_id' z
  have h := ((((v.fun_pow 2).sub (v.const_mul (2*u))).add_const (2*u^2)).sub_const 1)
  refine h.congr_deriv ?_
  simp only [Nat.cast_ofNat,Nat.reduceSub]; ring
theorem quad_B (u z : ℝ) :
    (z^2-1)*(2*z-2*u)-2*(z+u)*quad u z = 2*(-4*innerK u)+2*innerK u := by
  unfold quad innerK; ring
theorem quad_Z (u z : ℝ) :
    (z^2-1)*(2*z-2*u)-2*(z+u)*quad u z = -4*innerK u-2*innerK u := by
  unfold quad innerK; ring
theorem amplitude_forced (A K u : ℝ) (b : 2*A+2*K = 4*u*(1-u^2))
    (z : A-2*K = 4*u*(1-u^2)) : A = -4*innerK u ∧ K = innerK u := by
  unfold innerK; constructor <;> linarith
theorem paired_power (x : ℝ) : (2*x*(1+x^2)/3)^2 = 4/9*x^2*(1+x^2)^2 := by ring
theorem throat_indices (v : ℝ) :
    (v*(v-3)-2)*(v*(v-3)-8)-16 = (v+2)*v*(v-3)*(v-5) := by ring
theorem dip_indices (v : ℝ) : v*(v-3)-4 = (v-4)*(v+1) := by ring
theorem throat_kernel (A K : ℝ) : 2*A+8*K = 0 ↔ A = -4*K := by constructor <;> intro <;> linarith
theorem weighted_split (K : ℝ) : (-4*K)^2/4+K^2 = 5*K^2 := by ring
theorem quadrupole_normalization :
    (2/5:ℚ)^2 * (4*(1/2)^2+(-1/2)^2)*5 = 1 := by norm_num
theorem mixing_rational (m : ℚ) :
    (2/3:ℚ)^2 * ((-4)^2/4+1) * 2^2 * ((4-m^2)/20) = 4/9*(4-m^2) := by ring
theorem mixing_zero_m : (4/9:ℚ)*(4-0^2) = 16/9 := by norm_num
theorem mixing_unit_m {m : ℚ} (h : m^2 = 1) : 4/9*(4-m^2) = 4/3 := by rw [h]; norm_num
theorem mixing_selection {m : ℚ} (h : m^2 = 4) : 4/9*(4-m^2) = 0 := by rw [h]; norm_num
theorem dipole_wronskian (r : ℝ) (hr : r ≠ 0) (h : r-1 ≠ 0) :
    ((5*r-1)/(4*r*(r-1)))*(2*(r-1)^3/r) -
    (-(5*r^2-5*r+1)/(2*r*(r-1)^2))*((r-1)^4/r) = 5*(r-1)^2/2 := by field_simp; ring
theorem wronskian_nonzero (r : ℝ) (h : 1 < r) : 0 < 35*(r-1)^4/16 := by
  have : 0 < r-1 := by linarith
  positivity
theorem singular_modes (w x : ℝ) (h₀ : -4*w/5 = 0) (h₁ : -3*w/10-x/2 = 0) :
    w = 0 ∧ x = 0 := by constructor <;> linarith
theorem regular_B_map (r : ℝ) (h : r = 1) (u v : ℝ) :
    (u*(r^2-r+1)+v*(3*r^2-7*r+3))/(2*r) = (u-v)/2 := by subst r; ring
theorem regular_Z_map (r : ℝ) (h : r = 1) (u v : ℝ) :
    u/2-v*(r^2-r+1)/(2*r) = (u-v)/2 := by subst r; ring
theorem linear_charge_cancellation (r : ℝ) (hr : r ≠ 0) :
    8/r^2 - 8*r/r^3 = 0 := by field_simp; ring
theorem radial_twist (r c a e : ℝ) (hr : r ≠ 0) :
    a*(1-c^2)*(-2/r^2-2/r^3-2*e^2) =
    2*(1-c^2)*((1+1/r+e*r*c)*(-a/r^2)-a*(e/r-c/r^2)*e*r) := by field_simp; ring
theorem angular_twist (r c a e : ℝ) (hr : r ≠ 0) :
    -2*c*a*(2/r+1/r^2+2*e*c-2*e^2*r)+a*(1-c^2)*2*e =
    -2*r^2*((1+1/r+e*r*c)*a*(-e/r^2+2*c/r^3)-a*(e/r-c/r^2)*(-1/r^2+e*c)) := by
  field_simp; ring
theorem missing_twist (r c a e : ℝ) :
    a*(1-c^2)*(2/r+1/r^2+2*e*c)-a*(1-c^2)*(2/r+1/r^2+2*e*c-2*e^2*r) =
      2*a*(1-c^2)*e^2*r := by ring
theorem twist_axis (r a e : ℝ) (c : ℝ) (h : c^2 = 1) :
    a*(1-c^2)*(2/r+1/r^2+2*e*c-2*e^2*r) = 0 := by rw [h]; ring
theorem weyl_radial (z u : ℝ) :
    (z-2*u)*(1/(1-2*u))-(z-2*u)/(1-2*u) = 0 := by ring
theorem weyl_transfer (u : ℝ) (h : 1-2*u ≠ 0) (k : 1+2*u ≠ 0) :
    ((-1-2*u)/(1-2*u))*((-1+2*u)/(1+2*u)) = 1 := by field_simp; ring
theorem weyl_weight (x : ℝ) : 1+(2*x)^2 = 4*(x^2+1/4) := by ring
theorem weyl_isotropic (c : ℝ) : ((1+c)+(1-c))/2 = 1 := by ring
theorem flux_scaling (x s d g : ℝ) :
    d*(d*x)*((4/9)*d^8*s^3*x*(1+x^2)*g)/4 = d^10/9*s^3*x^2*(1+x^2)*g := by ring
theorem weyl_scaling (x s d : ℝ) :
    d*(d*x)*(4*d^4*s^2*(x^2+1/4))/4 = d^6*s^2*x*(x^2+1/4) := by ring
theorem spin_ratio_forced (b : ℝ) (h : b*15/8-(1-b)*15/2 = 0) : b = 4/5 := by linarith
theorem angular_no_quartic (b : ℝ) :
    (b*15/8-(1-b)*15/2 = 0) ↔ b = 4/5 := by constructor <;> intro <;> linarith
theorem flux_covariance (N X : ℝ) : 2*X-(1+(1+2*N))*X = -2*N*X := by ring
theorem pair_fold_bose (P Q n : ℝ) :
    -(P*n+Q*(-1-n)) = -(P-Q)*n+Q := by ring
theorem pair_fold_fermi (P Q n : ℝ) :
    -(P*n+Q*(1-n)) = -(P-Q)*n-Q := by ring

end
end Audit
#print axioms Audit.dip_deriv
#print axioms Audit.dip_second
#print axioms Audit.dip_equation
#print axioms Audit.normalized_dipole
#print axioms Audit.dip_inner
#print axioms Audit.dip_outer
#print axioms Audit.dip_reflection
#print axioms Audit.quad_deriv
#print axioms Audit.quad_B
#print axioms Audit.quad_Z
#print axioms Audit.amplitude_forced
#print axioms Audit.paired_power
#print axioms Audit.throat_indices
#print axioms Audit.dip_indices
#print axioms Audit.throat_kernel
#print axioms Audit.weighted_split
#print axioms Audit.quadrupole_normalization
#print axioms Audit.mixing_rational
#print axioms Audit.mixing_zero_m
#print axioms Audit.mixing_unit_m
#print axioms Audit.mixing_selection
#print axioms Audit.dipole_wronskian
#print axioms Audit.wronskian_nonzero
#print axioms Audit.singular_modes
#print axioms Audit.regular_B_map
#print axioms Audit.regular_Z_map
#print axioms Audit.linear_charge_cancellation
#print axioms Audit.radial_twist
#print axioms Audit.angular_twist
#print axioms Audit.missing_twist
#print axioms Audit.twist_axis
#print axioms Audit.weyl_radial
#print axioms Audit.weyl_transfer
#print axioms Audit.weyl_weight
#print axioms Audit.weyl_isotropic
#print axioms Audit.flux_scaling
#print axioms Audit.weyl_scaling
#print axioms Audit.spin_ratio_forced
#print axioms Audit.angular_no_quartic
#print axioms Audit.flux_covariance
#print axioms Audit.pair_fold_bose
#print axioms Audit.pair_fold_fermi
