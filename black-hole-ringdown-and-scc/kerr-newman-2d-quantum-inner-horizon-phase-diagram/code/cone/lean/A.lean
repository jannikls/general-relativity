import Mathlib
/-! Part A: matching (4/9), near-zone functions, angular theorem. -/
namespace KNCone
open Complex

/-! ### Far zone: exact extremal solutions, with genuine derivatives -/
theorem far_K1 (r : ℝ) (hr : r ≠ 0) : HasDerivAt (fun r : ℝ => (r-1)^4/r)
    (3*((r-1)^4/r)/r + 2*(2*(r-1)^3/r)/r) r := by
  have h := (((hasDerivAt_id' r).sub_const 1).fun_pow 4).fun_div (hasDerivAt_id' r) hr
  refine h.congr_deriv ?_
  simp only [Nat.cast_ofNat, Nat.reduceSub]; field_simp; ring
theorem far_B1 (r : ℝ) (hr : r ≠ 0) (h1 : r - 1 ≠ 0) : HasDerivAt (fun r : ℝ => 2*(r-1)^3/r)
    (((6-4/r)*((r-1)^4/r) + 2*(r-1)*(2*(r-1)^3/r) - 3*(r-1)^2*(2*(r-1)^3/r)/r)/(r-1)^2) r := by
  have h := ((((hasDerivAt_id' r).sub_const 1).fun_pow 3).const_mul 2).fun_div (hasDerivAt_id' r) hr
  refine h.congr_deriv ?_
  simp only [Nat.cast_ofNat, Nat.reduceSub]; field_simp; ring
/-- `A₂=0` is consistent: the first ℓ=2 equation is satisfied identically. -/
theorem far_A2 (r : ℝ) (hr : r ≠ 0) :
    2*(2*(r-1)^2/r^2) + (6-8/r)*(2*(r-1)^2/r) - 6*(2*(r-1)^3/r)/r = 0 := by field_simp; ring
theorem far_K2 (r : ℝ) (hr : r ≠ 0) : HasDerivAt (fun r : ℝ => (r-1)^4/r^2)
    (-2*(2*(r-1)^2/r) + 3*((r-1)^4/r^2)/r + 2*(2*(r-1)^2/r^2)/r + 3*((r-1)^4/r)/r^2 + 6*(2*(r-1)^3/r)/r^2) r := by
  have h := (((hasDerivAt_id' r).sub_const 1).fun_pow 4).fun_div ((hasDerivAt_id' r).fun_pow 2) (pow_ne_zero 2 hr)
  refine h.congr_deriv ?_
  simp only [Nat.cast_ofNat, Nat.reduceSub]; field_simp; ring
theorem far_B2 (r : ℝ) (hr : r ≠ 0) (h1 : r - 1 ≠ 0) : HasDerivAt (fun r : ℝ => 2*(r-1)^2/r^2)
    (((6-4/r)*((r-1)^4/r^2) + 2*(r-1)*(2*(r-1)^2/r^2) - 3*(r-1)^2*(2*(r-1)^2/r^2)/r - 3*(r-1)^2*(2*(r-1)^3/r)/r^2)/(r-1)^2) r := by
  have h := ((((hasDerivAt_id' r).sub_const 1).fun_pow 2).const_mul 2).fun_div ((hasDerivAt_id' r).fun_pow 2) (pow_ne_zero 2 hr)
  refine h.congr_deriv ?_
  simp only [Nat.cast_ofNat, Nat.reduceSub]; field_simp; ring
theorem far_Z2 (r : ℝ) (hr : r ≠ 0) (h1 : r - 1 ≠ 0) : HasDerivAt (fun r : ℝ => 2*(r-1)^2/r)
    ((-2*((r-1)^4/r^2) + 2*(r-1)*(2*(r-1)^2/r) - 3*(r-1)^2*(2*(r-1)^2/r)/r + 6*((r-1)^4/r)/r)/(r-1)^2) r := by
  have h := ((((hasDerivAt_id' r).sub_const 1).fun_pow 2).const_mul 2).fun_div (hasDerivAt_id' r) hr
  refine h.congr_deriv ?_
  simp only [Nat.cast_ofNat, Nat.reduceSub]; field_simp; ring
/-- The growing ℓ=2 coefficients (r⁴ in A and K) of the two regular homogeneous solutions vanish only trivially,
so the no-incoming-ℓ=2 condition fixes the response uniquely. -/
theorem far_unique (z6 z7 : ℝ) (hA : 2*z6 + 6*z7 = 0) (hK : -2*z7 = 0) : z6 = 0 ∧ z7 = 0 := by
  constructor <;> linarith
/-- Near-horizon amplitude of the ℓ=2, j=1 response: `B₂/ρ² = Z₂/ρ² = 2` at the horizon. -/
theorem response_amplitude (r : ℝ) (hr : r = 1) : 2/r^2 = 2 ∧ 2/r = 2 := by subst hr; norm_num

/-! ### Near zone -/
theorem near_quadrupole (z x : ℂ) :
    (z^2-1)*(2*z - 2*I*x) = 2*(z+I*x)*(z^2-2*I*x*z-1-2*x^2) + 4*I*x*(1+x^2) := by
  linear_combination (4*z*x^2) * I_sq
/-- constancy of the j=1 shear and k fields fixes `A : K = 4 : -1`, hence a 4/5 : 1/5 split of the flux -/
theorem quadrupole_split (A K c0 : ℝ) (h0 : A - K = c0) (h1 : A + 4*K = 0) (h : c0 ≠ 0) :
    2*A+2*K = 6*c0/5 ∧ -2*K + A = 6*c0/5 ∧ (A^2/4)/(A^2/4+K^2) = 4/5 := by
  have hK : K = -c0/5 := by linarith
  have hA : A = 4*c0/5 := by linarith
  subst hK; subst hA
  refine ⟨by ring, by ring, ?_⟩
  field_simp; norm_num
/-- quartic near-zone solution for ℓ=1, j=2, `c=-1-ix`, `y=(1-z)/2` -/
noncomputable def P (c y : ℂ) : ℂ := c*(c+1)*(c+2)*(c+3) - 4*(c+1)*(c+2)*(c+3)*y + 12*(c+2)*(c+3)*y^2 - 24*(c+3)*y^3 + 24*y^4
theorem near_dipole (c y : ℂ) :
    y*(1-y)*(24*(c+2)*(c+3) - 144*(c+3)*y + 288*y^2) + (c+2*y)*(-4*(c+1)*(c+2)*(c+3) + 24*(c+2)*(c+3)*y - 72*(c+3)*y^2 + 96*y^3)
      + 4*P c y = 0 := by unfold P; ring
theorem dipole_inner_value (c : ℂ) : P c 1 = (c-1)*c*(c+1)*(c+2) ∧ P c 0 = c*(c+1)*(c+2)*(c+3) := by
  constructor <;> (unfold P; ring)
/-- outer-to-inner transfer of the ℓ=1, j=2 channel is the pure phase `-(2+ix)/(2-ix)` -/
theorem dipole_phase (x : ℝ) : P (-1-I*x) 1 * (2-I*x) = -(2+I*x) * P (-1-I*x) 0 := by
  rw [(dipole_inner_value _).1, (dipole_inner_value _).2]; ring
theorem dipole_modulus (x : ℝ) : normSq (I*x*(1+I*x)*(1-I*x)*(2-I*x)) = x^2*(1+x^2)^2*(4+x^2) := by
  simp only [normSq_apply]; simp; ring

/-! ### The 4/9 -/
/-- cos θ matrix element between spin-1 harmonics ℓ=1,2, squared -/
theorem clebsch (m : ℝ) : ((2^2-m^2)*(2^2-1^2)/(4*2^2-1))/2^2 = (4-m^2)/20 := by ring
/-- `(2/3)²` near-zone normalisation, response `2ξ`, flux weight `|A|²/4+|K|²=5|K|²` -/
theorem four_ninths (m xi2 : ℝ) (h : xi2 = (4-m^2)/20) : (2/3:ℝ)^2 * (5 * (2^2*xi2)) = 4/9*(4-m^2) := by
  subst h; ring
/-- interference: `2 Re[conj(2+ix)·(2iαξ)] = 4xαξ` -/
theorem interference (x al xi : ℝ) : 2*((starRingEnd ℂ (2+I*x))*(2*I*al*xi)).re = 4*x*al*xi := by
  simp; ring

/-! ### Angular densities, averaged over the two hemispheres (c = cos θ) -/
noncomputable def P2 (c : ℝ) : ℝ := (3*c^2-1)/2
theorem dens_l1_m0 (c : ℝ) : 3/2*(1-c^2) = 1 - P2 c := by unfold P2; ring
theorem dens_l1_m1 (c : ℝ) : (3/4*(1-c)^2+3/4*(1+c)^2)/2 = 1 + P2 c/2 := by unfold P2; ring
theorem dens_l2_m0 (c : ℝ) : 4/5*(15/8*(1-c^2)^2) + 1/5*(15/2*(1-c^2)*c^2) = 1 - P2 c := by unfold P2; ring
theorem dens_l2_m1 (c : ℝ) : (4/5*(5/4*(1+c)^2*(1-c^2)) + 1/5*(5/4*(1+c)^2*(2*c-1)^2)
    + 4/5*(5/4*(1-c)^2*(1-c^2)) + 1/5*(5/4*(1-c)^2*(-2*c-1)^2))/2 = 1 - P2 c/2 := by unfold P2; ring
theorem dens_l2_m2 (c : ℝ) : (4/5*(5/16*(1+c)^4) + 1/5*(5/4*(1+c)^2*(1-c^2))
    + 4/5*(5/16*(1-c)^4) + 1/5*(5/4*(1-c)^2*(1-c^2)))/2 = 1 + P2 c := by unfold P2; ring
/-- ℓ=1–ℓ=2 cross density at m=+1; with `4xαξ`, `ξ=√3/(2√5)`, `√15` this is `-3αx P₂` -/
theorem dens_cross (c x al s3 s5 : ℝ) (h3 : s3^2 = 3) (h5 : s5^2 = 5) (h : s5 ≠ 0) :
    4*x*al*(s3/(2*s5)) * (((s3/2*(1-c))*(s5/2*(1-c)*(1+2*c)) + (s3/2*(1+c))*(s5/2*(1+c)*(1-2*c)))/2) = -3*al*x*P2 c := by
  unfold P2; field_simp; ring_nf; rw [h3]; ring
/-- Pole, |m|=1: the full bracket -/
theorem pole_bracket (x al : ℝ) : (4+x^2)*(1+1/2) + (3*al^2+(x+al)^2)*(1-1/2) - 3*al*x*1
    = 3/2*(4+(x-al)^2) + (x+al)^2/2 := by ring
end KNCone

#print axioms KNCone.far_K1
#print axioms KNCone.far_B1
#print axioms KNCone.far_A2
#print axioms KNCone.far_K2
#print axioms KNCone.far_B2
#print axioms KNCone.far_Z2
#print axioms KNCone.far_unique
#print axioms KNCone.response_amplitude
#print axioms KNCone.near_quadrupole
#print axioms KNCone.quadrupole_split
#print axioms KNCone.near_dipole
#print axioms KNCone.dipole_inner_value
#print axioms KNCone.dipole_phase
#print axioms KNCone.dipole_modulus
#print axioms KNCone.clebsch
#print axioms KNCone.four_ninths
#print axioms KNCone.interference
#print axioms KNCone.dens_l1_m0
#print axioms KNCone.dens_l1_m1
#print axioms KNCone.dens_l2_m0
#print axioms KNCone.dens_l2_m1
#print axioms KNCone.dens_l2_m2
#print axioms KNCone.dens_cross
#print axioms KNCone.pole_bracket
