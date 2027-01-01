import Mathlib
open MeasureTheory Set
noncomputable section
namespace Trace
set_option maxHeartbeats 1200000

def kernel (u : ℝ) := 20*u^3*(1-u)
def average (g : ℝ → ℝ) (d z : ℝ) := ∫ u in (0:ℝ)..1, kernel u * g (d*z*u)
def prim (p z u : ℝ) := 5*p*u^4-(4*p+2*p*z)*u^5+(5*p*z/3)*u^6
def sqprim (p z : ℝ) := p^2*(z^7/7-z^8/12+z^9/81)

theorem transport_identity (x V a b : ℝ) :
    let r := 1+x*V/2
    2*(-3*x*r*a-x^2*b/2)+x^2*(-3*V*r*a+b)+6*x*r^2*a = 0 := by
  intro r; dsimp [r]; ring

theorem kernel_pos (u : ℝ) (hu : u ∈ Icc (0:ℝ) 1) : 0 ≤ kernel u :=
  mul_nonneg (mul_nonneg (by norm_num) (pow_nonneg hu.1 _)) (sub_nonneg.mpr hu.2)

theorem primitive (p z u : ℝ) :
    HasDerivAt (prim p z) (kernel u*(p-p*z*u/2)) u := by
  have t := hasDerivAt_id' u
  unfold prim kernel
  convert ((((t.fun_pow 4).const_mul (5*p)).fun_sub
    ((t.fun_pow 5).const_mul (4*p+2*p*z))).fun_add
    ((t.fun_pow 6).const_mul (5*p*z/3))) using 1
  norm_num
  ring

theorem square_primitive (p z : ℝ) :
    HasDerivAt (sqprim p) (z^6*(p*(1-z/3))^2) z := by
  have t := hasDerivAt_id' z
  unfold sqprim
  convert (((((t.fun_pow 7).div_const 7).fun_sub ((t.fun_pow 8).div_const 12)).fun_add
    ((t.fun_pow 9).div_const 81)).const_mul (p^2)) using 1
  norm_num
  ring

theorem kernel_lower {p d z B : ℝ} {g : ℝ → ℝ} (hd : 0 ≤ d)
    (hz : z ∈ Icc (0:ℝ) 1) (he : B*d = p/2)
    (hc : ContinuousOn g (Icc 0 d))
    (hl : ∀ y ∈ Icc 0 d, p-B*y ≤ g y) :
    p*(1-z/3) ≤ average g d z := by
  have maps : MapsTo (fun u => d*z*u) (Icc 0 1) (Icc 0 d) := by
    intro u hu
    change d*z*u ∈ Icc 0 d
    have hz0 := mul_nonneg hd hz.1
    exact ⟨mul_nonneg hz0 hu.1,
      (mul_le_of_le_one_right hz0 hu.2).trans (mul_le_of_le_one_right hd hz.2)⟩
  have ck : Continuous kernel := by unfold kernel; fun_prop
  have hcont : ContinuousOn (fun u => kernel u*g (d*z*u)) (Icc (0:ℝ) 1) :=
    ck.continuousOn.mul (hc.comp (by fun_prop) maps)
  have heq : p*(1-z/3) = prim p z 1 - prim p z 0 := by unfold prim; ring
  rw [heq]
  unfold average
  apply intervalIntegral.sub_le_integral_of_hasDeriv_right_of_le
    (g' := fun u => kernel u*(p-p*z*u/2)) zero_le_one
    (fun u _ => (primitive p z u).continuousAt.continuousWithinAt)
    (fun u _ => (primitive p z u).hasDerivWithinAt)
    hcont.integrableOn_Icc
  intro u hu
  apply mul_le_mul_of_nonneg_left _ (kernel_pos u (Ioo_subset_Icc_self hu))
  have h := hl (d*z*u) (maps (Ioo_subset_Icc_self hu))
  rw [show p*z*u/2 = B*(d*z*u) by rw [← mul_assoc, ← mul_assoc,he]; ring]
  exact h

theorem square_lower {p : ℝ} (hp : 0 ≤ p) {Y : ℝ → ℝ}
    (hi : IntegrableOn (fun z => z^6*(Y z)^2) (Icc (0:ℝ) 1))
    (hy : ∀ z ∈ Icc (0:ℝ) 1, p*(1-z/3) ≤ Y z) :
    (163/2268)*p^2 ≤ ∫ z in (0:ℝ)..1, z^6*(Y z)^2 := by
  have heq : (163/2268)*p^2 = sqprim p 1 - sqprim p 0 := by unfold sqprim; ring
  rw [heq]
  apply intervalIntegral.sub_le_integral_of_hasDeriv_right_of_le
    (g' := fun z => z^6*(p*(1-z/3))^2) zero_le_one
    (fun z _ => (square_primitive p z).continuousAt.continuousWithinAt)
    (fun z _ => (square_primitive p z).hasDerivWithinAt) hi
  intro z hz
  have h0 : 0 ≤ p*(1-z/3) := mul_nonneg hp (by linarith [hz.2])
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ h0 (hy z (Ioo_subset_Icc_self hz)) 2)
    (by positivity)

theorem strengthened {p B D d : ℝ} {g : ℝ → ℝ}
    (hp : 0 ≤ p) (hb : 0 < B) (hd : d = p/(2*B))
    (hc : ContinuousOn g (Icc 0 d))
    (hl : ∀ y ∈ Icc 0 d, p-B*y ≤ g y)
    (hi : IntegrableOn (fun z => z^6*(average g d z)^2) (Icc (0:ℝ) 1))
    (ht : (p/(4*B))^7/(57600*Real.pi) *
      (∫ z in (0:ℝ)..1, z^6*(average g d z)^2) ≤ D) :
    163*p^9/(2140353331200*Real.pi*B^7) ≤ D := by
  have e : B*d = p/2 := by rw [hd]; field_simp
  have h0 : 0 ≤ d := by rw [hd]; positivity
  have hy : ∀ z ∈ Icc (0:ℝ) 1, p*(1-z/3) ≤ average g d z :=
    fun z hz => kernel_lower h0 hz e hc hl
  have low := square_lower hp hi hy
  calc
    _ = (p/(4*B))^7/(57600*Real.pi)*((163/2268)*p^2) := by field_simp; ring
    _ ≤ _ := (mul_le_mul_of_nonneg_left low (by positivity :
      0 ≤ (p/(4*B))^7/(57600*Real.pi))).trans ht

theorem gain : (163:ℚ)/2140353331200 = (326/27)/158544691200 := by norm_num
end Trace
