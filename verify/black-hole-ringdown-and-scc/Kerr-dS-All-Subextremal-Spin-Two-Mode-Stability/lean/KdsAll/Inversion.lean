import KdsAll.RightBentPhase
import KdsAll.Geometry
import Mathlib.Analysis.SpecialFunctions.Sqrt

/-! The inversion of the exchanged equation (2), including the derivative
of the conjugated unknown and its second derivative in z. -/
noncomputable section
namespace KdsAll.Inversion
open KdsAll.Right
set_option maxHeartbeats 1500000

variable {Z y : ℝ} {u u₁ : ℝ → ℝ} {u₂ : ℝ}

def pull (Z : ℝ) (u : ℝ → ℝ) (z : ℝ) := Real.sqrt (Z/z)*u (Z/z)

def jet₁ (Z y u u₁ : ℝ) := -(y^2/Z)*(u₁+u/(2*y))
def jet₂ (Z y u u₁ u₂ : ℝ) := y^4/Z^2*(u₂+3*u₁/y+3*u/(4*y^2))

theorem pull_derivative {u₁ : ℝ} (hy : 0 < y) (hz : 0 < Z)
    (hu : HasDerivAt u u₁ y) :
    HasDerivAt (pull Z u) (Real.sqrt y * jet₁ Z y (u y) u₁) (Z/y) := by
  have h := (hasDerivAt_const (Z/y) Z).div (hasDerivAt_id' (Z/y)) (by positivity)
  have he : Z/(Z/y) = y := by field_simp
  have hu' : HasDerivAt u u₁ (Z/(Z/y)) := he.symm ▸ hu
  have hn := Real.sqrt_pos.mpr hy
  convert (h.sqrt (show Z/(Z/y) ≠ 0 by positivity)).mul (hu'.comp (Z/y) h) using 1 <;> try rfl
  simp only [Function.comp_apply, Pi.div_apply, he, jet₁]
  field_simp
  linear_combination -(u y) * Real.sq_sqrt hy.le

theorem pull_second (hy : 0 < y) (hz : 0 < Z)
    (hu : HasDerivAt u (u₁ y) y) (hv : HasDerivAt u₁ u₂ y) :
    HasDerivAt (pull Z fun t => jet₁ Z t (u t) (u₁ t))
      (Real.sqrt y * jet₂ Z y (u y) (u₁ y) u₂) (Z/y) := by
  have h := hasDerivAt_id' y
  have h1 := (((h.pow 2).div_const Z).neg).mul (hv.add (hu.div (h.const_mul 2) (by positivity)))
  convert pull_derivative hy hz h1 using 1 <;> try rfl
  simp only [jet₁,jet₂,Pi.mul_apply, Pi.neg_apply, Pi.add_apply, Pi.div_apply, Pi.pow_apply]
  field_simp
  ring

def oldPotential (Z A B g nL z : ℝ) : ℝ :=
  (Z-1)*A^2/(z-1) + (Z-1)*B^2/(Z-z) - 1/4 - g^2 -
    (nL-5*(2*Z-1)/4)/z - 15*Z*(z-1)/(4*z^2)
def shifted (Z y : ℝ) : ℝ := (Z+1)/4 - 3*y/4 + Z/(4*y)

theorem kinetic (hy : 1 < y) (hw : y < Z) (u u₁ u₂ : ℝ) :
    Z/y * (((Z/y-1)*(Z-Z/y))*jet₂ Z y u u₁ u₂ +
       (Z+1-2*(Z/y))*jet₁ Z y u u₁) =
    P Z y * u₂ + P1 Z y * u₁ + shifted Z y * u := by
  have hy0 : 0 < y := by linarith
  have hz : 0 < Z := by linarith
  unfold jet₁ jet₂ P P1 shifted
  field_simp
  ring

theorem potential (hy : 1 < y) (hw : y < Z) (A B g nL : ℝ) :
    Z/y*oldPotential Z A B g nL (Z/y) + shifted Z y =
      (Z*A*(y-1)+B*(Z-y))^2/P Z y - V (Z*(g^2-(A-B)^2)) (nL+Z+1) y := by
  have hy0 : 0 < y := by linarith
  have hz : 0 < Z := by linarith
  have hy' := sub_pos.mpr hy
  have hw' := sub_pos.mpr hw
  unfold oldPotential shifted P V
  rw [show Z/y-1 = (Z-y)/y by field_simp,
      show Z-Z/y = Z*(y-1)/y by field_simp]
  field_simp
  ring

def oldOp (Z A B g nL z v v₁ v₂ : ℝ) :=
  (z-1)*(Z-z)*v₂ + (Z+1-2*z)*v₁ + oldPotential Z A B g nL z*v

def newOp (Z q U nL y u u₁ u₂ : ℝ) :=
  -(P Z y*u₂ + P1 Z y*u₁) - q^2/P Z y*u + V U (nL+Z+1) y*u

/-- Equation (2) is equivalent to (3) after substitution of both pulled jets. -/
theorem inversion (hy : 1 < y) (hw : y < Z) (A B g nL u u₁ u₂ : ℝ) :
    oldOp Z A B g nL (Z/y) (Real.sqrt y*u)
      (Real.sqrt y*jet₁ Z y u u₁) (Real.sqrt y*jet₂ Z y u u₁ u₂) = 0 ↔
    newOp Z (Z*A*(y-1)+B*(Z-y)) (Z*(g^2-(A-B)^2)) nL y u u₁ u₂ = 0 := by
  have hy0 : 0 < y := by linarith
  have hz : 0 < Z := by linarith
  conv_lhs => rw [← mul_eq_zero_iff_left (div_pos hz hy0).ne']
  conv_rhs => rw [← mul_eq_zero_iff_left (neg_ne_zero.mpr (Real.sqrt_pos.mpr hy0).ne')]
  apply iff_of_eq
  congr 1
  unfold oldOp newOp
  linear_combination Real.sqrt y * kinetic hy hw u u₁ u₂ +
    (Real.sqrt y*u)*potential hy hw A B g nL

open KdsAll.Geometry in
theorem physical {x c ω p : ℝ} (w : Window x c ω p) (hy : 1 < y) (hw : y < Geometry.Z x c)
    (L u u₁ u₂ : ℝ) :
    oldOp (Geometry.Z x c) (A x c ω p) (B x c ω p) (ξ x c x ω p + ξ x c (-d x c) ω p)
      (n x c*L) (Geometry.Z x c/y) (Real.sqrt y*u)
      (Real.sqrt y*jet₁ (Geometry.Z x c) y u u₁)
      (Real.sqrt y*jet₂ (Geometry.Z x c) y u u₁ u₂) = 0 ↔
    newOp (Geometry.Z x c) (Q x c ω p*(y-o x c ω p)) (U x c ω p) (n x c*L) y u u₁ u₂ = 0 := by
  rw [inversion hy hw, w.q_linear, w.toTriangle.g_identity]
  unfold U
  ring_nf

end KdsAll.Inversion
