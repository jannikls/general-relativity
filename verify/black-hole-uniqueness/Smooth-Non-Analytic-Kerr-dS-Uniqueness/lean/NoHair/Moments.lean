module

public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.Analysis.Complex.RealDeriv

@[expose] public section
noncomputable section
namespace NoHair
open Complex Set MeasureTheory

def primitive (C D a b : ℂ) (u : ℝ) : ℂ :=
  (2*a*C*u + (a*D + b*C) * (u : ℂ)^2) / (2*C^2 * (C + D*u)^2)

theorem primitive_deriv {C D : ℂ} (a b : ℂ) (u : ℝ) (hc : C ≠ 0) (hz : C+D*u ≠ 0) :
    HasDerivAt (primitive C D a b) ((a+b*u)/(C+D*u)^3) u := by
  have du : HasDerivAt (fun x : ℝ => (x : ℂ)) 1 u := by
    simpa using (hasDerivAt_id' u).ofReal_comp
  have dh := ((du.const_mul (2*a*C)).fun_add ((du.fun_pow 2).const_mul (a*D+b*C))).fun_div
    ((((du.const_mul D).const_add C).fun_pow 2).const_mul (2*C^2))
    (mul_ne_zero (mul_ne_zero (by norm_num) (pow_ne_zero 2 hc)) (pow_ne_zero 2 hz))
  convert dh using 1
  · rfl
  norm_num
  field_simp
  ring

set_option maxHeartbeats 1000000 in
/-- Both area moments, including the constant case D = 0. -/
theorem affine_moment {C D : ℂ} (a b : ℂ)
    (hz : ∀ u ∈ uIcc (-1 : ℝ) 1, C+D*u ≠ 0) :
    (∫ u : ℝ in (-1)..1, (a+b*u)/(C+D*u)^3) =
      2 * (a*C-b*D) / (C^2-D^2)^2 := by
  have hc : C ≠ 0 := by simpa using hz 0 (by norm_num [uIcc])
  have hp : C + D ≠ 0 := by simpa using hz 1 (by norm_num [uIcc])
  have hm : C - D ≠ 0 := by simpa [sub_eq_add_neg] using hz (-1) (by norm_num [uIcc])
  have hi : ContinuousOn (fun u : ℝ => (a+b*u)/(C+D*u)^3) (uIcc (-1) 1) := by
    have cu : Continuous (fun x : ℝ => (x : ℂ)) := Complex.continuous_ofReal
    exact (continuous_const.add (continuous_const.mul cu)).continuousOn.div
      ((continuous_const.add (continuous_const.mul cu)).pow 3).continuousOn
        (fun u hu => pow_ne_zero 3 (hz u hu))
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt
    (fun u hu => primitive_deriv a b u hc (hz u hu)) hi.intervalIntegrable]
  simp only [primitive, ofReal_neg, ofReal_one, mul_one, mul_neg, ← sub_eq_add_neg,
    neg_sq, one_pow, sq_sub_sq]
  field_simp
  ring

/-- The area and dipole constraints for m = M₀/(C+D u)³. -/
structure SphereData (c : ℂ) where
  C : ℂ
  R2 : ℝ
  M : ℝ
  radius : 0 < R2
  mass : 0 < M
  center : 0 < C.re
  sector : C.im^2 < 3 * C.re^2
  regular : ∀ u ∈ uIcc (-1 : ℝ) 1, C+(I*R2*c)*u ≠ 0
  normal : (∫ u : ℝ in (-1)..1, (M : ℂ)/(C+(I*R2*c)*u)^3).im = 0
  dipole : (∫ u : ℝ in (-1)..1, ((M : ℂ)*u)/(C+(I*R2*c)*u)^3).re = 0

theorem center_real {C D M : ℂ} (hc : C ≠ 0) (hm : M ≠ 0) (hm' : M.im = 0)
    (hden : C^2-D^2 ≠ 0) (hs : C.im^2 < 3 * C.re^2)
    (h₀ : (2*(M*C)/(C^2-D^2)^2).im = 0)
    (h₁ : (2*(-(M*D))/(C^2-D^2)^2).re = 0) :
    C.im = 0 ∧ D.re = 0 := by
  let J := 2*(M*C)/(C^2-D^2)^2
  let t := D/C
  have hj : J ≠ 0 := div_ne_zero (mul_ne_zero two_ne_zero (mul_ne_zero hm hc))
    (pow_ne_zero 2 hden)
  have hjr : J.re ≠ 0 := fun h => hj (Complex.ext h h₀)
  have hji : J.im = 0 := h₀
  have htr : t.re = 0 := by
    have e : -(J*t) = 2*(-(M*D))/(C^2-D^2)^2 := by
      unfold J t
      field_simp
    rw [← e, neg_re, mul_re, hji, zero_mul, sub_zero, neg_eq_zero] at h₁
    exact (mul_eq_zero.mp h₁).resolve_left hjr
  have hd : D = C*t := by unfold t; field_simp
  have eq : J * C^3 * (1-t^2)^2 = 2*M := by
    unfold J
    have he : C^2 - D^2 = C^2 * (1-t^2) := by rw [hd]; ring
    rw [he] at hden ⊢
    have ht := right_ne_zero_of_mul hden
    field_simp
  have him := congrArg Complex.im eq
  have hc3 : (C^3).im = 0 := by
    generalize C^3 = w at him ⊢
    simp [pow_two, hji, htr, hm'] at him
    have hn : 1 + t.im * t.im ≠ 0 := by nlinarith [sq_nonneg t.im]
    exact (him.resolve_right hn).resolve_left hjr
  have hy : C.im = 0 := by
    have h : C.im * (3*C.re^2-C.im^2) = 0 := by
      simp [pow_succ] at hc3
      convert hc3 using 1
      ring
    exact (mul_eq_zero.mp h).resolve_right (sub_pos.mpr hs).ne'
  exact ⟨hy, by rw [hd, mul_re, hy, htr]; ring⟩

theorem sphere_real {c : ℂ} (s : SphereData c) : s.C.im = 0 ∧ c.im = 0 := by
  let D := I*s.R2*c
  have h₀ := s.normal
  have h₁ := s.dipole
  have e₀ := affine_moment s.M 0 s.regular
  have e₁ := affine_moment 0 s.M s.regular
  simp only [zero_mul, add_zero, zero_add, sub_zero, zero_sub] at e₀ e₁
  rw [e₀] at h₀
  rw [e₁] at h₁
  have hc : s.C ≠ 0 := by simpa using s.regular 0 (by norm_num [uIcc])
  have hp : s.C + D ≠ 0 := by simpa [D] using s.regular 1 (by norm_num [uIcc])
  have hn : s.C - D ≠ 0 := by
    simpa [D, sub_eq_add_neg] using s.regular (-1) (by norm_num [uIcc])
  have hden : s.C^2-D^2 ≠ 0 := by rw [sq_sub_sq]; exact mul_ne_zero hp hn
  obtain ⟨he,hf⟩ := center_real hc (ofReal_ne_zero.mpr s.mass.ne') (ofReal_im _) hden
    s.sector h₀ h₁
  simp [D, s.radius.ne'] at hf
  exact ⟨he, hf⟩

def restriction (A B : ℂ) (Ω : ℝ) : ℂ := B - Ω*A

theorem boost_intersection {x y u v p q : ℝ} (hd : p ≠ q)
    (hp : y-p*x = v-p*u) (hq : y-q*x = v-q*u) : x = u ∧ y = v := by
  have h : (p-q)*(x-u) = 0 := by linarith
  have hx := sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_left (sub_ne_zero.mpr hd))
  subst x
  exact ⟨rfl, by linarith⟩

theorem primary {A B : ℂ} {p q : ℝ} (hd : p ≠ q)
    (plus : SphereData (restriction A B p)) (cosm : SphereData (restriction A B q)) :
    A.im = 0 ∧ B.im = 0 ∧
    ∀ x y : ℝ, y - p*x = (restriction A B p).re →
      y - q*x = (restriction A B q).re → x = A.re ∧ y = B.re := by
  have hp := (sphere_real plus).2
  have hq := (sphere_real cosm).2
  simp [restriction] at hp hq
  obtain ⟨ha,hb⟩ := boost_intersection (x := A.im) (y := B.im) (u := 0) (v := 0)
    hd (by simpa using hp) (by simpa using hq)
  refine ⟨ha,hb,fun x y h k => boost_intersection hd ?_ ?_⟩
  · simpa [restriction] using h
  · simpa [restriction] using k

end NoHair
