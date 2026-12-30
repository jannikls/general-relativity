module
public import Reduction.Bulk
public import Mathlib.Analysis.Calculus.Deriv.MeanValue
public import Mathlib.Tactic.LinearCombination

/-!
Two regular branches of the flux. All derivative and scaled-minor inputs
are strictly inside the branches. At sound only the two Taylor identities
and the value of the jump are used.
-/
@[expose] public section
namespace Reduction

open Set Filter Topology Matrix
open scoped ComplexOrder

/-- Cancellation of the off-diagonal entry of the principal pair. -/
theorem pair_cancel {u v : ℝ} (hd : v ≠ u) (η a b p q : ℝ) :
    η * (a*p + b*q) + (u-v)*(η * (a*p + b*q)/(v-u)) = 0 := by
  field_simp [sub_ne_zero.mpr hd]
  ring

/-- Contribution of the diagonal speeds to the second correction.
The remaining terms, including the derivative of K, still have to be tested. -/
theorem correction {ε u v : ℂ} (he : ε ≠ 0) (hd : v ≠ u) (χ B : ℂ) :
    let K := (4/5:ℂ)*Complex.I*ε*χ*B/(v-u)
    (-Complex.I)*u/ε*K + K*(Complex.I*v/ε) = -(4/5:ℂ)*χ*B := by
  dsimp
  field_simp [sub_ne_zero.mpr hd]
  linear_combination χ*B*(v-u)*Complex.I_sq

/-- p and q are the Taylor coefficients of the acoustic variable and
the shear βv, respectively. E is ε(Db)_0. R contains the common forcing. -/
structure SonicTaylor (w : ℂ) where
  a : ℂ
  a₁ : ℂ
  E : ℂ
  p₀ : ℂ
  p₁ : ℂ
  q₀ : ℂ
  q₁ : ℂ
  R₀ : ℂ
  R₁ : ℂ
  pivot : a ≠ 0
  shifted : a ≠ E
  mode0 : a*p₀ + R₀ = 0
  shear0 : a*q₀ + R₀ = 0
  mode1 : a*p₁ + a₁*p₀ + R₁ = E*p₁
  shear1 : a*q₁ + a₁*q₀ + R₁ = E*q₁
  quotient : w = p₁ - q₁

theorem SonicTaylor.vanish {w : ℂ} (t : SonicTaylor w) : w = 0 := by
  have he : t.p₀ = t.q₀ := mul_left_cancel₀ t.pivot
    (add_right_cancel (t.mode0.trans t.shear0.symm))
  apply (mul_eq_zero.mp (show (t.a - t.E)*w = 0 by
    conv => lhs; rhs; rw [t.quotient]
    linear_combination t.mode1 - t.shear1 - t.a₁*he)).resolve_left
  exact sub_ne_zero.mpr t.shifted

/-- The diagonal jump coefficient is unrestricted. -/
theorem sound_continuity {w : ℂ} (t : SonicTaylor w)
    {left right jump : ℝ} (h : right - left = jump*‖w‖^2) : right = left := by
  apply sub_eq_zero.mp
  rw [h, t.vanish]
  simp

structure Branch (a b : ℝ) where
  F : ℝ → ℝ
  V : ℝ → State
  Bhat : ℝ → Form
  speed : ℝ → ℝ
  cont : ContinuousOn F (Icc a b)
  pos : ∀ x ∈ Ioo a b, 0 < speed x
  derivative : ∀ x ∈ Ioo a b,
    HasDerivAt F (qform (Bhat x) (V x) / speed x) x
  witness : ∀ x ∈ Ioo a b, ∃ d : ℝ, ∃ i : Four, d ≠ 0 ∧
    LeadingMinors ((sonicScale d i)ᴴ * Bhat x * sonicScale d i)

theorem Branch.increasing {a b : ℝ} (J : Branch a b) :
    MonotoneOn J.F (Icc a b) := by
  apply monotoneOn_of_deriv_nonneg (convex_Icc a b) J.cont
  · rw [interior_Icc]
    exact fun x hx ↦ (J.derivative x hx).differentiableAt.differentiableWithinAt
  rw [interior_Icc]
  intro x hx
  obtain ⟨d,i,hd,hm⟩ := J.witness x hx
  rw [(J.derivative x hx).deriv]
  exact div_nonneg (qform_sign (scaled_bhat hd hm) _).1 (J.pos x hx).le

theorem Branch.rigid {a b : ℝ} (J : Branch a b) (he : J.F b ≤ J.F a)
    (x : ℝ) (hx : x ∈ Ioo a b) : J.V x = 0 := by
  have hab := (hx.1.trans hx.2).le
  have heq : J.F =ᶠ[𝓝 x] fun _ ↦ J.F a := by
    filter_upwards [Ioo_mem_nhds hx.1 hx.2] with z hz
    have hz' := Ioo_subset_Icc_self hz
    exact le_antisymm ((J.increasing hz' (right_mem_Icc.mpr hab) hz.2.le).trans he)
      (J.increasing (left_mem_Icc.mpr hab) hz' hz.1.le)
  have hz := (J.derivative x hx).unique ((hasDerivAt_const x (J.F a)).congr_of_eventuallyEq heq)
  obtain ⟨d,i,hd,hm⟩ := J.witness x hx
  by_contra hn
  exact (div_pos ((qform_sign (scaled_bhat hd hm) _).2 hn) (J.pos x hx)).ne hz.symm

theorem across_sound {c : ℝ} (hc : c ∈ Ioo (0:ℝ) 1) (L : Branch 0 c) (R : Branch c 1)
    (center : L.F 0 = 0) (light : R.F 1 ≤ 0) {w : ℂ} (t : SonicTaylor w) {jump : ℝ}
    (hj : R.F c - L.F c = jump*‖w‖^2) :
    (∀ x ∈ Ioo 0 c, L.V x = 0) ∧ (∀ x ∈ Ioo c 1, R.V x = 0) := by
  have hl := L.increasing (left_mem_Icc.mpr hc.1.le) (right_mem_Icc.mpr hc.1.le) hc.1.le
  have hr := R.increasing (left_mem_Icc.mpr hc.2.le) (right_mem_Icc.mpr hc.2.le) hc.2.le
  have he := sound_continuity t hj
  exact ⟨L.rigid (he.ge.trans (hr.trans (light.trans center.ge))),
    R.rigid (light.trans (center.ge.trans (hl.trans he.ge)))⟩

/-- An external reduction must produce these data, including at least
one nonzero ordinary value on one of the two branches. -/
def NonzeroCurrent : Prop :=
  ∃ c ∈ Ioo (0:ℝ) 1, ∃ (L : Branch 0 c) (R : Branch c 1),
    L.F 0 = 0 ∧ R.F 1 ≤ 0 ∧
    (∃ (w : ℂ) (jump : ℝ), Nonempty (SonicTaylor w) ∧ R.F c - L.F c = jump*‖w‖^2) ∧
    ((∃ x ∈ Ioo 0 c, L.V x ≠ 0) ∨ ∃ x ∈ Ioo c 1, R.V x ≠ 0)

theorem no_current : ¬ NonzeroCurrent := by
  rintro ⟨c,hc,L,R,h0,h1,⟨w,jump,⟨t⟩,hj⟩,h⟩
  have he := across_sound hc L R h0 h1 t hj
  rcases h with ⟨x,hx,hn⟩ | ⟨x,hx,hn⟩
  · exact hn (he.1 x hx)
  · exact hn (he.2 x hx)

end Reduction
