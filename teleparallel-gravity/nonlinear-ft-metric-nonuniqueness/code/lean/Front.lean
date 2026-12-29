import Exterior
noncomputable section
namespace Front
set_option autoImplicit false
set_option maxHeartbeats 600000
open Set MeasureTheory Exterior
open scoped ContDiff

def P (s : ℝ) := 4*expNegInvGlue (1000*s)
def d (p : ℝ) := p*L (p/1000)/12
def y (p : ℝ) := (1+2*(p/1000)/(1+p/1000))/12
def H (p r : ℝ) := 2*M (p/1000) - p*r^3/6 + d p ^ 2*r^5
def integrand (p u : ℝ) := 2*d p*y p*u^12 / (Real.sqrt (H p (u^2)))^3
def integral (p z : ℝ) := ∫ u in (0:ℝ)..z, integrand p u
def lapse (s r : ℝ) := 1+deriv P s*integral (P s) (Real.sqrt r)
def rad (p r : ℝ) := -Real.sqrt (r*H p r)

theorem switch (s : ℝ) : ContDiff ℝ ∞ P ∧ 0 ≤ P s ∧
    (s ≤ 0 → P s = 0 ∧ deriv P s = 0 ∧ ∀ r, lapse s r = 1) ∧
    (0 < s → 0 < P s ∧ 0 < deriv P s) := by
  have E : ContDiff ℝ ∞ expNegInvGlue := expNegInvGlue.contDiff
  have Q : HasDerivAt expNegInvGlue (((1000*s)⁻¹)^2*expNegInvGlue (1000*s)) (1000*s) := by
    simpa using expNegInvGlue.hasDerivAt_polynomial_eval_inv_mul 1 (1000*s)
  have D := ((Q.comp s ((hasDerivAt_id' s).const_mul 1000)).const_mul 4).deriv
  change deriv P s = _ at D
  refine ⟨by unfold P; fun_prop, mul_nonneg (by norm_num) (expNegInvGlue.nonneg _),?_,?_⟩
  · intro h
    have Z := expNegInvGlue.zero_of_nonpos (show 1000*s ≤ 0 by linarith)
    simp [lapse,D,P,Z]
  · intro h
    have B := expNegInvGlue.pos_of_pos (show 0 < 1000*s by positivity)
    rw [D]
    unfold P
    constructor <;> positivity

theorem smooth_integral (U : Set (ℝ × ℝ)) (hu : IsOpen U)
    (pos : ∀ a ∈ U, 0 < a.2)
    (ok : ∀ a ∈ U, ∀ v ∈ Icc (0:ℝ) 1, 0 < H (P a.1) ((Real.sqrt a.2*v)^2)) :
    ContDiffOn ℝ ∞ (fun a : ℝ × ℝ => lapse a.1 a.2) U := by
  have E := (switch 0).1
  have W := (contDiff_infty_iff_deriv.mp E).2
  let Z (a : ℝ × ℝ) := Real.sqrt a.2
  have Zs : ContDiffOn ℝ ∞ Z U := contDiffOn_snd.sqrt (fun a ha => (pos a ha).ne')
  let f (a : ℝ × ℝ) (v : ℝ) := integrand (P a.1) (Z a*v)
  have M0 : ContDiffOn ℝ ∞ (Function.uncurry f) (U ×ˢ Icc (0:ℝ) 1) := by
    have S : ContDiffOn ℝ ∞ (fun x : (ℝ × ℝ) × ℝ => Z x.1) (U ×ˢ Icc (0:ℝ) 1) :=
      Zs.comp contDiffOn_fst (fun _ hx => hx.1)
    have N : ∀ x : (ℝ × ℝ) × ℝ, 0 < 1+P x.1.1/1000 := fun x => by
      have := (switch x.1.1).2.1
      positivity
    have A : ∀ x ∈ U ×ˢ Icc (0:ℝ) 1, 0 < H (P x.1.1) ((Z x.1*x.2)^2) :=
      fun x hx => ok _ hx.1 _ hx.2
    let D := U ×ˢ Icc (0:ℝ) 1
    have X : ContDiffOn ℝ ∞ (fun x : (ℝ × ℝ) × ℝ => P x.1.1) D :=
      E.comp_contDiffOn (contDiff_fst.comp contDiff_fst).contDiffOn
    have Q : ContDiffOn ℝ ∞ (fun x : (ℝ × ℝ) × ℝ => P x.1.1 / 1000) D :=
      X.div contDiffOn_const (fun _ _ => (by norm_num : (1000:ℝ) ≠ 0))
    have T : ContDiffOn ℝ ∞ (fun x : (ℝ × ℝ) × ℝ => 1+P x.1.1/1000) D :=
      contDiffOn_const.add Q
    have Mc : ContDiffOn ℝ ∞ (fun x : (ℝ × ℝ) × ℝ => M (P x.1.1/1000)) D :=
      contDiffOn_const.div (T.pow 2) (fun x _ => pow_ne_zero 2 (N x).ne')
    have dc : ContDiffOn ℝ ∞ (fun x : (ℝ × ℝ) × ℝ => d (P x.1.1)) D :=
      (X.mul (contDiffOn_const.add (Q.div (contDiffOn_const.mul T)
        (fun x _ => mul_ne_zero (by norm_num : (2:ℝ) ≠ 0) (N x).ne')))).div
          contDiffOn_const (fun _ _ => (by norm_num : (12:ℝ) ≠ 0))
    have yc : ContDiffOn ℝ ∞ (fun x : (ℝ × ℝ) × ℝ => y (P x.1.1)) D :=
      (contDiffOn_const.add ((contDiffOn_const.mul Q).div T (fun x _ => (N x).ne'))).div
          contDiffOn_const (fun _ _ => (by norm_num : (12:ℝ) ≠ 0))
    have V : ContDiffOn ℝ ∞ (fun x : (ℝ × ℝ) × ℝ => Z x.1*x.2) D := S.mul contDiffOn_snd
    have B : ContDiffOn ℝ ∞ (fun x : (ℝ × ℝ) × ℝ => H (P x.1.1) ((Z x.1*x.2)^2)) D :=
      ((contDiffOn_const.mul Mc).sub ((X.mul ((V.pow 2).pow 3)).div contDiffOn_const
        (fun _ _ => (by norm_num : (6:ℝ) ≠ 0)))).add ((dc.pow 2).mul ((V.pow 2).pow 5))
    have C := B.sqrt (fun x hx => (A x hx).ne')
    have Num : ContDiffOn ℝ ∞ (fun x : (ℝ × ℝ) × ℝ =>
        2*d (P x.1.1)*y (P x.1.1)*(Z x.1*x.2)^12) D :=
      ((contDiffOn_const.mul dc).mul yc).mul (V.pow 12)
    exact Num.div (C.pow 3) (fun x hx => pow_ne_zero 3 (Real.sqrt_pos.mpr (A x hx)).ne')
  have mi : volume (Ioc (0:ℝ) 1) ≠ ⊤ := by simp
  have K := ContDiffOn.parametric_integral (f := f) hu isCompact_Icc Ioc_subset_Icc_self M0 mi
  have I : ContDiffOn ℝ ∞ (fun a : ℝ × ℝ => integral (P a.1) (Z a)) U := by
    apply (Zs.mul K).congr
    intro a ha
    have z : Z a ≠ 0 := (Real.sqrt_pos.mpr (pos a ha)).ne'
    simp only [f,integral,← intervalIntegral.integral_of_le zero_le_one]
    rw [intervalIntegral.integral_comp_mul_left _ z,mul_zero,mul_one,smul_eq_mul,
      mul_inv_cancel_left₀ z]
  exact contDiffOn_const.add ((W.comp_contDiffOn contDiffOn_fst).mul I)

theorem radial_integral (p r : ℝ) (hr : 0 < r)
    (h : ∀ x ∈ Icc 0 (Real.sqrt r), 0 < H p (x^2)) :
    HasDerivAt (fun z => integral p (Real.sqrt z))
      (-r*(-d p*r^3)*(-y p*r^3)/(rad p r)^3) r := by
  have top : Continuous (fun u : ℝ => 2*d p*y p*u^12) := by fun_prop
  have bot : Continuous (fun u : ℝ => (Real.sqrt (H p (u^2)))^3) := by
    unfold H
    fun_prop
  have C : ContinuousOn (integrand p) (uIcc 0 (Real.sqrt r)) := by
    rw [uIcc_of_le (Real.sqrt_nonneg _)]
    exact top.continuousOn.div bot.continuousOn
      (fun x hx => pow_ne_zero 3 (Real.sqrt_pos.mpr (h x hx)).ne')
  have A : 0 < H p r := by
    simpa [Real.sq_sqrt hr.le] using h _ ⟨Real.sqrt_nonneg _,le_rfl⟩
  have D : ContinuousAt (integrand p) (Real.sqrt r) := by
    exact top.continuousAt.div bot.continuousAt
      (pow_ne_zero 3 (Real.sqrt_pos.mpr (h _ ⟨Real.sqrt_nonneg _,le_rfl⟩)).ne')
  have m : Measurable (integrand p) := by unfold integrand H; fun_prop
  have G := intervalIntegral.integral_hasDerivAt_right C.intervalIntegrable
    m.stronglyMeasurable.stronglyMeasurableAtFilter D
  convert G.comp r ((hasDerivAt_id' r).sqrt hr.ne') using 1
  · rfl
  · unfold rad integrand
    rw [Real.sq_sqrt hr.le,Real.sqrt_mul hr.le]
    have R := Real.sqrt_pos.mpr hr
    have Q := Real.sqrt_pos.mpr A
    field_simp
    ring_nf
    rw [show (14:ℕ) = 2*7 by decide,pow_mul,Real.sq_sqrt hr.le]
    ring
end Front
