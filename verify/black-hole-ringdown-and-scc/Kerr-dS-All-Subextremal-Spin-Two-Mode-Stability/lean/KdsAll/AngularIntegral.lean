import Mathlib
import KdsAll.Spherical

/-! Quadratic-form integration on interior tests and passage to the form closure. -/
namespace KdsAll.Charts
noncomputable section
open Set MeasureTheory Filter Topology

set_option maxHeartbeats 1500000

/-- A real C¹ test on a compact interior interval with zero boundary trace. -/
structure Test where
  l : ℝ
  r : ℝ
  s : ℝ → ℝ
  t : ℝ → ℝ
  hl : -1 < l
  hr : r < 1
  hlr : l ≤ r
  ds : ∀ u ∈ Icc l r, HasDerivAt s (t u) u
  dt : ContinuousOn t (Icc l r)
  left : s l = 0
  right : s r = 0

variable (T : Test) (m z α b c : ℝ)

def boundary (u : ℝ) :=
  (min m 2 - max m 2*u + p u*(b+c*u)) * (T.s u)^2

def boundaryD (u : ℝ) :=
  (-max m 2 - 2*u*(b+c*u) + p u*c)*(T.s u)^2 +
    2*(min m 2 - max m 2*u + p u*(b+c*u))*T.s u*T.t u

def density (u : ℝ) :=
  p u*g α u*(T.t u)^2 + angularPotential m z α u*(T.s u)^2

def mass := ∫ u in T.l..T.r, (T.s u)^2
def energy := ∫ u in T.l..T.r, density T m z α u

theorem Test.inside (u : ℝ) (hu : u ∈ Icc T.l T.r) : |u| < 1 :=
  abs_lt.mpr ⟨T.hl.trans_le hu.1, hu.2.trans_lt T.hr⟩

theorem Test.cs : ContinuousOn T.s (Icc T.l T.r) :=
  fun u hu => (T.ds u hu).continuousAt.continuousWithinAt

theorem boundary_deriv (u : ℝ) (hu : u ∈ Icc T.l T.r) :
    HasDerivAt (boundary T m b c) (boundaryD T m b c u) u := by
  have idu := hasDerivAt_id' u
  have d₁ := (idu.const_mul (max m 2)).const_sub (min m 2)
  have d₂ := ((idu.fun_pow 2).const_sub 1).fun_mul ((idu.const_mul c).const_add b)
  convert (d₁.add d₂).fun_mul ((T.ds u hu).fun_pow 2) using 1
  · rfl
  unfold boundaryD p
  norm_num
  ring

theorem boundary_int : IntervalIntegrable (boundaryD T m b c) volume T.l T.r := by
  have hs := T.cs
  have ht := T.dt
  apply ContinuousOn.intervalIntegrable
  rw [uIcc_of_le T.hlr]
  unfold boundaryD p
  fun_prop

theorem boundary_zero :
    (∫ u in T.l..T.r, boundaryD T m b c u) = 0 := by
  have int := boundary_int T m b c
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt
    (f:=boundary T m b c) (by rw [uIcc_of_le T.hlr]; exact boundary_deriv T m b c) int]
  simp [boundary, T.left, T.right]

theorem density_integrable (ha : 0 ≤ α) :
    IntervalIntegrable (density T m z α) volume T.l T.r := by
  have hs := T.cs
  have ht := T.dt
  apply ContinuousOn.intervalIntegrable
  rw [uIcc_of_le T.hlr]
  have nozero : ∀ u ∈ Icc T.l T.r, (1-u^2)*(1+α*u^2) ≠ 0 := by
    intro u hu
    exact (mul_pos (sphere_pos (T.inside u hu)) (by positivity)).ne'
  unfold density angularPotential p g
  fun_prop (disch:=exact nozero)

theorem density_lower {m z α b c v : ℝ} (ha : 0 ≤ α) (hz : 0 ≤ z)
    (hm : 2*z ≤ m) (u : ℝ) (hu : u ∈ Icc T.l T.r)
    (hq : lower m z 0 + v ≤ quotient m z u (b+c*u) c) :
    (lower m z α + v)*(T.s u)^2 ≤ density T m z α u - boundaryD T m b c u := by
  have hi := T.inside u hu
  have hp := sphere_pos hi
  have h₀ := angular_bound ha hi hz hm (sq_nonneg (T.s u)) (sq_nonneg (T.t u))
  have h₁ := mul_le_mul_of_nonneg_right hq (sq_nonneg (T.s u))
  have h₂ := ground_state u (logSlope m u (b+c*u)) (logSlopeD m u c) (T.s u) (T.t u)
  have h₃ := mul_nonneg hp.le (sq_nonneg (T.t u-logSlope m u (b+c*u)*T.s u))
  have eq : lower m z α = lower m z 0 + (9/10*m^2-3)*α := by unfold lower; ring
  have db : boundaryD T m b c u =
      (-2*u*logSlope m u (b+c*u)+p u*logSlopeD m u c)*(T.s u)^2 +
        2*p u*logSlope m u (b+c*u)*T.s u*T.t u := by
    unfold boundaryD logSlope logSlopeD
    field_simp
    ring
  rw [eq, db]
  unfold quotient at h₁
  unfold density
  linarith only [h₀, h₁, h₂, h₃]

theorem integrate_by_parts {m z α b c k : ℝ} (ha : 0 ≤ α)
    (hpoint : ∀ u ∈ Icc T.l T.r, k*(T.s u)^2 ≤ density T m z α u - boundaryD T m b c u) :
    k * mass T ≤ energy T m z α := by
  have sm : IntervalIntegrable (fun u => (T.s u)^2) volume T.l T.r := by
    apply ContinuousOn.intervalIntegrable
    rw [uIcc_of_le T.hlr]
    exact T.cs.pow 2
  have bd := boundary_int T m b c
  have dn := density_integrable T m z α ha
  have res := intervalIntegral.integral_mono_on T.hlr (sm.const_mul k)
    (dn.sub bd) hpoint
  rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_sub dn bd,
    boundary_zero, sub_zero] at res
  exact res

theorem integral_lower {m z α b c v : ℝ} (ha : 0 ≤ α) (hz : 0 ≤ z)
    (hm : 2*z ≤ m)
    (hq : ∀ u : ℝ, |u| < 1 → lower m z 0 + v ≤ quotient m z u (b+c*u) c) :
    (lower m z α + v) * mass T ≤ energy T m z α := by
  exact integrate_by_parts T ha (fun u hu =>
    density_lower T ha hz hm u hu (hq u (T.inside u hu)))

/-- For zero frequency the form correction is at least (2m²−3)α. -/
theorem integrated_zero {m α : ℝ} (ha : 0 ≤ α) (hm : 0 ≤ m) :
    (5+(2*m^2-3)*α)*mass T ≤ energy T m 0 α := by
  apply integrate_by_parts T (b:=0) (c:=0) ha
  intro u hu
  have hi := T.inside u hu
  have hp := sphere_pos hi
  have hg : 0 < g α u := by unfold g; positivity
  have hq : lower m 0 0 + 0 ≤ quotient m 0 u (0+0*u) 0 := by
    simpa [lin] using jacobi_bound hi m 0
  have h₀ := density_lower T (α:=0) (by norm_num) (by norm_num) (by simpa using hm) u hu hq
  have h₁ : 5 ≤ lower m 0 0 := by
    simp [lower]
    nlinarith [show 2 ≤ max m 2 from le_max_right _ _]
  have h₂ : (2*m^2-3)*α ≤ angularPotential m 0 α u - angularPotential m 0 0 u := by
    have h := form_identity ha hi m 0
    have h' := form_identity (α:=0) le_rfl hi m 0
    simp only [errorTerm, mul_zero, zero_pow, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true,
      zero_mul, zero_div, add_zero, sub_zero] at h h'
    linarith only [h, h', show 0 ≤ α*u^2*(m-2*u)^2/p u by positivity,
      show 0 ≤ α^2*p u*(m+2*u)^2/g α u by positivity, show 0 ≤ α*u^2 by positivity]
  unfold density g at h₀ ⊢
  linarith only [h₀, mul_le_mul_of_nonneg_right h₁ (sq_nonneg (T.s u)),
    mul_le_mul_of_nonneg_right h₂ (sq_nonneg (T.s u)),
    show 0 ≤ p u*α*u^2*(T.t u)^2 by positivity]

/-- Integrated (8) on the core, without normalization. -/
theorem integrated_eight {m z α : ℝ} (ha : 0 ≤ α) (hz : 0 ≤ z)
    (hm : 2*z ≤ m) : lower m z α * mass T ≤ energy T m z α := by
  simpa only [add_zero] using integral_lower T (b:=lin m z) (c:=0) (v:=0)
    ha hz hm (by intro u hu; simpa using jacobi_bound hu m z)

/-- The improved integrated bound used in the compactified check. -/
theorem integrated_improved {m z α : ℝ} (ha : 0 ≤ α) (hz : 0 ≤ z)
    (hm : 2*z ≤ m) (hm' : 2 ≤ m) :
    (lower m z α + 10*z^2/63)*mass T ≤ energy T m z α :=
  integral_lower T ha hz hm (fun _ hu => quadratic_bound hu hm' hz hm)

/-- Closure for complex-valued tests. The two real components may have
different compact supports. No existence of an eigenfunction is assumed. -/
def ClosedValue (m z α L : ℝ) : Prop :=
  ∃ R I : ℕ → Test, Tendsto (fun j => mass (R j) + mass (I j)) atTop (𝓝 1) ∧
    Tendsto (fun j => energy (R j) m z α + energy (I j) m z α) atTop (𝓝 L)

theorem ClosedValue.bound {m z α L K : ℝ} (h : ClosedValue m z α L)
    (hb : ∀ S : Test, K*mass S ≤ energy S m z α) : K ≤ L := by
  obtain ⟨R, I, hmass, henergy⟩ := h
  have lim := hmass.const_mul K
  rw [mul_one] at lim
  exact le_of_tendsto_of_tendsto' lim henergy fun j => by
    rw [mul_add]
    exact add_le_add (hb (R j)) (hb (I j))

theorem ClosedValue.eight {m z α L : ℝ} (h : ClosedValue m z α L)
    (ha : 0 ≤ α) (hz : 0 ≤ z) (hm : 2*z ≤ m) : lower m z α ≤ L :=
  h.bound (fun S => integrated_eight S ha hz hm)

/-- The angular lower bound (8) for every normalized value in the closure. -/
theorem eight {m z α L : ℝ} (h : ClosedValue m z α L)
    (ha : 0 ≤ α) (hz : 0 ≤ z) (hm : 2*z ≤ m) :
    max m 2 * (max m 2 + 1)-1-2*m*z-4*min m 2*z/(max m 2 + 1)+(9/10*m^2-3)*α ≤ L :=
  h.eight ha hz hm

theorem ClosedValue.improved {m z α L : ℝ} (h : ClosedValue m z α L)
    (ha : 0 ≤ α) (hz : 0 ≤ z) (hm : 2*z ≤ m) (hm' : 2 ≤ m) :
    lower m z α + 10*z^2/63 ≤ L :=
  h.bound (fun S => integrated_improved S ha hz hm hm')

theorem ClosedValue.zero {m α L : ℝ} (h : ClosedValue m 0 α L)
    (ha : 0 ≤ α) (hm : 0 ≤ m) : 5+(2*m^2-3)*α ≤ L :=
  h.bound (fun S => integrated_zero S ha hm)

theorem ClosedValue.zero_mode {m α L : ℝ} (h : ClosedValue m 0 α L)
    (ha : 0 ≤ α) (hm : 1 ≤ m) : 5-α ≤ L := by
  have h' := h.zero ha (by linarith)
  linarith only [h', mul_nonneg (show 0 ≤ m^2-1 by nlinarith) ha]

end
end KdsAll.Charts
