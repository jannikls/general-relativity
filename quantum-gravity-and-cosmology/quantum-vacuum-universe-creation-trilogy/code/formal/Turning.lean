module
public import Estimates

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

/- The sharpness witness uses the full clipped profile.
   For an arbitrary positive continuous E of mass ≤ 1/2, solve the
   Volterra equation on C[0,1] by contraction. The temporary lower
   obstacle in accel is redundant at the fixed point. -/
abbrev PathSpace := C(Icc (0:ℝ) 1, ℝ)
def accel (E : ℝ → ℝ) (x : PathSpace) (t : ℝ) : ℝ :=
  E t * max (x (projIcc 0 1 zero_le_one t)) (999/1000)
def speed (E : ℝ → ℝ) (x : PathSpace) (t : ℝ) : ℝ :=
  -(1/1000) + primitive (accel E x) t
def position (E : ℝ → ℝ) (x : PathSpace) (t : ℝ) : ℝ :=
  1 + primitive (speed E x) t

theorem accel_cont (E : ℝ → ℝ) (x : PathSpace) (he : Continuous E) :
    Continuous (accel E x) := by
  exact he.mul ((x.continuous.comp continuous_projIcc).max continuous_const)

theorem speed_cont (E : ℝ → ℝ) (x : PathSpace) (he : Continuous E) :
    Continuous (speed E x) := by
  exact continuous_const.add (prim_cont _ (accel_cont E x he))

theorem position_cont (E : ℝ → ℝ) (x : PathSpace) (he : Continuous E) :
    Continuous (position E x) := by
  exact continuous_const.add (prim_cont _ (speed_cont E x he))

def update (E : ℝ → ℝ) (he : Continuous E) (x : PathSpace) : PathSpace :=
  ⟨fun t => position E x t, (position_cont E x he).comp continuous_subtypeVal⟩

theorem accel_pos (E : ℝ → ℝ) (x : PathSpace) (hp : ∀ t, 0 < E t) :
    ∀ t, 0 < accel E x t := by
  intro t
  exact mul_pos (hp t) (lt_of_lt_of_le (by norm_num : (0:ℝ) < 999/1000) (le_max_right _ _))

theorem position_floor (E : ℝ → ℝ) (x : PathSpace) (he : Continuous E)
    (hp : ∀ t, 0 < E t) (t : ℝ) (ht : t ∈ Icc 0 1) : 999/1000 ≤ position E x t := by
  have h : (∫ _ in (0:ℝ)..t, -(1/1000:ℝ)) ≤ primitive (speed E x) t := by
    refine integral_mono_on ht.1 (intervalIntegrable_const) ((speed_cont E x he).intervalIntegrable _ _)
      (fun s hs => le_add_of_nonneg_right ?_)
    exact intervalIntegral.integral_nonneg hs.1 (fun u _ => (accel_pos E x hp u).le)
  rw [intervalIntegral.integral_const, smul_eq_mul] at h
  unfold position
  linarith only [h,ht.2]

theorem prim_diff (a b g : ℝ → ℝ) (ha : Continuous a) (hb : Continuous b) (hg : Continuous g)
    (t : ℝ) (ht : 0 ≤ t) (h : ∀ s ∈ Icc 0 t, |a s - b s| ≤ g s) :
    |primitive a t - primitive b t| ≤ primitive g t := by
  unfold primitive
  rw [← intervalIntegral.integral_sub (ha.intervalIntegrable _ _) (hb.intervalIntegrable _ _),
      ← Real.norm_eq_abs]
  exact (intervalIntegral.norm_integral_le_integral_norm ht).trans (integral_mono_on ht
    ((ha.sub hb).norm.intervalIntegrable _ _) (hg.intervalIntegrable _ _)
    (fun s hs => by simpa only [Real.norm_eq_abs] using h s hs))

theorem speed_diff (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t)
    (hm : primitive E 1 ≤ 1/2) (x y : PathSpace) (t : ℝ) (ht : t ∈ Icc 0 1) :
    |speed E x t - speed E y t| ≤ 1/2 * dist x y := by
  unfold speed
  rw [add_sub_add_left_eq_sub]
  have h := prim_diff _ _ (fun s => E s * dist x y) (accel_cont E x he) (accel_cont E y he)
    (he.mul continuous_const) t ht.1 (by
      intro s _
      rw [accel,accel,← mul_sub,abs_mul,abs_of_pos (hp s)]
      apply mul_le_mul_of_nonneg_left _ (hp s).le
      apply (abs_max_sub_max_le_abs _ _ _).trans
      rw [← Real.dist_eq]
      exact ContinuousMap.dist_apply_le_dist _)
  unfold primitive at h
  rw [intervalIntegral.integral_mul_const] at h
  exact h.trans (mul_le_mul_of_nonneg_right
    (((prim_mono E he hp).monotone ht.2).trans hm) dist_nonneg)

theorem contraction (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t)
    (hm : primitive E 1 ≤ 1/2) : ContractingWith (1/2) (update E he) := by
  refine ⟨by norm_num, lipschitzWith_iff_dist_le_mul.mpr ?_⟩
  intro x y
  apply (ContinuousMap.dist_le (by positivity)).mpr
  intro t
  rw [Real.dist_eq]
  change |position E x t - position E y t| ≤ _
  rw [position,position,add_sub_add_left_eq_sub]
  have h := prim_diff _ _ (fun _ => 1/2 * dist x y) (speed_cont E x he) (speed_cont E y he)
    continuous_const t t.property.1 (fun s hs => speed_diff E he hp hm x y s
      ⟨hs.1,hs.2.trans t.property.2⟩)
  unfold primitive at h
  rw [intervalIntegral.integral_const,smul_eq_mul,sub_zero] at h
  push_cast
  exact h.trans (mul_le_of_le_one_left (by positivity) t.property.2)

theorem solve (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t)
    (hm : primitive E 1 ≤ 1/2) :
    ∃ D V, Ray D V E 1 ∧ ∀ t ∈ Icc 0 1, 999/1000 ≤ D t := by
  let x := ContractingWith.fixedPoint (update E he) (contraction E he hp hm)
  have fx : update E he x = x := (contraction E he hp hm).fixedPoint_isFixedPt
  have floor := position_floor E x he hp
  refine ⟨position E x, speed E x, ⟨(position_cont E x he).continuousOn,
    (speed_cont E x he).continuousOn,?_,?_,?_,?_,?_⟩,floor⟩
  · intro t _
    exact (prim_deriv _ (speed_cont E x he) t).const_add 1
  · intro t ht
    have ht' := Ioo_subset_Icc_self ht
    have hx : x ⟨t,ht'⟩ = position E x t :=
      (congrArg (fun y : PathSpace => y ⟨t,ht'⟩) fx).symm
    have eq : accel E x t = E t * position E x t := by
      rw [accel,projIcc_of_mem _ ht',hx,max_eq_left (floor t ht')]
    rw [← eq]
    exact (prim_deriv _ (accel_cont E x he) t).const_add (-(1/1000))
  · simp [position,prim_zero]
  · simp [speed,prim_zero]
  · intro t ht
    exact lt_of_lt_of_le (by norm_num) (floor t ht)

end Polar
