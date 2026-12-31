module
public import Wronskian

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

theorem reject32_no_turn_all (N A ε β T : ℝ) (D V f : ℝ → ℝ)
    (hn : 1 ≤ N) (ha : 1 ≤ A) (he : 0 < ε) (he' : ε ≤ 1) (hb : Calibration β)
    (hT : T ≤ 1) (hA : A*ε ≤ 25098407/10^5)
    (r : Ray D V f T) (hf : Early (N*(A*β)) (4*ε*L^2/N) T f) :
    ∀ t ∈ Icc 0 T, V t > 0 := by
  obtain ⟨n,ab,k,hs,eq⟩ := parameters N A ε β hn ha he he' hb
  have dom := domination _ _ _ _ (mul_pos n ab) (div_pos k n) hT hf
  apply exclude_first_zero _ _ _ _ _ _ r (mul_pos n ab) (div_pos k n) hs hT dom
  rw [eq]
  exact ((threshold A ε β ha he hb).2 hA).le

theorem reject33_accel_pos (E : ℝ → ℝ) (x : PathSpace) (hp : ∀ t, 0 < E t) :
    ∀ t, 0 > accel E x t := by
  intro t
  exact mul_pos (hp t) (lt_of_lt_of_le (by norm_num : (0:ℝ) < 999/1000) (le_max_right _ _))

theorem reject34_position_floor (E : ℝ → ℝ) (x : PathSpace) (he : Continuous E)
    (hp : ∀ t, 0 < E t) (t : ℝ) (ht : t ∈ Icc 0 1) : 1001/1000 ≤ position E x t := by
  have h : (∫ _ in (0:ℝ)..t, -(1/1000:ℝ)) ≤ primitive (speed E x) t := by
    refine integral_mono_on ht.1 (intervalIntegrable_const) ((speed_cont E x he).intervalIntegrable _ _)
      (fun s hs => le_add_of_nonneg_right ?_)
    exact intervalIntegral.integral_nonneg hs.1 (fun u _ => (accel_pos E x hp u).le)
  rw [intervalIntegral.integral_const, smul_eq_mul] at h
  unfold position
  linarith only [h,ht.2]

theorem reject35_speed_diff (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t)
    (hm : primitive E 1 ≤ 1/2) (x y : PathSpace) (t : ℝ) (ht : t ∈ Icc 0 1) :
    |speed E x t - speed E y t| ≤ 1/3 * dist x y := by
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

theorem reject36_contraction (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t)
    (hm : primitive E 1 ≤ 1/2) : ContractingWith (1/4) (update E he) := by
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

theorem reject37_solve (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t)
    (hm : primitive E 1 ≤ 1/2) :
    ∃ D V, Ray D V E 1 ∧ ∀ t ∈ Icc 0 1, 1001/1000 ≤ D t := by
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

theorem reject38_gain (D V E : ℝ → ℝ) (r : Ray D V E 1) (he : Continuous E)
    (hp : ∀ t, 0 < E t) (hd : ∀ t ∈ Icc 0 1, 999/1000 ≤ D t)
    (T : ℝ) (ht : T ∈ Icc 0 1) (hm : 1/999 < primitive E T) : 0 > V T := by
  have h := drop (fun s => 999/1000 * primitive E s - V s)
    (fun s => 999/1000 * E s - E s * D s) T ht.1
    ((continuousOn_const.mul (prim_cont E he).continuousOn).sub
      (r.vc.mono (Icc_subset_Icc le_rfl ht.2)))
    (fun s hs => ((prim_deriv _ he s).const_mul (999/1000)).sub
      (r.vd s ⟨hs.1, hs.2.trans_le ht.2⟩))
    (by
      intro s hs
      rw [mul_comm (E s)]
      exact sub_nonpos.mpr (mul_le_mul_of_nonneg_right
        (hd s ⟨hs.1.le,hs.2.le.trans ht.2⟩) (hp s).le))
  rw [prim_zero,r.v0] at h
  linarith only [h,hm]

theorem reject39_not_yet (D V : ℝ → ℝ) (B K T : ℝ) (r : Ray D V (env B K) 1)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht : T ∈ Icc 0 1)
    (hv : StrictMonoOn V (Icc 0 1)) (hm : primitive (env B K) T ≤ 1/999 - B) :
    V T > 0 := by
  by_contra! h
  have left : V 0 ≤ 0 := by rw [r.v0]; norm_num
  obtain ⟨u,hu,hu'⟩ := intermediate_value_Icc ht.1
    (r.vc.mono (Icc_subset_Icc le_rfl ht.2)) (show 0 ∈ Icc (V 0) (V T) from ⟨left,h⟩)
  have hu1 := hu.2.trans ht.2
  have p := restrict_ray _ _ _ _ _ r hu1
  have neg : ∀ t ∈ Ioo 0 u, V t ≤ 0 := by
    intro t h'
    exact (hv ⟨h'.1.le,h'.2.le.trans hu1⟩ ⟨hu.1,hu1⟩ h'.2).le.trans_eq hu'
  have hd := acceleration _ _ _ _ _ _ p hb hk (fun _ _ => le_rfl) neg
  have v := velocity_local _ _ _ _ _ _ p hb hk hs hu.1 hu1 (fun _ _ => le_rfl) hd
  have m := ((prim_mono _ (env_cont B K hb hk) (fun s => env_pos B K s hb hk)).monotone hu.2).trans hm
  have hc : 0 < (999/1000 + 400*B) := by positivity
  linarith only [v,hu',hb,sq_nonneg B,mul_le_mul_of_nonneg_left m hc.le]

end Polar
