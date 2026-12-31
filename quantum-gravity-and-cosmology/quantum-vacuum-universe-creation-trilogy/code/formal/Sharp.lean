module
public import Turning

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

theorem restrict_ray (D V f : ℝ → ℝ) (T U : ℝ) (r : Ray D V f T) (h : U ≤ T) :
    Ray D V f U := by
  have sub : Icc 0 U ⊆ Icc 0 T := Icc_subset_Icc le_rfl h
  have sub' : Ioo 0 U ⊆ Ioo 0 T := Ioo_subset_Ioo le_rfl h
  exact ⟨r.dc.mono sub,r.vc.mono sub,fun s hs => r.dd s (sub' hs),
    fun s hs => r.vd s (sub' hs),r.d0,r.v0,fun s hs => r.pos s (sub hs)⟩

theorem gain (D V E : ℝ → ℝ) (r : Ray D V E 1) (he : Continuous E)
    (hp : ∀ t, 0 < E t) (hd : ∀ t ∈ Icc 0 1, 999/1000 ≤ D t)
    (T : ℝ) (ht : T ∈ Icc 0 1) (hm : 1/999 < primitive E T) : 0 < V T := by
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

theorem not_yet (D V : ℝ → ℝ) (B K T : ℝ) (r : Ray D V (env B K) 1)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht : T ∈ Icc 0 1)
    (hv : StrictMonoOn V (Icc 0 1)) (hm : primitive (env B K) T ≤ 1/999 - B) :
    V T < 0 := by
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

theorem impulse_before_end (B K δ : ℝ) (hb : 0 < B) (hk : 0 < K)
    (hs : K*c^2 ≤ B) (hδ : δ ∈ Icc 0 c) :
    primitive (env B K) (1-δ) = primitive (env B K) 1 - δ*K := by
  have he := env_cont B K hb hk
  have h : (1-(1-δ))^2 ≤ B/K := by
    rw [sub_sub_cancel,le_div_iff₀ hk,mul_comm]
    exact (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hδ.1 hδ.2 2) hk.le).trans hs
  have hi := integral_add_adjacent_intervals (μ := volume)
    (he.intervalIntegrable 0 (1-δ)) (he.intervalIntegrable (1-δ) 1)
  rw [env_late _ _ _ hb hk (sub_le_self 1 hδ.1) h, sub_sub_cancel] at hi
  exact eq_sub_of_add_eq hi

theorem window (B K a b : ℝ) (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B)
    (ha : a ∈ Icc 0 c) (hb' : b ∈ Icc 0 c) (hab : b ≤ a)
    (mass : primitive (env B K) 1 ≤ 1/2)
    (before : primitive (env B K) 1 - a*K ≤ 1/999 - B)
    (after : 1/999 < primitive (env B K) 1 - b*K) :
    Early B K 1 (env B K) ∧ ∃ D V, Ray D V (env B K) 1 ∧
      (∀ t ∈ Icc 0 1, 999/1000 ≤ D t) ∧ StrictMonoOn V (Icc 0 1) ∧
      V (1-a) < 0 ∧ 0 < V (1-b) ∧ ∃ t ∈ Ioo (1-a) (1-b), V t = 0 := by
  have he := env_cont B K hb hk
  have hp := fun t => env_pos B K t hb hk
  obtain ⟨D,V,r,hd⟩ := solve _ he hp mass
  have hv : StrictMonoOn V (Icc 0 1) := by
    apply strictMonoOn_of_hasDerivWithinAt_pos (convex_Icc 0 1) r.vc
      (f' := fun t => env B K t * D t)
    · rw [interior_Icc]
      exact fun t ht => (r.vd t ht).hasDerivWithinAt
    · rw [interior_Icc]
      exact fun t ht => mul_pos (hp t) (r.pos t (Ioo_subset_Icc_self ht))
  have hc : c ≤ 1 := by norm_num [c]
  have la : 0 ≤ 1-a := sub_nonneg.mpr (ha.2.trans hc)
  have ub := sub_le_self 1 hb'.1
  have va := not_yet _ _ _ _ (1-a) r hb hk hs ⟨la,sub_le_self _ ha.1⟩ hv
    ((impulse_before_end B K a hb hk hs ha).trans_le before)
  have vb := gain D V _ r he hp hd (1-b) ⟨sub_nonneg.mpr (hb'.2.trans hc),ub⟩
    (after.trans_eq (impulse_before_end B K b hb hk hs hb').symm)
  exact ⟨⟨fun t _ => (env_caps B K t hb hk).1,fun t _ _ => (env_caps B K t hb hk).2⟩,
    D,V,r,hd,hv,va,vb,intermediate_value_Ioo (sub_le_sub_left hab 1)
      (r.vc.mono (Icc_subset_Icc la ub)) (show 0 ∈ Ioo (V (1-a)) (V (1-b)) from ⟨va,vb⟩)⟩

theorem sharpness (β : ℝ) (hb : Calibration β) :
    let B := (25098408/10^5)*β
    let K := 4*L^2
    let a : ℝ := 17360/10^86
    let b : ℝ := 17356/10^86
    Early B K 1 (env B K) ∧ ∃ D V, Ray D V (env B K) 1 ∧
      (∀ t ∈ Icc 0 1, 999/1000 ≤ D t) ∧ StrictMonoOn V (Icc 0 1) ∧
      V (1-a) < 0 ∧ 0 < V (1-b) ∧ ∃ t ∈ Ioo (1-a) (1-b), V t = 0 := by
  intro B K a b
  obtain ⟨hl,lp,_,low,high⟩ := scale β hb
  have bl : 1/10^80 ≤ B := by unfold B; linarith only [hl]
  have bu : B ≤ 1/10^75 := by unfold B; linarith only [hb.2]
  have kl : 510172*10^65 ≤ K := by
    unfold K
    linarith only [pow_le_pow_left₀ (by norm_num) L_bounds.1 2]
  have ku : K ≤ 510173*10^65 := by
    unfold K
    linarith only [pow_le_pow_left₀ lp.le L_bounds.2 2]
  have bp : 0 < B := by linarith only [bl]
  have kp : 0 < K := by linarith only [kl]
  have bk : B ≤ K := by linarith only [bu,kl]
  have hs : K*c^2 ≤ B := by unfold c; linarith only [ku,bl]
  have pl : 500500504927863/10^18 < √(B*K) := by
    apply (Real.lt_sqrt (by norm_num)).mpr
    unfold B K
    linarith only [low]
  have pu : √(B*K) < 500500504928563/10^18 := by
    apply (Real.sqrt_lt (by positivity) (by norm_num)).mpr
    unfold B K
    linarith only [high]
  apply window _ _ _ _ bp kp hs (by norm_num [a,c]) (by norm_num [b,c]) (by norm_num [a,b])
  all_goals rw [primitive,env_exact _ _ bp kp,ite_eq_left bk]
  · linarith only [pu,bp]
  · unfold a
    linarith only [pu,kl]
  · unfold b
    linarith only [pl,ku,bu]

end Polar
