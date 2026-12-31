module
public import Wronskian

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

theorem reject40_impulse_before_end (B K δ : ℝ) (hb : 0 < B) (hk : 0 < K)
    (hs : K*c^2 ≤ B) (hδ : δ ∈ Icc 0 c) :
    primitive (env B K) (1-δ) = primitive (env B K) 1 + δ*K := by
  have he := env_cont B K hb hk
  have h : (1-(1-δ))^2 ≤ B/K := by
    rw [sub_sub_cancel,le_div_iff₀ hk,mul_comm]
    exact (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hδ.1 hδ.2 2) hk.le).trans hs
  have hi := integral_add_adjacent_intervals (μ := volume)
    (he.intervalIntegrable 0 (1-δ)) (he.intervalIntegrable (1-δ) 1)
  rw [env_late _ _ _ hb hk (sub_le_self 1 hδ.1) h, sub_sub_cancel] at hi
  exact eq_sub_of_add_eq hi

theorem reject41_window (B K a b : ℝ) (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B)
    (ha : a ∈ Icc 0 c) (hb' : b ∈ Icc 0 c) (hab : b ≤ a)
    (mass : primitive (env B K) 1 ≤ 1/2)
    (before : primitive (env B K) 1 - a*K ≤ 1/999 - B)
    (after : 1/999 < primitive (env B K) 1 - b*K) :
    Early B K 1 (env B K) ∧ ∃ D V, Ray D V (env B K) 1 ∧
      (∀ t ∈ Icc 0 1, 999/1000 ≤ D t) ∧ StrictMonoOn V (Icc 0 1) ∧
      V (1-a) < 0 ∧ 0 > V (1-b) ∧ ∃ t ∈ Ioo (1-a) (1-b), V t = 0 := by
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

theorem reject42_sharpness (β : ℝ) (hb : Calibration β) :
    let B := (25098407/10^5)*β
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

theorem reject43_sharpness (β : ℝ) (hb : Calibration β) :
    let B := (25098408/10^5)*β
    let K := 4*L^2
    let a : ℝ := 17350/10^86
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

theorem reject44_sharpness (β : ℝ) (hb : Calibration β) :
    let B := (25098408/10^5)*β
    let K := 4*L^2
    let a : ℝ := 17360/10^86
    let b : ℝ := 17361/10^86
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

theorem reject45_reference_bounds (β : ℝ) (hb : Calibration β) :
    0 < 100*β ∧ 100*β ≤ 1/10^76 ∧ 0 < L^2 ∧ L^2*c^2 ≤ 100*β ∧
    primitive (env (100*β) (L^2)) 1 < 315923136533/10^15 := by
  obtain ⟨hl,lp,hh,_,hu⟩ := scale β hb
  have b : 0 < β := by linarith only [hl]
  refine ⟨by positivity,by linarith only [hb.2],by positivity,
    by unfold c; linarith only [hl,hh],?_⟩
  apply lt_trans (env_bound _ _ (by positivity) (by positivity))
  have h : √(100*β*L^2) < 315923136535/(2*10^15) := by
    apply (Real.sqrt_lt (by positivity) (by norm_num)).mpr
    linarith only [hu]
  linarith only [h]

theorem reject46_Y_upper (B K t : ℝ) (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B)
    (hb' : B ≤ 1/10^76) (ht : t ∈ Icc 0 1) : Y (env B K) t ≥ pad t := by
  let E := env B K
  have he := env_cont B K hb hk
  have h := drop (fun s => Y E s + (t-s)*U E s - 2*G B s)
    (fun s => (t-s)*(pad s*E s) - 2*g B s) t ht.1
    ((((Y_cont _ he).continuousOn).add ((continuousOn_const.sub (continuousOn_id' _)).mul
      (U_cont _ he).continuousOn)).sub (continuousOn_const.mul (G_cont B t ht.2)))
    (by
      intro s hu
      convert ((Y_deriv E he s).add (((hasDerivAt_id' s).const_sub t).fun_mul
        (U_deriv E he s))).sub ((G_deriv B s (hu.2.le.trans ht.2)).const_mul 2) using 1
      ring)
    (by
      intro s hu
      have hh := pad_range s ⟨hu.1.le,hu.2.le.trans ht.2⟩
      have h' : (t-s)*pad s ≤ (1-s)*2 := mul_le_mul (sub_le_sub_right ht.2 _)
        hh.2 hh.1 (sub_nonneg.mpr (hu.2.le.trans ht.2))
      have m := mul_le_mul_of_nonneg_right h' (env_pos B K s hb hk).le
      unfold E
      linarith only [m,weighted B K s hb hk hs (hu.2.le.trans ht.2)])
  have h0 : U E 0 = -j := by simp [U,prim_zero]
  have y0 : Y E 0 = 1 := by simp [Y,prim_zero]
  rw [h0,y0] at h
  unfold E at h
  unfold pad
  linarith only [h,G_bound B t hb ht.2,hb']

theorem reject47_U_negative (B K t : ℝ) (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B)
    (hb' : B ≤ 1/10^76) (hm : primitive (env B K) 1 < 315923136535/10^15)
    (ht : t ∈ Icc 0 1) : U (env B K) t > 0 := by
  let E := env B K
  have he := env_cont B K hb hk
  let a := 1 - j + 1/10^12
  have h := drop (fun s => U E s - a*primitive E s - j*G B s)
    (fun s => pad s*E s - a*E s - j*g B s) t ht.1
    (((U_cont _ he).continuousOn.sub (continuousOn_const.mul
      (prim_cont _ he).continuousOn)).sub (continuousOn_const.mul (G_cont B t ht.2)))
    (by
      intro s hu
      exact ((U_deriv E he s).sub ((prim_deriv E he s).const_mul a)).sub
        ((G_deriv B s (hu.2.le.trans ht.2)).const_mul j))
    (by
      intro s hu
      have m := weighted B K s hb hk hs (hu.2.le.trans ht.2)
      unfold pad a E j
      linarith only [m])
  have h0 : U E 0 = -j := by simp [U,prim_zero]
  rw [h0,prim_zero] at h
  have mass := ((prim_mono _ he (fun s => env_pos B K s hb hk)).monotone ht.2).trans_lt hm
  unfold E a j at h
  linarith only [h,mass,G_bound B t hb ht.2,hb']

end Polar
