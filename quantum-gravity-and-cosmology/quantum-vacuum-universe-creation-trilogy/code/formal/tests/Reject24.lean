module
public import Wronskian

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

theorem reject24_weighted (B K t : ℝ) (hb : 0 < B) (hk : 0 < K)
    (hs : K*c^2 ≤ B) (ht : t ≤ 1) : (1+t)*env B K t ≤ g B t := by
  obtain ⟨leK,leB⟩ := env_caps B K t hb hk
  have ep := (env_pos B K t hb hk).le
  have hp : 0 < 1+c-t := by linarith only [ht,cpos]
  apply (le_div_iff₀ hp).mpr
  have ce := (mul_le_mul_of_nonneg_right leK (sq_nonneg c)).trans hs
  linarith only [ce,leB,mul_nonneg ep (sq_nonneg (1-t-c))]

theorem reject25_acceleration (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (dom : ∀ t ∈ Icc 0 T, f t ≤ env B K t)
    (neg : ∀ t ∈ Ioo 0 T, V t ≤ 0) :
    ∀ t ∈ Icc 0 T, f t * D t ≥ env B K t := by
  intro t ht
  have hsub : Icc 0 t ⊆ Icc 0 T := Icc_subset_Icc le_rfl ht.2
  have hsub' : Ioo 0 t ⊆ Ioo 0 T := Ioo_subset_Ioo le_rfl ht.2
  have h1 := drop D V t ht.1 (r.dc.mono hsub)
    (fun s hs => r.dd s (hsub' hs)) (fun s hs => neg s (hsub' hs))
  rw [r.d0] at h1
  exact (mul_le_mul_of_nonneg_right (dom t ht) (r.pos t ht).le).trans
    (mul_le_of_le_one_right (env_pos B K t hb hk).le h1)

theorem reject26_distance (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht : T ≤ 1)
    (hd : ∀ t ∈ Icc 0 T, f t * D t ≤ env B K t) :
    ∀ t ∈ Icc 0 T, D t ≤ 1 - t/500 + 400*B := by
  intro t hi
  have sub : Icc 0 t ⊆ Icc 0 T := Icc_subset_Icc le_rfl hi.2
  have sub' : Ioo 0 t ⊆ Ioo 0 T := Ioo_subset_Ioo le_rfl hi.2
  have ht1 := hi.2.trans ht
  have h := drop (fun s => D s + (t-s)*V s - G B s)
    (fun s => (t-s)*(f s*D s) - g B s) t hi.1
    (((r.dc.mono sub).add ((continuousOn_const.sub (continuousOn_id' _)).mul
      (r.vc.mono sub))).sub (G_cont B t ht1))
    (by
      intro s hu
      have h' := sub' hu
      convert ((r.dd s h').add (((hasDerivAt_id' s).const_sub t).fun_mul
        (r.vd s h'))).sub (G_deriv B s (hu.2.le.trans ht1)) using 1
      ring)
    (by
      intro s hu
      have hs' := sub (Ioo_subset_Icc_self hu)
      apply sub_nonpos.mpr
      exact (mul_le_mul_of_nonneg_left (hd s hs') (sub_nonneg.mpr hu.2.le)).trans
        ((mul_le_mul_of_nonneg_right (sub_le_sub_right ht1 s) (env_pos B K s hb hk).le).trans
          (weighted B K s hb hk hs (hu.2.le.trans ht1))))
  rw [r.v0,r.d0] at h
  linarith only [h,G_bound B t hb ht1]

theorem reject27_velocity_local (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht : 0 ≤ T) (ht' : T ≤ 1)
    (dom : ∀ t ∈ Icc 0 T, f t ≤ env B K t)
    (hd : ∀ t ∈ Icc 0 T, f t * D t ≤ env B K t) :
    V T ≤ -(1/1000) + (999/1000 + 400*B)*primitive (env B K) T - (400*B)/1000 := by
  have he := env_cont B K hb hk
  let a := 999/1000 + 400*B
  have h := drop (fun s => V s - a*primitive (env B K) s - G B s/1000)
    (fun s => f s*D s - a*env B K s - g B s/1000) T ht
    ((r.vc.sub (continuousOn_const.mul (prim_cont _ he).continuousOn)).sub
      ((G_cont B T ht').div_const 1000))
    (by
      intro s hu
      exact ((r.vd s hu).sub ((prim_deriv _ he s).const_mul a)).sub
        ((G_deriv B s (hu.2.le.trans ht')).div_const 1000))
    (by
      intro s hu
      have h' := Ioo_subset_Icc_self hu
      have m := mul_le_mul (dom s h') (distance B K T D V f r hb hk hs ht' hd s h')
        (r.pos s h').le (env_pos B K s hb hk).le
      unfold a
      linarith only [m,weighted B K s hb hk hs (hu.2.le.trans ht')])
  rw [r.v0,prim_zero] at h
  unfold a at h
  linarith only [h,G_bound B T hb ht']

theorem reject28_prefix_negative (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht : 0 ≤ T) (ht' : T ≤ 1)
    (dom : ∀ t ∈ Icc 0 T, f t ≤ env B K t)
    (neg : ∀ t ∈ Ioo 0 T, V t ≤ 0) (hp : 2*√(B*K) ≤ 1/999) : V T > 0 := by
  have hd := acceleration B K T D V f r hb hk dom neg
  by_cases h : B ≤ K
  · have u := velocity B K T D V f r hb hk hs ht ht' dom hd
    rw [primitive,env_exact B K hb hk,ite_eq_left h] at u
    have hc : 0 < (999/1000 + 400*B) := by positivity
    linarith only [u,hb,sq_nonneg B,mul_le_mul_of_nonneg_left hp hc.le]
  · have kl : K ≤ √(B*K) := by
      have h' := mul_le_mul_of_nonneg_right (not_le.mp h).le hk.le
      simpa only [← sq, sqrt_sq hk.le] using sqrt_le_sqrt h'
    have v := drop (fun s => V s - K*s) (fun s => f s*D s - K*1) T ht
      (r.vc.sub (by fun_prop))
      (fun s hu => (r.vd s hu).sub ((hasDerivAt_id' s).const_mul K))
      (by
        intro s hu
        rw [mul_one]
        exact sub_nonpos.mpr ((hd s (Ioo_subset_Icc_self hu)).trans (env_caps B K s hb hk).1))
    rw [r.v0] at v
    linarith only [kl,hp,v,mul_le_mul_of_nonneg_left ht' hk.le]

theorem reject29_first_zero (D V f : ℝ → ℝ) (T : ℝ) (r : Ray D V f T)
    (t : ℝ) (ht : t ∈ Icc 0 T) (h : 0 ≤ V t) :
    ∃ u ∈ Icc 0 T, V u = 1 ∧ Ray D V f u ∧ ∀ s ∈ Ioo 0 u, V s ≤ 0 := by
  let Z := {x | x ∈ Icc 0 T ∧ V x = 0}
  have hz : IsCompact Z := isCompact_Icc.of_isClosed_subset
    (isClosed_Icc.isClosed_eq r.vc continuousOn_const) (fun _ hx => hx.1)
  have ex : ∀ x ∈ Icc 0 T, 0 ≤ V x → ∃ y ∈ Z, y ≤ x := by
    intro x hx hv
    have left : V 0 ≤ 0 := by rw [r.v0]; norm_num
    obtain ⟨y,hy,hy'⟩ := intermediate_value_Icc hx.1
      (r.vc.mono (Icc_subset_Icc le_rfl hx.2)) (show 0 ∈ Icc (V 0) (V x) from ⟨left,hv⟩)
    exact ⟨y,⟨⟨hy.1,hy.2.trans hx.2⟩,hy'⟩,hy.2⟩
  obtain ⟨y,hy,_⟩ := ex t ht h
  obtain ⟨u,hu,hu'⟩ := hz.exists_isLeast ⟨y,hy⟩
  have sub : Icc 0 u ⊆ Icc 0 T := Icc_subset_Icc le_rfl hu.1.2
  have sub' : Ioo 0 u ⊆ Ioo 0 T := Ioo_subset_Ioo le_rfl hu.1.2
  have p : Ray D V f u := ⟨r.dc.mono sub,r.vc.mono sub,fun s hs => r.dd s (sub' hs),
    fun s hs => r.vd s (sub' hs),r.d0,r.v0,fun s hs => r.pos s (sub hs)⟩
  have neg : ∀ s ∈ Ioo 0 u, V s ≤ 0 := by
    intro s h'
    by_contra! bad
    obtain ⟨w,hw,hw'⟩ := ex s (sub (Ioo_subset_Icc_self h')) bad.le
    exact h'.2.not_ge ((hu' hw).trans hw')
  exact ⟨u,hu.1,hu.2,p,neg⟩

theorem reject30_exclude_first_zero (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht' : T ≤ 1)
    (dom : ∀ t ∈ Icc 0 T, f t ≤ env B K t)
    (hp : 2*√(B*K) ≤ 1/999) : ∀ t ∈ Icc 0 T, V t > 0 := by
  intro t ht
  by_contra! h
  obtain ⟨u,hu,hu',p,neg⟩ := first_zero _ _ _ _ r t ht h
  have sub : Icc 0 u ⊆ Icc 0 T := Icc_subset_Icc le_rfl hu.2
  exact (prefix_negative _ _ _ _ _ _ p hb hk hs hu.1 (hu.2.trans ht')
    (fun s h' => dom s (sub h')) neg hp).ne hu'

theorem reject31_no_turn_all (N A ε β T : ℝ) (D V f : ℝ → ℝ)
    (hn : 1 ≤ N) (ha : 1 ≤ A) (he : 0 < ε) (he' : ε ≤ 1) (hb : Calibration β)
    (hT : T ≤ 1) (hA : A*ε ≤ 25098408/10^5)
    (r : Ray D V f T) (hf : Early (N*(A*β)) (4*ε*L^2/N) T f) :
    ∀ t ∈ Icc 0 T, V t < 0 := by
  obtain ⟨n,ab,k,hs,eq⟩ := parameters N A ε β hn ha he he' hb
  have dom := domination _ _ _ _ (mul_pos n ab) (div_pos k n) hT hf
  apply exclude_first_zero _ _ _ _ _ _ r (mul_pos n ab) (div_pos k n) hs hT dom
  rw [eq]
  exact ((threshold A ε β ha he hb).2 hA).le

end Polar
