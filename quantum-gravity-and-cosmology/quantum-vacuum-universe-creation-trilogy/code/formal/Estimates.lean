module
public import Polar

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

/- The logarithmic primitive G integrates a *smooth upper bound* on (1-t)E.
   Its shift c suffices uniformly over the entire calibrated parameter family. -/
def c : ℝ := 1/10^80
def G (B t : ℝ) : ℝ := -(2*B) * log (1+c-t)
def g (B t : ℝ) : ℝ := (2*B)/(1+c-t)

theorem cpos : 0 < c := by norm_num [c]

theorem G_cont (B T : ℝ) (ht : T ≤ 1) : ContinuousOn (G B) (Icc 0 T) := by
  refine continuousOn_const.mul (ContinuousOn.log (by fun_prop) ?_)
  intro x hx
  exact ne_of_gt (by linarith only [hx.2,ht,cpos] : 0 < 1+c-x)

theorem G_deriv (B t : ℝ) (ht : t ≤ 1) : HasDerivAt (G B) (g B t) t := by
  have hn : 0 < 1+c-t := by linarith only [ht,cpos]
  unfold G g
  convert ((((hasDerivAt_id' t).const_sub (1+c)).log hn.ne').const_mul (-(2*B))) using 1
  ring

theorem G_bound (B t : ℝ) (hb : 0 < B) (ht : t ≤ 1) : G B t - G B 0 ≤ 400*B := by
  have hx : 0 < 1+c-t := by linarith only [ht,cpos]
  have hc : 0 < 1+c := by linarith only [cpos]
  have hex : (27/10 : ℝ)^200 ≤ exp 200 := by
    have e := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 27/10)
      (by linarith only [exp_one_gt_d9] : (27/10:ℝ) ≤ exp 1) 200
    simpa using e.trans_eq (exp_natCast_mul 200 1).symm
  have h : log (1+c) - log (1+c-t) ≤ 200 := by
    rw [← log_div hc.ne' hx.ne', log_le_iff_le_exp (div_pos hc hx)]
    apply le_trans _ hex
    exact (div_le_div_of_nonneg_left hc.le cpos (by linarith : c ≤ 1+c-t)).trans
      (by norm_num [c])
  unfold G
  rw [sub_zero]
  linarith only [mul_le_mul_of_nonneg_right h hb.le]

theorem weighted (B K t : ℝ) (hb : 0 < B) (hk : 0 < K)
    (hs : K*c^2 ≤ B) (ht : t ≤ 1) : (1-t)*env B K t ≤ g B t := by
  obtain ⟨leK,leB⟩ := env_caps B K t hb hk
  have ep := (env_pos B K t hb hk).le
  have hp : 0 < 1+c-t := by linarith only [ht,cpos]
  apply (le_div_iff₀ hp).mpr
  have ce := (mul_le_mul_of_nonneg_right leK (sq_nonneg c)).trans hs
  linarith only [ce,leB,mul_nonneg ep (sq_nonneg (1-t-c))]

def primitive (E : ℝ → ℝ) (t : ℝ) : ℝ := ∫ x in (0 : ℝ)..t, E x

theorem prim_cont (E : ℝ → ℝ) (he : Continuous E) : Continuous (primitive E) := by
  exact continuous_primitive he.intervalIntegrable _

theorem prim_deriv (E : ℝ → ℝ) (he : Continuous E) (t : ℝ) :
    HasDerivAt (primitive E) (E t) t := by
  exact integral_hasDerivAt_right (he.intervalIntegrable _ _) he.aestronglyMeasurable.stronglyMeasurableAtFilter
    he.continuousAt

theorem prim_zero (E : ℝ → ℝ) : primitive E 0 = 0 := by
  simp [primitive]

theorem prim_mono (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t) :
    StrictMono (primitive E) := by
  apply strictMono_of_deriv_pos
  intro t
  rw [(prim_deriv _ he t).deriv]
  exact hp t

theorem drop (F dF : ℝ → ℝ) (T : ℝ) (ht : 0 ≤ T) (hc : ContinuousOn F (Icc 0 T))
    (hd : ∀ t ∈ Ioo 0 T, HasDerivAt F (dF t) t)
    (hl : ∀ t ∈ Ioo 0 T, dF t ≤ 0) : F T ≤ F 0 := by
  have m : AntitoneOn F (Icc 0 T) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc 0 T) hc (f' := dF)
    · rw [interior_Icc]
      exact fun t h => (hd t h).hasDerivWithinAt
    · rwa [interior_Icc]
  exact m (left_mem_Icc.mpr ht) (right_mem_Icc.mpr ht) ht

/- Positive distance is required only on the prefix under consideration.
   There is no prescribed speed sign or smoothness of f here. -/
structure Ray (D V f : ℝ → ℝ) (T : ℝ) : Prop where
  dc : ContinuousOn D (Icc 0 T)
  vc : ContinuousOn V (Icc 0 T)
  dd : ∀ t ∈ Ioo 0 T, HasDerivAt D (V t) t
  vd : ∀ t ∈ Ioo 0 T, HasDerivAt V (f t * D t) t
  d0 : D 0 = 1
  v0 : V 0 = -(1/1000)
  pos : ∀ t ∈ Icc 0 T, 0 < D t

theorem acceleration (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (dom : ∀ t ∈ Icc 0 T, f t ≤ env B K t)
    (neg : ∀ t ∈ Ioo 0 T, V t ≤ 0) :
    ∀ t ∈ Icc 0 T, f t * D t ≤ env B K t := by
  intro t ht
  have hsub : Icc 0 t ⊆ Icc 0 T := Icc_subset_Icc le_rfl ht.2
  have hsub' : Ioo 0 t ⊆ Ioo 0 T := Ioo_subset_Ioo le_rfl ht.2
  have h1 := drop D V t ht.1 (r.dc.mono hsub)
    (fun s hs => r.dd s (hsub' hs)) (fun s hs => neg s (hsub' hs))
  rw [r.d0] at h1
  exact (mul_le_mul_of_nonneg_right (dom t ht) (r.pos t ht).le).trans
    (mul_le_of_le_one_right (env_pos B K t hb hk).le h1)

theorem distance (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht : T ≤ 1)
    (hd : ∀ t ∈ Icc 0 T, f t * D t ≤ env B K t) :
    ∀ t ∈ Icc 0 T, D t ≤ 1 - t/1000 + 400*B := by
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

theorem velocity_local (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht : 0 ≤ T) (ht' : T ≤ 1)
    (dom : ∀ t ∈ Icc 0 T, f t ≤ env B K t)
    (hd : ∀ t ∈ Icc 0 T, f t * D t ≤ env B K t) :
    V T ≤ -(1/1000) + (999/1000 + 400*B)*primitive (env B K) T + (400*B)/1000 := by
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

theorem velocity (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht : 0 ≤ T) (ht' : T ≤ 1)
    (dom : ∀ t ∈ Icc 0 T, f t ≤ env B K t)
    (hd : ∀ t ∈ Icc 0 T, f t * D t ≤ env B K t) :
    V T ≤ -(1/1000) + (999/1000 + 400*B)*primitive (env B K) 1 + (400*B)/1000 := by
  have v := velocity_local B K T D V f r hb hk hs ht ht' dom hd
  have h1 := mul_le_mul_of_nonneg_left ((prim_mono _ (env_cont B K hb hk)
    (fun s => env_pos B K s hb hk)).monotone ht')
    (by positivity : 0 ≤ 999/1000 + 400*B)
  linarith only [v,h1]

theorem prefix_negative (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht : 0 ≤ T) (ht' : T ≤ 1)
    (dom : ∀ t ∈ Icc 0 T, f t ≤ env B K t)
    (neg : ∀ t ∈ Ioo 0 T, V t ≤ 0) (hp : 2*√(B*K) ≤ 1/999) : V T < 0 := by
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

theorem first_zero (D V f : ℝ → ℝ) (T : ℝ) (r : Ray D V f T)
    (t : ℝ) (ht : t ∈ Icc 0 T) (h : 0 ≤ V t) :
    ∃ u ∈ Icc 0 T, V u = 0 ∧ Ray D V f u ∧ ∀ s ∈ Ioo 0 u, V s ≤ 0 := by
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

theorem exclude_first_zero (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht' : T ≤ 1)
    (dom : ∀ t ∈ Icc 0 T, f t ≤ env B K t)
    (hp : 2*√(B*K) ≤ 1/999) : ∀ t ∈ Icc 0 T, V t < 0 := by
  intro t ht
  by_contra! h
  obtain ⟨u,hu,hu',p,neg⟩ := first_zero _ _ _ _ r t ht h
  have sub : Icc 0 u ⊆ Icc 0 T := Icc_subset_Icc le_rfl hu.2
  exact (prefix_negative _ _ _ _ _ _ p hb hk hs hu.1 (hu.2.trans ht')
    (fun s h' => dom s (sub h')) neg hp).ne hu'

theorem no_turn_all (N A ε β T : ℝ) (D V f : ℝ → ℝ)
    (hn : 1 ≤ N) (ha : 1 ≤ A) (he : 0 < ε) (he' : ε ≤ 1) (hb : Calibration β)
    (hT : T ≤ 1) (hA : A*ε ≤ 25098407/10^5)
    (r : Ray D V f T) (hf : Early (N*(A*β)) (4*ε*L^2/N) T f) :
    ∀ t ∈ Icc 0 T, V t < 0 := by
  obtain ⟨n,ab,k,hs,eq⟩ := parameters N A ε β hn ha he he' hb
  have dom := domination _ _ _ _ (mul_pos n ab) (div_pos k n) hT hf
  apply exclude_first_zero _ _ _ _ _ _ r (mul_pos n ab) (div_pos k n) hs hT dom
  rw [eq]
  exact ((threshold A ε β ha he hb).2 hA).le

end Polar
