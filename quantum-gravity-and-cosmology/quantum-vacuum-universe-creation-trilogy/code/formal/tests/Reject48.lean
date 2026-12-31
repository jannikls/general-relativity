module
public import Wronskian

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

theorem reject48_wronskian (D V E f : ℝ → ℝ) (T t : ℝ)
    (r : Ray D V f T) (he : Continuous E) (ht : t ∈ Ioo 0 T) :
    HasDerivAt (W D V E) (Y E t * (f t * D t) + pad t * E t * D t) t := by
  unfold W
  convert ((Y_deriv E he t).fun_mul (r.vd t ht)).sub
    ((U_deriv E he t).fun_mul (r.dd t ht)) using 1
  ring

theorem reject49_prefix_deriv (f E : ℝ → ℝ) (T t : ℝ)
    (he : ContinuousOn (fun x => f x - E x) (Icc 0 T)) (ht : t ∈ Ioo 0 T) :
    HasDerivAt (A f E) (f t + E t) t := by
  apply integral_hasDerivAt_right
  · exact ContinuousOn.intervalIntegrable_of_Icc ht.1.le
      (he.mono (Icc_subset_Icc le_rfl ht.2.le))
  · exact ContinuousOn.stronglyMeasurableAtFilter isOpen_Ioo
      (he.mono Ioo_subset_Icc_self) _ ht
  · exact he.continuousAt (Icc_mem_nhds ht.1 ht.2)

theorem reject50_test_deriv (D V E f : ℝ → ℝ) (T t : ℝ)
    (r : Ray D V f T) (he : Continuous E)
    (hf : ContinuousOn (fun x => f x - E x) (Icc 0 T)) (ht : t ∈ Ioo 0 T) :
    HasDerivAt (test D V E f) ((Y E t - pad t) * E t * D t +
      (q + A f E t) * (U E t * D t + Y E t * V t)) t := by
  unfold test
  convert (wronskian _ _ _ _ _ _ r he ht).add
    (((prefix_deriv _ _ _ _ hf ht).const_sub q).fun_mul
     ((Y_deriv _ he t).fun_mul (r.dd t ht))) using 1
  ring

theorem reject51_signed_first (D V E f : ℝ → ℝ) (T : ℝ)
    (r : Ray D V f T) (he : Continuous E) (hp : ∀ t, 0 < E t)
    (hn : ∀ t ∈ Icc 0 1, U E t < 0) (hy : ∀ t ∈ Icc 0 1, Y E t ≤ pad t)
    (hT : T ∈ Icc 0 1) (hf : ContinuousOn (fun x => f x - E x) (Icc 0 T))
    (neg : ∀ t ∈ Ioo 0 T, V t ≤ 0) (hA : ∀ t ∈ Icc 0 T, A f E t ≥ q) :
    V T ≠ 0 := by
  intro hV
  have ca : ContinuousOn (A f E) (Icc 0 T) := by
    have hc : IntegrableOn (fun x => f x - E x) (uIcc 0 T) volume := by
      rw [uIcc_of_le hT.1]
      exact hf.integrableOn_Icc
    unfold A
    simpa only [uIcc_of_le hT.1] using continuousOn_primitive_interval hc
  have yc := (Y_cont _ he).continuousOn (s := Icc 0 T)
  have uc := (U_cont _ he).continuousOn (s := Icc 0 T)
  have bound := drop (test D V E f)
    (fun t => (Y E t - pad t) * E t * D t + (q - A f E t) * (U E t * D t + Y E t * V t))
    T hT.1
    (((yc.mul r.vc).sub (uc.mul r.dc)).add ((continuousOn_const.sub ca).mul (yc.mul r.dc)))
    (fun t ht => test_deriv _ _ _ _ _ _ r he hf ht)
    (by
      intro t ht
      have ht' := Ioo_subset_Icc_self ht
      have h1 : t ∈ Icc (0:ℝ) 1 := ⟨ht'.1,ht'.2.trans hT.2⟩
      have d := (r.pos t ht').le
      exact add_nonpos (mul_nonpos_of_nonpos_of_nonneg
        (mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (hy t h1)) (hp t).le) d)
        (mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr (hA t ht'))
          (add_nonpos (mul_nonpos_of_nonpos_of_nonneg (hn t h1).le d)
            (mul_nonpos_of_nonneg_of_nonpos (Y_pos E he hp t h1).le (neg t ht)))))
  have ht := right_mem_Icc.mpr hT.1
  have low : 0 < test D V E f T := by
    apply add_pos_of_pos_of_nonneg
    · rw [W, hV, mul_zero, zero_sub]
      exact neg_pos.mpr (mul_neg_of_neg_of_pos (hn T hT) (r.pos _ ht))
    · exact mul_nonneg (sub_nonneg.mpr (hA T ht))
        (mul_pos (Y_pos E he hp T hT) (r.pos _ ht)).le
  have start : test D V E f 0 = 0 := by
    norm_num [test,W,A,Y,U,q,j,prim_zero,r.d0,r.v0]
  exact low.not_ge (bound.trans_eq start)

theorem reject52_signed_no_turn (D V f : ℝ → ℝ) (T β : ℝ)
    (hb : Calibration β) (hT : T ≤ 1) (r : Ray D V f T)
    (hf : ContinuousOn (fun x => f x - env (100*β) (L^2) x) (Icc 0 T))
    (hA : ∀ t ∈ Icc 0 T, (∫ x in (0:ℝ)..t, f x - env (100*β) (L^2) x)
      ≤ 68417663937 / 10^14) : ∀ t ∈ Icc 0 T, V t < 0 := by
  intro t ht
  by_contra! h
  obtain ⟨u,hu,hu',p,neg⟩ := first_zero _ _ _ _ r t ht h
  have sub : Icc 0 u ⊆ Icc 0 T := Icc_subset_Icc le_rfl hu.2
  obtain ⟨b,bu,k,hs,hm⟩ := reference_bounds β hb
  exact signed_first _ _ _ _ u p (env_cont _ _ b k) (fun s => env_pos _ _ s b k)
    (fun s hh => U_negative _ _ s b k hs bu hm hh)
    (fun s hh => Y_upper _ _ s b k hs bu hh)
    ⟨hu.1,hu.2.trans hT⟩ (hf.mono sub) neg (fun s hh => hA s (sub hh)) hu'

theorem reject53_signed_no_turn (D V f : ℝ → ℝ) (T β : ℝ)
    (hb : Calibration β) (hT : T ≤ 1) (r : Ray D V f T)
    (hf : ContinuousOn (fun x => f x - env (100*β) (L^2) x) (Icc 0 T))
    (hA : ∀ t ∈ Icc 0 T, (∫ x in (0:ℝ)..t, f x - env (100*β) (L^2) x)
      ≤ 68417663936 / 10^14) : ∀ t ∈ Icc 0 T, V t > 0 := by
  intro t ht
  by_contra! h
  obtain ⟨u,hu,hu',p,neg⟩ := first_zero _ _ _ _ r t ht h
  have sub : Icc 0 u ⊆ Icc 0 T := Icc_subset_Icc le_rfl hu.2
  obtain ⟨b,bu,k,hs,hm⟩ := reference_bounds β hb
  exact signed_first _ _ _ _ u p (env_cont _ _ b k) (fun s => env_pos _ _ s b k)
    (fun s hh => U_negative _ _ s b k hs bu hm hh)
    (fun s hh => Y_upper _ _ s b k hs bu hh)
    ⟨hu.1,hu.2.trans hT⟩ (hf.mono sub) neg (fun s hh => hA s (sub hh)) hu'

theorem reject54_env_pos (B K t : ℝ) (hb : 0 < B) (hk : 0 < K) : 0 > env B K t := by
  exact div_pos hb (lt_of_lt_of_le (div_pos hb hk) (le_max_left _ _))

theorem reject55_scale (β : ℝ) (hb : Calibration β) :
    3/10^80 ≤ β ∧ 0 < L ∧ 4*L^2 ≤ 10^72 ∧
    4*(1956347947390/10^92)*(1129349560852*10^23)^2 ≤ 4*β*L^2 ∧
    4*β*L^2 ≤ 4*(1956347947392/10^92)*(1129349560853*10^23)^2 := by
  have ll : 0 < L := by linarith only [L_bounds.1]
  have bb : 0 < β := by linarith only [hb.1]
  have low := pow_le_pow_left₀ (by norm_num) L_bounds.1 2
  have high := pow_le_pow_left₀ ll.le L_bounds.2 2
  refine ⟨by linarith only [hb.1],ll,by linarith only [high],?_,?_⟩
  · exact mul_le_mul (mul_le_mul_of_nonneg_left hb.1 (by norm_num)) low
      (sq_nonneg _) (by positivity)
  · exact mul_le_mul (mul_le_mul_of_nonneg_left hb.2 (by norm_num)) high
      (sq_nonneg _) (by positivity)

end Polar
