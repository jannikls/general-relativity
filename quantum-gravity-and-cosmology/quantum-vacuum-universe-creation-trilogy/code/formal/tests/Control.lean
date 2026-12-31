module
public import Wronskian

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

theorem reject00_env_min (B K t : ℝ) (hb : 0 < B) (hk : 0 < K) (ht : t < 1) :
    env B K t = min K (B / (1-t)^2) := by
  have ht' : 0 < (1-t)^2 := sq_pos_of_pos (sub_pos.mpr ht)
  unfold env
  rcases le_total (B/K) ((1-t)^2) with h | h
  · rw [max_eq_right h, min_eq_right]
    rw [div_le_iff₀ ht', mul_comm K]
    exact (div_le_iff₀ hk).mp h
  · rw [max_eq_left h, min_eq_left]
    · field_simp
    · rw [le_div_iff₀ ht', mul_comm K]
      exact (le_div_iff₀ hk).mp h

theorem reject01_env_late (B K a : ℝ) (hb : 0 < B) (hk : 0 < K)
    (ha : a ≤ 1) (hs : (1-a)^2 ≤ B/K) :
    (∫ t in a..1, env B K t) = (1-a)*K := by
  have e : EqOn (env B K) (fun _ => K) (uIcc a 1) := by
    rw [uIcc_of_le ha]
    intro t ht
    have hh : (1-t)^2 ≤ B/K := le_trans
      (pow_le_pow_left₀ (sub_nonneg.mpr ht.2) (sub_le_sub_left ht.1 1) 2) hs
    rw [env, max_eq_left hh]
    field_simp
  rw [integral_congr e, intervalIntegral.integral_const, smul_eq_mul]

theorem reject02_env_early (B K a : ℝ) (hb : 0 < B) (hk : 0 < K) (ha : 0 ≤ a)
    (ht : a < 1) (hs : B/K ≤ (1-a)^2) :
    (∫ t in (0 : ℝ)..a, env B K t) = B / (1-a) - B := by
  have hh : ∀ t ∈ Icc 0 a, 0 < 1-t :=
    fun t h => sub_pos.mpr (lt_of_le_of_lt h.2 ht)
  have hc : ContinuousOn (fun x => B / (1-x)) (Icc 0 a) :=
    continuousOn_const.div (by fun_prop) (fun t h => (hh t h).ne')
  have hd : ∀ t ∈ Ioo 0 a, HasDerivAt (fun x => B / (1-x)) (env B K t) t := by
    intro t ht'
    have h := Ioo_subset_Icc_self ht'
    have hh' : B/K ≤ (1-t)^2 := hs.trans
      (pow_le_pow_left₀ (sub_nonneg.mpr ht.le) (sub_le_sub_left h.2 1) 2)
    rw [env, max_eq_right hh']
    convert (hasDerivAt_const t B).fun_div ((hasDerivAt_id' t).const_sub 1) (hh t h).ne' using 1
    ring
  simpa only [sub_zero, div_one] using integral_eq_sub_of_hasDerivAt_of_le ha hc hd
    ((env_cont B K hb hk).intervalIntegrable 0 a)

theorem reject03_env_exact (B K : ℝ) (hb : 0 < B) (hk : 0 < K) :
    (∫ t in (0 : ℝ)..1, env B K t) =
       if B ≤ K then 2 * √(B*K) - B else K := by
  split_ifs with h
  · let r := √(B/K)
    have hr : 0 < r := by unfold r; positivity
    have hs : r^2 = B/K := sq_sqrt (div_pos hb hk).le
    have h1 : r ≤ 1 := by
      have h' : B/K ≤ 1 := (div_le_one hk).mpr h
      nlinarith
    have hm : 0 ≤ 1-r := sub_nonneg.mpr h1
    have hn : 1-r < 1 := by linarith
    have hd : (1-(1-r))^2 = B/K := by rw [sub_sub_cancel, hs]
    have hi := env_cont B K hb hk
    rw [← integral_add_adjacent_intervals (hi.intervalIntegrable 0 (1-r))
      (hi.intervalIntegrable (1-r) 1),
      env_early B K _ hb hk hm hn hd.ge, env_late B K _ hb hk hn.le hd.le, sub_sub_cancel]
    have b : B = r^2*K := ((eq_div_iff hk.ne').mp hs).symm
    have e : √(B*K) = r*K := by
      rw [b, mul_assoc, ← sq, ← mul_pow, sqrt_sq (by positivity)]
    rw [e, b]
    field_simp
    ring
  · have hs : (1-(0:ℝ))^2 ≤ B/K := by
      simp only [sub_zero, one_pow, one_le_div hk]
      exact (not_le.mp h).le
    simpa using env_late B K 0 hb hk zero_le_one hs

theorem reject04_env_exact (B K : ℝ) (hb : 0 < B) (hk : 0 < K) :
    (∫ t in (0 : ℝ)..1, env B K t) =
       if B ≤ K then 2 * √(B*K) - B else K := by
  split_ifs with h
  · let r := √(B/K)
    have hr : 0 < r := by unfold r; positivity
    have hs : r^2 = B/K := sq_sqrt (div_pos hb hk).le
    have h1 : r ≤ 1 := by
      have h' : B/K ≤ 1 := (div_le_one hk).mpr h
      nlinarith
    have hm : 0 ≤ 1-r := sub_nonneg.mpr h1
    have hn : 1-r < 1 := by linarith
    have hd : (1-(1-r))^2 = B/K := by rw [sub_sub_cancel, hs]
    have hi := env_cont B K hb hk
    rw [← integral_add_adjacent_intervals (hi.intervalIntegrable 0 (1-r))
      (hi.intervalIntegrable (1-r) 1),
      env_early B K _ hb hk hm hn hd.ge, env_late B K _ hb hk hn.le hd.le, sub_sub_cancel]
    have b : B = r^2*K := ((eq_div_iff hk.ne').mp hs).symm
    have e : √(B*K) = r*K := by
      rw [b, mul_assoc, ← sq, ← mul_pow, sqrt_sq (by positivity)]
    rw [e, b]
    field_simp
    ring
  · have hs : (1-(0:ℝ))^2 ≤ B/K := by
      simp only [sub_zero, one_pow, one_le_div hk]
      exact (not_le.mp h).le
    simpa using env_late B K 0 hb hk zero_le_one hs

theorem reject05_env_bound (B K : ℝ) (hb : 0 < B) (hk : 0 < K) :
    (∫ t in (0 : ℝ)..1, env B K t) < 2 * √(B*K) := by
  rw [env_exact _ _ hb hk]
  split_ifs with h
  · linarith
  · have h' := mul_lt_mul_of_pos_right (not_le.mp h) hk
    have hs := sq_sqrt (mul_pos hb hk).le
    nlinarith [sqrt_nonneg (B*K)]

theorem reject06_species (N b k : ℝ) (hn : 0 < N) (hb : 0 < b) (hk : 0 < k) :
    (∫ t in (0 : ℝ)..1, env (N*b) (k/N) t) < 2 * √(b*k) := by
  have e : N*b * (k/N) = b*k := by field_simp
  simpa only [e] using env_bound (N*b) (k/N) (by positivity) (by positivity)

theorem reject07_species (N b k : ℝ) (hn : 0 < N) (hb : 0 < b) (hk : 0 < k) :
    (∫ t in (0 : ℝ)..1, env (N*b) (k/N) t) < 2 * √(b*k) := by
  have e : N*b * (k/N) = b*k := by field_simp
  simpa only [e] using env_bound (N*b) (k/N) (by positivity) (by positivity)

theorem reject08_prefix_bound (N b k T : ℝ) (g : ℝ → ℝ)
    (hn : 0 < N) (hb : 0 < b) (hk : 0 < k) (ht : 0 ≤ T) (ht' : T ≤ 1)
    (hg : IntervalIntegrable g volume 0 T)
    (hu : ∀ t ∈ Icc 0 T, g t ≤ env (N*b) (k/N) t) :
    (∫ t in (0 : ℝ)..T, g t) < 2 * √(b*k) := by
  have hc := env_cont (N*b) (k/N) (by positivity) (by positivity)
  have he := integral_mono_on ht hg (hc.intervalIntegrable 0 T) hu
  have hi := intervalIntegral.integral_nonneg (μ := volume) ht'
    (fun t _ => (env_pos (N*b) (k/N) t (by positivity) (by positivity)).le)
  have eq := integral_add_adjacent_intervals (μ := volume)
    (hc.intervalIntegrable 0 T) (hc.intervalIntegrable T 1)
  exact lt_of_le_of_lt (he.trans (le_add_of_nonneg_right hi))
    (eq.trans_lt (species N b k hn hb hk))

theorem reject09_derivative_root (F : ℝ → ℝ) (a b : ℝ) (hab : a ≤ b)
    (hc : ContinuousOn F (Icc a b))
    (hd : ∀ t ∈ Ioo a b, deriv F t < 0)
    (hl : 0 < F a) (hr : F b < 0) :
    StrictAntiOn F (Icc a b) ∧ (∃! x, x ∈ Icc a b ∧ F x = 0) ∧
    ∃ x ∈ Ioo a b, F x = 0 ∧
      (∀ y ∈ Ico a x, 0 < F y) ∧ (∀ y ∈ Ioc x b, F y < 0) := by
  have ha := strictAntiOn_of_deriv_neg (convex_Icc a b) hc (by rwa [interior_Icc])
  obtain ⟨x,hx,h0⟩ := intermediate_value_Ioo' hab hc (show 0 ∈ Ioo (F b) (F a) from ⟨hr, hl⟩)
  have hi := Ioo_subset_Icc_self hx
  refine ⟨ha, ⟨x, ⟨hi,h0⟩, fun y hy => ha.injOn hy.1 hi (hy.2.trans h0.symm)⟩, x,hx,h0,?_,?_⟩
  · intro y hy
    exact h0.symm.trans_lt (ha ⟨hy.1,hy.2.le.trans hi.2⟩ hi hy.2)
  · intro y hy
    exact (ha hi ⟨hi.1.trans hy.1.le, hy.2⟩ hy.1).trans_eq h0

theorem reject10_derivative_root (F : ℝ → ℝ) (a b : ℝ) (hab : a ≤ b)
    (hc : ContinuousOn F (Icc a b))
    (hd : ∀ t ∈ Ioo a b, deriv F t < 0)
    (hl : 0 < F a) (hr : F b < 0) :
    StrictAntiOn F (Icc a b) ∧ (∃! x, x ∈ Icc a b ∧ F x = 0) ∧
    ∃ x ∈ Ioo a b, F x = 0 ∧
      (∀ y ∈ Ico a x, 0 < F y) ∧ (∀ y ∈ Ioc x b, F y < 0) := by
  have ha := strictAntiOn_of_deriv_neg (convex_Icc a b) hc (by rwa [interior_Icc])
  obtain ⟨x,hx,h0⟩ := intermediate_value_Ioo' hab hc (show 0 ∈ Ioo (F b) (F a) from ⟨hr, hl⟩)
  have hi := Ioo_subset_Icc_self hx
  refine ⟨ha, ⟨x, ⟨hi,h0⟩, fun y hy => ha.injOn hy.1 hi (hy.2.trans h0.symm)⟩, x,hx,h0,?_,?_⟩
  · intro y hy
    exact h0.symm.trans_lt (ha ⟨hy.1,hy.2.le.trans hi.2⟩ hi hy.2)
  · intro y hy
    exact (ha hi ⟨hi.1.trans hy.1.le, hy.2⟩ hy.1).trans_eq h0

theorem reject11_derivative_root (F : ℝ → ℝ) (a b : ℝ) (hab : a ≤ b)
    (hc : ContinuousOn F (Icc a b))
    (hd : ∀ t ∈ Ioo a b, deriv F t < 0)
    (hl : 0 < F a) (hr : F b < 0) :
    StrictAntiOn F (Icc a b) ∧ (∃! x, x ∈ Icc a b ∧ F x = 0) ∧
    ∃ x ∈ Ioo a b, F x = 0 ∧
      (∀ y ∈ Ico a x, 0 < F y) ∧ (∀ y ∈ Ioc x b, F y < 0) := by
  have ha := strictAntiOn_of_deriv_neg (convex_Icc a b) hc (by rwa [interior_Icc])
  obtain ⟨x,hx,h0⟩ := intermediate_value_Ioo' hab hc (show 0 ∈ Ioo (F b) (F a) from ⟨hr, hl⟩)
  have hi := Ioo_subset_Icc_self hx
  refine ⟨ha, ⟨x, ⟨hi,h0⟩, fun y hy => ha.injOn hy.1 hi (hy.2.trans h0.symm)⟩, x,hx,h0,?_,?_⟩
  · intro y hy
    exact h0.symm.trans_lt (ha ⟨hy.1,hy.2.le.trans hi.2⟩ hi hy.2)
  · intro y hy
    exact (ha hi ⟨hi.1.trans hy.1.le, hy.2⟩ hy.1).trans_eq h0

theorem reject12_spin_uniqueness (F : ℝ → ℝ)
    (hc : ContinuousOn F (Icc (8619698595246/10^13) (86196985952495/10^14)))
    (hd : ∀ t ∈ Ioo (8619698595246/10^13) (86196985952495/10^14), deriv F t < 0)
    (hl : 0 < F (8619698595246/10^13)) (hr : F (86196985952495/10^14) < 0) :
    ∃! x, x ∈ Icc (8619698595246/10^13) (86196985952495/10^14) ∧ F x = 0 := by
  exact (derivative_root F _ _ (by norm_num) hc hd hl hr).2.1

theorem reject13_domination (B K T : ℝ) (f : ℝ → ℝ)
    (hb : 0 < B) (hk : 0 < K) (ht : T ≤ 1) (he : Early B K T f) :
    ∀ t ∈ Icc 0 T, f t ≤ env B K t := by
  intro t hi
  have hbk := div_pos hb hk
  unfold env
  apply (le_div_iff₀ (lt_of_lt_of_le hbk (le_max_left _ _))).mpr
  rcases le_total ((1-t)^2) (B/K) with h | h
  · rw [max_eq_left h]
    exact (mul_le_mul_of_nonneg_right (he.1 t hi) hbk.le).trans_eq (by field_simp)
  · rw [max_eq_right h]
    have h' := sqrt_le_sqrt h
    rw [sqrt_sq (sub_nonneg.mpr (hi.2.trans ht))] at h'
    exact he.2 t hi (by linarith)

theorem reject14_env_caps (B K t : ℝ) (hb : 0 < B) (hk : 0 < K) :
    env B K t ≤ K ∧ env B K t * (1-t)^2 ≤ B := by
  have hm := lt_of_lt_of_le (div_pos hb hk) (le_max_left (B/K) ((1-t)^2))
  refine ⟨(div_le_iff₀ hm).mpr ?_, ?_⟩
  · exact (show B = K * (B/K) by field_simp).trans_le
      (mul_le_mul_of_nonneg_left (le_max_left _ _) hk.le)
  · exact (mul_le_mul_of_nonneg_left (le_max_right _ _) (env_pos B K t hb hk).le).trans_eq
      (div_mul_cancel₀ _ hm.ne')

theorem reject15_L_bounds : 1129349560852 * 10^23 ≤ L ∧ L ≤ 1129349560853 * 10^23 := by
  have hl : (435889894354:ℝ)/10^12 < √(19/100 : ℝ) :=
    (Real.lt_sqrt (by norm_num)).mpr (by norm_num)
  have hu : √(19/100 : ℝ) < (4358898943541:ℝ)/10^13 :=
    (Real.sqrt_lt (by norm_num) (by norm_num)).mpr (by norm_num)
  unfold L
  constructor <;> linarith only [hl,hu]

theorem reject16_calibrated (F : ℝ)
    (hF : F ∈ Icc (-(195634794739129/10^18)) (-(195634794739046/10^18))) :
    Calibration (-F / (10^38)^2) := by
  constructor <;> linarith only [hF.1,hF.2]

theorem reject17_parameters (N A ε β : ℝ) (hn : 1 ≤ N) (ha : 1 ≤ A)
    (he : 0 < ε) (he' : ε ≤ 1) (hb : Calibration β) :
    0 < N ∧ 0 < A*β ∧ 0 < 4*ε*L^2 ∧
    (4*ε*L^2/N)*(1/10^80)^2 ≤ N*(A*β) ∧
    N*(A*β)*(4*ε*L^2/N) = A*ε*(4*β*L^2) := by
  obtain ⟨hl,lp,hh,_⟩ := scale β hb
  have n : 0 < N := by linarith
  have a : 0 < A := by linarith
  have b : 0 < β := by linarith
  have hK : 4*ε*L^2/N ≤ 10^72 := by
    apply (div_le_iff₀ n).mpr
    linarith only [hh,hn,mul_le_mul_of_nonneg_right he' (sq_nonneg L)]
  have hB := mul_le_mul_of_nonneg_right hn (mul_pos a b).le
  have hB' := mul_le_mul_of_nonneg_right ha b.le
  refine ⟨n,by positivity,by positivity,?_,by field_simp⟩
  linarith only [hB,hB',hl,hK]

theorem reject18_threshold (A ε β : ℝ) (ha : 1 ≤ A) (he : 0 < ε) (hb : Calibration β) :
    (A*ε ≤ 1172502/10^4 → 2 * √(A*ε*(4*β*L^2)) < 68417663936/10^14) ∧
    (A*ε ≤ 25098407/10^5 → 2 * √(A*ε*(4*β*L^2)) < 1/999) := by
  obtain ⟨hl,lp,_,_,hu⟩ := scale β hb
  have a : 0 < A := by linarith
  have b : 0 < β := by linarith
  constructor
  · intro h
    have le := mul_le_mul h hu (by positivity) (by norm_num)
    have h' : √(A*ε*(4*β*L^2)) < 68417663936/(2*10^14) := by
      apply (Real.sqrt_lt (by positivity) (by norm_num)).mpr
      exact le.trans_lt (by norm_num)
    linarith only [h']
  · intro h
    have le := mul_le_mul h hu (by positivity) (by norm_num)
    have h' : √(A*ε*(4*β*L^2)) < 1/1998 := by
      apply (Real.sqrt_lt (by positivity) (by norm_num)).mpr
      exact le.trans_lt (by norm_num)
    linarith only [h']

theorem reject19_threshold (A ε β : ℝ) (ha : 1 ≤ A) (he : 0 < ε) (hb : Calibration β) :
    (A*ε ≤ 1172502/10^4 → 2 * √(A*ε*(4*β*L^2)) < 68417663936/10^14) ∧
    (A*ε ≤ 25098407/10^5 → 2 * √(A*ε*(4*β*L^2)) < 1/999) := by
  obtain ⟨hl,lp,_,_,hu⟩ := scale β hb
  have a : 0 < A := by linarith
  have b : 0 < β := by linarith
  constructor
  · intro h
    have le := mul_le_mul h hu (by positivity) (by norm_num)
    have h' : √(A*ε*(4*β*L^2)) < 68417663936/(2*10^14) := by
      apply (Real.sqrt_lt (by positivity) (by norm_num)).mpr
      exact le.trans_lt (by norm_num)
    linarith only [h']
  · intro h
    have le := mul_le_mul h hu (by positivity) (by norm_num)
    have h' : √(A*ε*(4*β*L^2)) < 1/1998 := by
      apply (Real.sqrt_lt (by positivity) (by norm_num)).mpr
      exact le.trans_lt (by norm_num)
    linarith only [h']

theorem reject20_signed_all (N A ε β T : ℝ) (f E : ℝ → ℝ)
    (hn : 1 ≤ N) (ha : 1 ≤ A) (he : 0 < ε) (he' : ε ≤ 1) (hb : Calibration β)
    (hT : T ≤ 1) (hA : A*ε ≤ 1172502/10^4)
    (hc : ContinuousOn (fun t => f t - E t) (Icc 0 T))
    (hE : ∀ t ∈ Icc 0 T, 0 ≤ E t)
    (hf : Early (N*(A*β)) (4*ε*L^2/N) T f) :
    ∀ t ∈ Icc 0 T, (∫ x in (0 : ℝ)..t, f x - E x) < 68417663936 / 10^14 := by
  obtain ⟨n,ab,k,_,_⟩ := parameters N A ε β hn ha he he' hb
  have dom := domination _ _ _ _ (mul_pos n ab) (div_pos k n) hT hf
  have hs := (threshold A ε β ha he hb).1 hA
  rw [show A*ε*(4*β*L^2) = A*β*(4*ε*L^2) by ring] at hs
  intro t ht
  have hsub : Icc 0 t ⊆ Icc 0 T := Icc_subset_Icc le_rfl ht.2
  have hi := ContinuousOn.intervalIntegrable_of_Icc (μ := volume) ht.1 (hc.mono hsub)
  exact lt_trans (prefix_bound N (A*β) _ t _ n ab k ht.1 (ht.2.trans hT) hi
    (fun x hx => (sub_le_self _ (hE x (hsub hx))).trans (dom x (hsub hx)))) hs

theorem reject21_signed_all (N A ε β T : ℝ) (f E : ℝ → ℝ)
    (hn : 1 ≤ N) (ha : 1 ≤ A) (he : 0 < ε) (he' : ε ≤ 1) (hb : Calibration β)
    (hT : T ≤ 1) (hA : A*ε ≤ 1172502/10^4)
    (hc : ContinuousOn (fun t => f t - E t) (Icc 0 T))
    (hE : ∀ t ∈ Icc 0 T, 0 ≤ E t)
    (hf : Early (N*(A*β)) (4*ε*L^2/N) T f) :
    ∀ t ∈ Icc 0 T, (∫ x in (0 : ℝ)..t, f x - E x) < 68417663936 / 10^14 := by
  obtain ⟨n,ab,k,_,_⟩ := parameters N A ε β hn ha he he' hb
  have dom := domination _ _ _ _ (mul_pos n ab) (div_pos k n) hT hf
  have hs := (threshold A ε β ha he hb).1 hA
  rw [show A*ε*(4*β*L^2) = A*β*(4*ε*L^2) by ring] at hs
  intro t ht
  have hsub : Icc 0 t ⊆ Icc 0 T := Icc_subset_Icc le_rfl ht.2
  have hi := ContinuousOn.intervalIntegrable_of_Icc (μ := volume) ht.1 (hc.mono hsub)
  exact lt_trans (prefix_bound N (A*β) _ t _ n ab k ht.1 (ht.2.trans hT) hi
    (fun x hx => (sub_le_self _ (hE x (hsub hx))).trans (dom x (hsub hx)))) hs

theorem reject22_G_deriv (B t : ℝ) (ht : t ≤ 1) : HasDerivAt (G B) (g B t) t := by
  have hn : 0 < 1+c-t := by linarith only [ht,cpos]
  unfold G g
  convert ((((hasDerivAt_id' t).const_sub (1+c)).log hn.ne').const_mul (-(2*B))) using 1
  ring

theorem reject23_G_bound (B t : ℝ) (hb : 0 < B) (ht : t ≤ 1) : G B t - G B 0 ≤ 400*B := by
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

theorem reject24_weighted (B K t : ℝ) (hb : 0 < B) (hk : 0 < K)
    (hs : K*c^2 ≤ B) (ht : t ≤ 1) : (1-t)*env B K t ≤ g B t := by
  obtain ⟨leK,leB⟩ := env_caps B K t hb hk
  have ep := (env_pos B K t hb hk).le
  have hp : 0 < 1+c-t := by linarith only [ht,cpos]
  apply (le_div_iff₀ hp).mpr
  have ce := (mul_le_mul_of_nonneg_right leK (sq_nonneg c)).trans hs
  linarith only [ce,leB,mul_nonneg ep (sq_nonneg (1-t-c))]

theorem reject25_acceleration (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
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

theorem reject26_distance (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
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

theorem reject27_velocity_local (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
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

theorem reject28_prefix_negative (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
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

theorem reject29_first_zero (D V f : ℝ → ℝ) (T : ℝ) (r : Ray D V f T)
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

theorem reject30_exclude_first_zero (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht' : T ≤ 1)
    (dom : ∀ t ∈ Icc 0 T, f t ≤ env B K t)
    (hp : 2*√(B*K) ≤ 1/999) : ∀ t ∈ Icc 0 T, V t < 0 := by
  intro t ht
  by_contra! h
  obtain ⟨u,hu,hu',p,neg⟩ := first_zero _ _ _ _ r t ht h
  have sub : Icc 0 u ⊆ Icc 0 T := Icc_subset_Icc le_rfl hu.2
  exact (prefix_negative _ _ _ _ _ _ p hb hk hs hu.1 (hu.2.trans ht')
    (fun s h' => dom s (sub h')) neg hp).ne hu'

theorem reject31_no_turn_all (N A ε β T : ℝ) (D V f : ℝ → ℝ)
    (hn : 1 ≤ N) (ha : 1 ≤ A) (he : 0 < ε) (he' : ε ≤ 1) (hb : Calibration β)
    (hT : T ≤ 1) (hA : A*ε ≤ 25098407/10^5)
    (r : Ray D V f T) (hf : Early (N*(A*β)) (4*ε*L^2/N) T f) :
    ∀ t ∈ Icc 0 T, V t < 0 := by
  obtain ⟨n,ab,k,hs,eq⟩ := parameters N A ε β hn ha he he' hb
  have dom := domination _ _ _ _ (mul_pos n ab) (div_pos k n) hT hf
  apply exclude_first_zero _ _ _ _ _ _ r (mul_pos n ab) (div_pos k n) hs hT dom
  rw [eq]
  exact ((threshold A ε β ha he hb).2 hA).le

theorem reject32_no_turn_all (N A ε β T : ℝ) (D V f : ℝ → ℝ)
    (hn : 1 ≤ N) (ha : 1 ≤ A) (he : 0 < ε) (he' : ε ≤ 1) (hb : Calibration β)
    (hT : T ≤ 1) (hA : A*ε ≤ 25098407/10^5)
    (r : Ray D V f T) (hf : Early (N*(A*β)) (4*ε*L^2/N) T f) :
    ∀ t ∈ Icc 0 T, V t < 0 := by
  obtain ⟨n,ab,k,hs,eq⟩ := parameters N A ε β hn ha he he' hb
  have dom := domination _ _ _ _ (mul_pos n ab) (div_pos k n) hT hf
  apply exclude_first_zero _ _ _ _ _ _ r (mul_pos n ab) (div_pos k n) hs hT dom
  rw [eq]
  exact ((threshold A ε β ha he hb).2 hA).le

theorem reject33_accel_pos (E : ℝ → ℝ) (x : PathSpace) (hp : ∀ t, 0 < E t) :
    ∀ t, 0 < accel E x t := by
  intro t
  exact mul_pos (hp t) (lt_of_lt_of_le (by norm_num : (0:ℝ) < 999/1000) (le_max_right _ _))

theorem reject34_position_floor (E : ℝ → ℝ) (x : PathSpace) (he : Continuous E)
    (hp : ∀ t, 0 < E t) (t : ℝ) (ht : t ∈ Icc 0 1) : 999/1000 ≤ position E x t := by
  have h : (∫ _ in (0:ℝ)..t, -(1/1000:ℝ)) ≤ primitive (speed E x) t := by
    refine integral_mono_on ht.1 (intervalIntegrable_const) ((speed_cont E x he).intervalIntegrable _ _)
      (fun s hs => le_add_of_nonneg_right ?_)
    exact intervalIntegral.integral_nonneg hs.1 (fun u _ => (accel_pos E x hp u).le)
  rw [intervalIntegral.integral_const, smul_eq_mul] at h
  unfold position
  linarith only [h,ht.2]

theorem reject35_speed_diff (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t)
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

theorem reject36_contraction (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t)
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

theorem reject37_solve (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t)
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

theorem reject38_gain (D V E : ℝ → ℝ) (r : Ray D V E 1) (he : Continuous E)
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

theorem reject39_not_yet (D V : ℝ → ℝ) (B K T : ℝ) (r : Ray D V (env B K) 1)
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

theorem reject40_impulse_before_end (B K δ : ℝ) (hb : 0 < B) (hk : 0 < K)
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

theorem reject41_window (B K a b : ℝ) (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B)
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

theorem reject42_sharpness (β : ℝ) (hb : Calibration β) :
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

theorem reject43_sharpness (β : ℝ) (hb : Calibration β) :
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

theorem reject44_sharpness (β : ℝ) (hb : Calibration β) :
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

theorem reject45_reference_bounds (β : ℝ) (hb : Calibration β) :
    0 < 100*β ∧ 100*β ≤ 1/10^76 ∧ 0 < L^2 ∧ L^2*c^2 ≤ 100*β ∧
    primitive (env (100*β) (L^2)) 1 < 315923136535/10^15 := by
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
    (hb' : B ≤ 1/10^76) (ht : t ∈ Icc 0 1) : Y (env B K) t ≤ pad t := by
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
    (ht : t ∈ Icc 0 1) : U (env B K) t < 0 := by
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

theorem reject48_wronskian (D V E f : ℝ → ℝ) (T t : ℝ)
    (r : Ray D V f T) (he : Continuous E) (ht : t ∈ Ioo 0 T) :
    HasDerivAt (W D V E) (Y E t * (f t * D t) - pad t * E t * D t) t := by
  unfold W
  convert ((Y_deriv E he t).fun_mul (r.vd t ht)).sub
    ((U_deriv E he t).fun_mul (r.dd t ht)) using 1
  ring

theorem reject49_prefix_deriv (f E : ℝ → ℝ) (T t : ℝ)
    (he : ContinuousOn (fun x => f x - E x) (Icc 0 T)) (ht : t ∈ Ioo 0 T) :
    HasDerivAt (A f E) (f t - E t) t := by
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
      (q - A f E t) * (U E t * D t + Y E t * V t)) t := by
  unfold test
  convert (wronskian _ _ _ _ _ _ r he ht).add
    (((prefix_deriv _ _ _ _ hf ht).const_sub q).fun_mul
     ((Y_deriv _ he t).fun_mul (r.dd t ht))) using 1
  ring

theorem reject51_signed_first (D V E f : ℝ → ℝ) (T : ℝ)
    (r : Ray D V f T) (he : Continuous E) (hp : ∀ t, 0 < E t)
    (hn : ∀ t ∈ Icc 0 1, U E t < 0) (hy : ∀ t ∈ Icc 0 1, Y E t ≤ pad t)
    (hT : T ∈ Icc 0 1) (hf : ContinuousOn (fun x => f x - E x) (Icc 0 T))
    (neg : ∀ t ∈ Ioo 0 T, V t ≤ 0) (hA : ∀ t ∈ Icc 0 T, A f E t ≤ q) :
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
      ≤ 68417663936 / 10^14) : ∀ t ∈ Icc 0 T, V t < 0 := by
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
      ≤ 68417663936 / 10^14) : ∀ t ∈ Icc 0 T, V t < 0 := by
  intro t ht
  by_contra! h
  obtain ⟨u,hu,hu',p,neg⟩ := first_zero _ _ _ _ r t ht h
  have sub : Icc 0 u ⊆ Icc 0 T := Icc_subset_Icc le_rfl hu.2
  obtain ⟨b,bu,k,hs,hm⟩ := reference_bounds β hb
  exact signed_first _ _ _ _ u p (env_cont _ _ b k) (fun s => env_pos _ _ s b k)
    (fun s hh => U_negative _ _ s b k hs bu hm hh)
    (fun s hh => Y_upper _ _ s b k hs bu hh)
    ⟨hu.1,hu.2.trans hT⟩ (hf.mono sub) neg (fun s hh => hA s (sub hh)) hu'

theorem reject54_env_pos (B K t : ℝ) (hb : 0 < B) (hk : 0 < K) : 0 < env B K t := by
  exact div_pos hb (lt_of_lt_of_le (div_pos hb hk) (le_max_left _ _))

theorem reject55_scale (β : ℝ) (hb : Calibration β) :
    1/10^80 ≤ β ∧ 0 < L ∧ 4*L^2 ≤ 10^72 ∧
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

theorem reject56_cpos : 0 < c := by norm_num [c]

theorem reject57_prim_deriv (E : ℝ → ℝ) (he : Continuous E) (t : ℝ) :
    HasDerivAt (primitive E) (E t) t := by
  exact integral_hasDerivAt_right (he.intervalIntegrable _ _) he.aestronglyMeasurable.stronglyMeasurableAtFilter
    he.continuousAt

theorem reject58_prim_zero (E : ℝ → ℝ) : primitive E 0 = 0 := by
  simp [primitive]

theorem reject59_prim_mono (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t) :
    StrictMono (primitive E) := by
  apply strictMono_of_deriv_pos
  intro t
  rw [(prim_deriv _ he t).deriv]
  exact hp t

theorem reject60_drop (F dF : ℝ → ℝ) (T : ℝ) (ht : 0 ≤ T) (hc : ContinuousOn F (Icc 0 T))
    (hd : ∀ t ∈ Ioo 0 T, HasDerivAt F (dF t) t)
    (hl : ∀ t ∈ Ioo 0 T, dF t ≤ 0) : F T ≤ F 0 := by
  have m : AntitoneOn F (Icc 0 T) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc 0 T) hc (f' := dF)
    · rw [interior_Icc]
      exact fun t h => (hd t h).hasDerivWithinAt
    · rwa [interior_Icc]
  exact m (left_mem_Icc.mpr ht) (right_mem_Icc.mpr ht) ht

theorem reject61_velocity (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht : 0 ≤ T) (ht' : T ≤ 1)
    (dom : ∀ t ∈ Icc 0 T, f t ≤ env B K t)
    (hd : ∀ t ∈ Icc 0 T, f t * D t ≤ env B K t) :
    V T ≤ -(1/1000) + (999/1000 + 400*B)*primitive (env B K) 1 + (400*B)/1000 := by
  have v := velocity_local B K T D V f r hb hk hs ht ht' dom hd
  have h1 := mul_le_mul_of_nonneg_left ((prim_mono _ (env_cont B K hb hk)
    (fun s => env_pos B K s hb hk)).monotone ht')
    (by positivity : 0 ≤ 999/1000 + 400*B)
  linarith only [v,h1]

theorem reject62_prim_diff (a b g : ℝ → ℝ) (ha : Continuous a) (hb : Continuous b) (hg : Continuous g)
    (t : ℝ) (ht : 0 ≤ t) (h : ∀ s ∈ Icc 0 t, |a s - b s| ≤ g s) :
    |primitive a t - primitive b t| ≤ primitive g t := by
  unfold primitive
  rw [← intervalIntegral.integral_sub (ha.intervalIntegrable _ _) (hb.intervalIntegrable _ _),
      ← Real.norm_eq_abs]
  exact (intervalIntegral.norm_integral_le_integral_norm ht).trans (integral_mono_on ht
    ((ha.sub hb).norm.intervalIntegrable _ _) (hg.intervalIntegrable _ _)
    (fun s hs => by simpa only [Real.norm_eq_abs] using h s hs))

theorem reject63_restrict_ray (D V f : ℝ → ℝ) (T U : ℝ) (r : Ray D V f T) (h : U ≤ T) :
    Ray D V f U := by
  have sub : Icc 0 U ⊆ Icc 0 T := Icc_subset_Icc le_rfl h
  have sub' : Ioo 0 U ⊆ Ioo 0 T := Ioo_subset_Ioo le_rfl h
  exact ⟨r.dc.mono sub,r.vc.mono sub,fun s hs => r.dd s (sub' hs),
    fun s hs => r.vd s (sub' hs),r.d0,r.v0,fun s hs => r.pos s (sub hs)⟩

theorem reject64_pad_range (t : ℝ) (ht : t ∈ Icc 0 1) : 0 ≤ pad t ∧ pad t ≤ 2 := by
  unfold pad j
  constructor <;> linarith only [ht.1,ht.2]

theorem reject65_U_deriv (E : ℝ → ℝ) (he : Continuous E) (t : ℝ) :
    HasDerivAt (U E) (pad t * E t) t := by
  exact (prim_deriv _ (force_cont E he) t).const_add (-j)

theorem reject66_Y_deriv (E : ℝ → ℝ) (he : Continuous E) (t : ℝ) :
    HasDerivAt (Y E) (U E t) t := by
  exact (prim_deriv _ (U_cont E he) t).const_add 1

theorem reject67_Y_pos (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t)
    (t : ℝ) (ht : t ∈ Icc 0 1) : 0 < Y E t := by
  have h : (∫ _ in (0:ℝ)..t, -j) ≤ primitive (U E) t := by
    refine integral_mono_on ht.1 intervalIntegrable_const ((U_cont E he).intervalIntegrable _ _)
      (fun s hs => le_add_of_nonneg_right ?_)
    exact intervalIntegral.integral_nonneg hs.1 (fun u hu => mul_nonneg
      (pad_range u ⟨hu.1,hu.2.trans (hs.2.trans ht.2)⟩).1 (hp u).le)
  rw [intervalIntegral.integral_const, smul_eq_mul] at h
  unfold j at h
  unfold Y
  linarith only [h,ht.2]

theorem reject68_env_cont (B K : ℝ) (hb : 0 < B) (hk : 0 < K) : Continuous (env B K) := by
  unfold env
  exact continuous_const.div (continuous_const.max (by fun_prop))
    (fun x => (lt_of_lt_of_le (div_pos hb hk) (le_max_left _ _)).ne')

theorem reject69_prim_cont (E : ℝ → ℝ) (he : Continuous E) : Continuous (primitive E) := by
  exact continuous_primitive he.intervalIntegrable _

theorem reject70_accel_cont (E : ℝ → ℝ) (x : PathSpace) (he : Continuous E) :
    Continuous (accel E x) := by
  exact he.mul ((x.continuous.comp continuous_projIcc).max continuous_const)

theorem reject71_speed_cont (E : ℝ → ℝ) (x : PathSpace) (he : Continuous E) :
    Continuous (speed E x) := by
  exact continuous_const.add (prim_cont _ (accel_cont E x he))

theorem reject72_position_cont (E : ℝ → ℝ) (x : PathSpace) (he : Continuous E) :
    Continuous (position E x) := by
  exact continuous_const.add (prim_cont _ (speed_cont E x he))

theorem reject73_force_cont (E : ℝ → ℝ) (he : Continuous E) : Continuous (force E) := by
  exact Continuous.mul (by unfold pad; fun_prop) he

theorem reject74_U_cont (E : ℝ → ℝ) (he : Continuous E) : Continuous (U E) := by
  exact continuous_const.add (prim_cont _ (force_cont E he))

theorem reject75_Y_cont (E : ℝ → ℝ) (he : Continuous E) : Continuous (Y E) := by
  exact continuous_const.add (prim_cont _ (U_cont E he))

theorem reject76_G_cont (B T : ℝ) (ht : T ≤ 1) : ContinuousOn (G B) (Icc 0 T) := by
  refine continuousOn_const.mul (ContinuousOn.log (by fun_prop) ?_)
  intro x hx
  exact ne_of_gt (by linarith only [hx.2,ht,cpos] : 0 < 1+c-x)

end Polar
