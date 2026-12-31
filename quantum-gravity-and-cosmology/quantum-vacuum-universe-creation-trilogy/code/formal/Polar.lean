module
public import Mathlib

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

def env (B K t : ℝ) : ℝ := B / max (B / K) ((1-t)^2)

theorem env_cont (B K : ℝ) (hb : 0 < B) (hk : 0 < K) : Continuous (env B K) := by
  unfold env
  exact continuous_const.div (continuous_const.max (by fun_prop))
    (fun x => (lt_of_lt_of_le (div_pos hb hk) (le_max_left _ _)).ne')

theorem env_pos (B K t : ℝ) (hb : 0 < B) (hk : 0 < K) : 0 < env B K t := by
  exact div_pos hb (lt_of_lt_of_le (div_pos hb hk) (le_max_left _ _))

theorem env_min (B K t : ℝ) (hb : 0 < B) (hk : 0 < K) (ht : t < 1) :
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

theorem env_late (B K a : ℝ) (hb : 0 < B) (hk : 0 < K)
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

theorem env_early (B K a : ℝ) (hb : 0 < B) (hk : 0 < K) (ha : 0 ≤ a)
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

theorem env_exact (B K : ℝ) (hb : 0 < B) (hk : 0 < K) :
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

theorem env_bound (B K : ℝ) (hb : 0 < B) (hk : 0 < K) :
    (∫ t in (0 : ℝ)..1, env B K t) < 2 * √(B*K) := by
  rw [env_exact _ _ hb hk]
  split_ifs with h
  · linarith
  · have h' := mul_lt_mul_of_pos_right (not_le.mp h) hk
    have hs := sq_sqrt (mul_pos hb hk).le
    nlinarith [sqrt_nonneg (B*K)]

theorem species (N b k : ℝ) (hn : 0 < N) (hb : 0 < b) (hk : 0 < k) :
    (∫ t in (0 : ℝ)..1, env (N*b) (k/N) t) < 2 * √(b*k) := by
  have e : N*b * (k/N) = b*k := by field_simp
  simpa only [e] using env_bound (N*b) (k/N) (by positivity) (by positivity)

theorem prefix_bound (N b k T : ℝ) (g : ℝ → ℝ)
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

/- A derivative criterion is distinct from a certificate of that derivative. -/
theorem derivative_root (F : ℝ → ℝ) (a b : ℝ) (hab : a ≤ b)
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

theorem spin_uniqueness (F : ℝ → ℝ)
    (hc : ContinuousOn F (Icc (8619698595246/10^13) (86196985952495/10^14)))
    (hd : ∀ t ∈ Ioo (8619698595246/10^13) (86196985952495/10^14), deriv F t < 0)
    (hl : 0 < F (8619698595246/10^13)) (hr : F (86196985952495/10^14) < 0) :
    ∃! x, x ∈ Icc (8619698595246/10^13) (86196985952495/10^14) ∧ F x = 0 := by
  exact (derivative_root F _ _ (by norm_num) hc hd hl hr).2.1

/- Early-source and cap hypotheses. The squared inequality works at t=1. -/
def Early (B K T : ℝ) (f : ℝ → ℝ) : Prop :=
  (∀ t ∈ Icc 0 T, f t ≤ K) ∧
    ∀ t ∈ Icc 0 T, t ≤ 1 - √(B/K) → f t * (1-t)^2 ≤ B

theorem domination (B K T : ℝ) (f : ℝ → ℝ)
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

theorem env_caps (B K t : ℝ) (hb : 0 < B) (hk : 0 < K) :
    env B K t ≤ K ∧ env B K t * (1-t)^2 ≤ B := by
  have hm := lt_of_lt_of_le (div_pos hb hk) (le_max_left (B/K) ((1-t)^2))
  refine ⟨(div_le_iff₀ hm).mpr ?_, ?_⟩
  · exact (show B = K * (B/K) by field_simp).trans_le
      (mul_le_mul_of_nonneg_left (le_max_left _ _) hk.le)
  · exact (mul_le_mul_of_nonneg_left (le_max_right _ _) (env_pos B K t hb hk).le).trans_eq
      (div_mul_cancel₀ _ hm.ne')

def L : ℝ := 2 * (1 - √(19/100 : ℝ)) * 10^38 / 999
def Calibration (β : ℝ) : Prop :=
  1956347947390/10^92 ≤ β ∧ β ≤ 1956347947392/10^92

theorem L_bounds : 1129349560852 * 10^23 ≤ L ∧ L ≤ 1129349560853 * 10^23 := by
  have hl : (435889894354:ℝ)/10^12 < √(19/100 : ℝ) :=
    (Real.lt_sqrt (by norm_num)).mpr (by norm_num)
  have hu : √(19/100 : ℝ) < (4358898943541:ℝ)/10^13 :=
    (Real.sqrt_lt (by norm_num) (by norm_num)).mpr (by norm_num)
  unfold L
  constructor <;> linarith only [hl,hu]

theorem calibrated (F : ℝ)
    (hF : F ∈ Icc (-(195634794739129/10^18)) (-(195634794739046/10^18))) :
    Calibration (-F / (10^38)^2) := by
  constructor <;> linarith only [hF.1,hF.2]

theorem scale (β : ℝ) (hb : Calibration β) :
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

theorem parameters (N A ε β : ℝ) (hn : 1 ≤ N) (ha : 1 ≤ A)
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

theorem threshold (A ε β : ℝ) (ha : 1 ≤ A) (he : 0 < ε) (hb : Calibration β) :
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

theorem signed_all (N A ε β T : ℝ) (f E : ℝ → ℝ)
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

end Polar
