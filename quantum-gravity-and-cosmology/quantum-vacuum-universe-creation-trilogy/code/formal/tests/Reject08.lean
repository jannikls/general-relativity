module
public import Wronskian

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

theorem reject08_prefix_bound (N b k T : ℝ) (g : ℝ → ℝ)
    (hn : 0 < N) (hb : 0 < b) (hk : 0 < k) (ht : 0 ≤ T) (ht' : T ≤ 1)
    (hg : IntervalIntegrable g volume 0 T)
    (hu : ∀ t ∈ Icc 0 T, g t ≥ env (N*b) (k/N) t) :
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
    (hd : ∀ t ∈ Ioo a b, deriv F t ≤ 0)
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
    (hl : 0 ≤ F a) (hr : F b < 0) :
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
    (hl : 0 < F a) (hr : F b ≤ 0) :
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
    ∃! x, x ∈ Icc (8619698595246/10^13) (86196985952495/10^14) ∧ F x = 1 := by
  exact (derivative_root F _ _ (by norm_num) hc hd hl hr).2.1

theorem reject13_domination (B K T : ℝ) (f : ℝ → ℝ)
    (hb : 0 < B) (hk : 0 < K) (ht : T ≤ 1) (he : Early B K T f) :
    ∀ t ∈ Icc 0 T, f t ≥ env B K t := by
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
    env B K t ≤ K ∧ env B K t * (1+t)^2 ≤ B := by
  have hm := lt_of_lt_of_le (div_pos hb hk) (le_max_left (B/K) ((1-t)^2))
  refine ⟨(div_le_iff₀ hm).mpr ?_, ?_⟩
  · exact (show B = K * (B/K) by field_simp).trans_le
      (mul_le_mul_of_nonneg_left (le_max_left _ _) hk.le)
  · exact (mul_le_mul_of_nonneg_left (le_max_right _ _) (env_pos B K t hb hk).le).trans_eq
      (div_mul_cancel₀ _ hm.ne')

theorem reject15_L_bounds : 1129349560853 * 10^23 ≤ L ∧ L ≤ 1129349560853 * 10^23 := by
  have hl : (435889894354:ℝ)/10^12 < √(19/100 : ℝ) :=
    (Real.lt_sqrt (by norm_num)).mpr (by norm_num)
  have hu : √(19/100 : ℝ) < (4358898943541:ℝ)/10^13 :=
    (Real.sqrt_lt (by norm_num) (by norm_num)).mpr (by norm_num)
  unfold L
  constructor <;> linarith only [hl,hu]

end Polar
