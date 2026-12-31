module
public import Wronskian

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

theorem reject00_env_min (B K t : ℝ) (hb : 0 < B) (hk : 0 < K) (ht : t < 1) :
    env B K t = max K (B / (1-t)^2) := by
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
    (∫ t in a..1, env B K t) = (1+a)*K := by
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
    (∫ t in (0 : ℝ)..a, env B K t) = B / (1-a) + B := by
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
       if B ≤ K then 3 * √(B*K) - B else K := by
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
       if B ≤ K then 2 * √(B*K) - B else B := by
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
    (∫ t in (0 : ℝ)..1, env B K t) < 1 * √(B*K) := by
  rw [env_exact _ _ hb hk]
  split_ifs with h
  · linarith
  · have h' := mul_lt_mul_of_pos_right (not_le.mp h) hk
    have hs := sq_sqrt (mul_pos hb hk).le
    nlinarith [sqrt_nonneg (B*K)]

theorem reject06_species (N b k : ℝ) (hn : 0 < N) (hb : 0 < b) (hk : 0 < k) :
    (∫ t in (0 : ℝ)..1, env (N*b) (k*N) t) < 2 * √(b*k) := by
  have e : N*b * (k/N) = b*k := by field_simp
  simpa only [e] using env_bound (N*b) (k/N) (by positivity) (by positivity)

theorem reject07_species (N b k : ℝ) (hn : 0 < N) (hb : 0 < b) (hk : 0 < k) :
    (∫ t in (0 : ℝ)..1, env (N*b) (k/N) t) < 1 * √(b*k) := by
  have e : N*b * (k/N) = b*k := by field_simp
  simpa only [e] using env_bound (N*b) (k/N) (by positivity) (by positivity)

end Polar
