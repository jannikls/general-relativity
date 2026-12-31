import Lift
open Real Filter Topology
noncomputable section
namespace YM
set_option maxHeartbeats 2000000

theorem height_cost {z a b e r s : ℝ} (_hz : 0 ≤ z) (he : 0 ≤ e)
    (logarithm : a ≤ 2*z) (first : b ≤ 7*a+6*e+e)
    (wide : r ≤ (1+16/3)*e) (second : s ≤ 7*b+6*r+e) :
    s ≤ 98*z+100*e := by linarith

theorem quartic_step {a e z b : ℝ} (ha : 0 ≤ a) (hz : 0 ≤ z) (he : 0 ≤ e)
    (start : 1000*z ≤ a) (source : 100000*e ≤ a)
    (step : b ≤ 2*(98*z+100*e)^4) : 1000*b ≤ a^4 := by
  have h : 98*z+100*e ≤ a/10 := by linarith
  have hh := pow_le_pow_left₀ (by positivity) h 4
  linarith [show 0 ≤ a^4 by positivity]

theorem area_recursion (z e A : ℕ → ℝ) (hz : ∀ i, 0 ≤ z i)
    (he : ∀ i, 0 ≤ e i) (ha : ∀ i, 0 ≤ A i)
    (base : 1000*z 0 ≤ A 0) (src : 100000*e 0 ≤ A 0)
    (expansion : ∀ i, A (i+1) = A i ^ 4)
    (err : ∀ i, e (i+1) = e i ^ 4)
    (step : ∀ i, z (i+1) ≤ 2*(98*z i+100*e i)^4) (n : ℕ) :
    1000*z n ≤ A n ∧ 100000*e n ≤ A n := by
  induction n with
  | zero => exact ⟨base,src⟩
  | succ n ih =>
    rw [expansion,err]
    refine ⟨quartic_step (ha n) (hz n) (he n) ih.1 ih.2 (step n), ?_⟩
    have h := pow_le_pow_left₀ (mul_nonneg (by norm_num) (he n)) ih.2 4
    linarith [show 0 ≤ e n ^ 4 by positivity]

theorem area_exponent (s n : ℝ) : exp (-s*(2*n)^2) = exp (-s*n^2)^4 := by
  rw [← exp_natCast_mul]
  congr 1
  push_cast
  ring

theorem shift_bound {p q z s : ℝ} (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hp1 : p ≤ 1) (hq1 : q ≤ 1) (hz : z ≤ 1) (pos : 0 < z)
    (hs : 0 < s) (half : s ≤ 1/2) (charged : p ≤ z ∨ q ≤ z) :
    p^(1-s)*q^s ≤ z^s := by
  have hl : 0 ≤ 1-s := by linarith
  rcases charged with h|h
  · have a := Real.rpow_le_rpow hp h hl
    have b := Real.rpow_le_rpow_of_exponent_ge pos hz (show s ≤ 1-s by linarith)
    exact (mul_le_of_le_one_right (Real.rpow_nonneg hp _) (Real.rpow_le_one hq hq1 hs.le)).trans
      (a.trans b)
  · exact (mul_le_of_le_one_left (Real.rpow_nonneg hq _) (Real.rpow_le_one hp hp1 hl)).trans
      (Real.rpow_le_rpow hq h hs.le)

theorem rectangle {w z C n R T s : ℝ} (hn : 0 < n) (hr : 0 ≤ R) (ht : 0 ≤ T)
    (hc : 0 < C) (hz : 0 ≤ z) (flux : z ≤ exp (-s*n^2))
    (trace : w ≤ (C*z^(R/n))^(T/n)) :
    w ≤ exp (log C*(T/n)-s*R*T) := by
  have p := Real.rpow_le_rpow hz flux (div_nonneg hr hn.le)
  refine trace.trans ((Real.rpow_le_rpow (mul_nonneg hc.le (Real.rpow_nonneg hz _))
    (mul_le_mul_of_nonneg_left p hc.le) (div_nonneg ht hn.le)).trans ?_)
  rw [← Real.exp_mul, ← Real.exp_log hc, ← exp_add, ← Real.exp_mul, Real.log_exp]
  apply le_of_eq
  congr 1
  field_simp
  ring

theorem periodic_area (W err : ℕ → ℝ) {L s R T : ℝ}
    (conv : Tendsto W atTop (𝓝 L)) (vanish : Tendsto err atTop (𝓝 0))
    (finite : ∀ᶠ i in atTop, 0 ≤ W i ∧ W i ≤ exp (err i-s*R*T)) :
    0 ≤ L ∧ L ≤ exp (-s*R*T) := by
  constructor
  · exact ge_of_tendsto conv (finite.mono fun _ h => h.1)
  have h := le_of_tendsto_of_tendsto conv (vanish.sub_const (s*R*T)).rexp
    (finite.mono fun _ h => h.2)
  simpa using h

theorem no_slow_mass {a q t C : ℝ} (hq : 0 ≤ q) (ht : q < t)
    (mom : ∀ n : ℕ, a*t^n ≤ C*q^n) : a ≤ 0 := by
  have hp := hq.trans_lt ht
  have h := (tendsto_pow_atTop_nhds_zero_of_lt_one (div_nonneg hq hp.le)
    ((div_lt_one hp).mpr ht)).const_mul C
  have p (n : ℕ) : a ≤ C*(q/t)^n := by
    rw [div_pow, ← mul_div_assoc]
    exact (le_div_iff₀ (by positivity)).mpr (mom n)
  simpa using ge_of_tendsto h (Filter.Eventually.of_forall p)

theorem loop_limit (z e n W : ℕ → ℝ) (s R T C L : ℝ)
    (hz : ∀ i, 0 ≤ z i) (he : ∀ i, 0 ≤ e i)
    (hn : ∀ i, 0 < n i) (hd : ∀ i, n (i+1) = 2*n i)
    (hr : 0 ≤ R) (ht : 0 ≤ T) (hc : 0 < C)
    (base : 1000*z 0 ≤ exp (-s*(n 0)^2)) (src : 100000*e 0 ≤ exp (-s*(n 0)^2))
    (err : ∀ i, e (i+1) = e i ^ 4)
    (step : ∀ i, z (i+1) ≤ 2*(98*z i+100*e i)^4)
    (conv : Tendsto W atTop (𝓝 L)) (div : Tendsto n atTop atTop)
    (tr : ∀ᶠ i in atTop, 0 ≤ W i ∧ W i ≤ (C*z i^(R/n i))^(T/n i)) :
    0 ≤ L ∧ L ≤ exp (-s*R*T) := by
  have vanish := ((tendsto_const_nhds (x := T)).div_atTop div).const_mul (log C)
  rw [mul_zero] at vanish
  apply periodic_area W _ conv vanish
  filter_upwards [tr] with i hi
  have cap := (area_recursion z e (fun j => exp (-s*(n j)^2)) hz he
    (fun _ => (exp_pos _).le) base src (fun j => by rw [hd]; exact area_exponent s _)
    err step i).1
  exact ⟨hi.1, rectangle (hn i) hr ht hc (hz i) (by linarith [hz i]) hi.2⟩

theorem positive_rates {s m : ℝ} (hs : 0 < s) (hm : 0 < m)
    (W : ℕ → ℕ → ℝ) (area : ∀ R T, W R T ≤ exp (-s*R*T))
    (tail : ℝ → ℝ) (pos : ∀ t, 0 ≤ tail t)
    (gap : ∀ t : ℝ, exp (-m) < t → ∃ C : ℝ, ∀ n : ℕ, tail t*t^n ≤ C*exp (-m)^n) :
    (∃ σ : ℝ, 0 < σ ∧ ∀ R T, W R T ≤ exp (-σ*R*T)) ∧
    exp (-m) < 1 ∧ ∀ t : ℝ, exp (-m) < t → tail t = 0 := by
  refine ⟨⟨s,hs,area⟩, Real.exp_lt_one_iff.mpr (neg_lt_zero.mpr hm), ?_⟩
  intro t ht
  obtain ⟨C,h⟩ := gap t ht
  exact le_antisymm (no_slow_mass (exp_pos _).le ht h) (pos t)

end YM
