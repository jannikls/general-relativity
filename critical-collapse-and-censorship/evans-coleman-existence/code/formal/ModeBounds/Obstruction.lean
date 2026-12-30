module
public import ModeBounds.Ratios

/-!
Two obstructions to *sufficient tests*. The second one uses an exact
positive polynomial on the continuous order interval [18,52].
Neither statement produces a mode.
-/
@[expose] public section
namespace ModeBounds

theorem old_center {k c D : ℝ} (hc : 96/100 < c) (hu : c ≤ 1) (hd : 69/8 ≤ D)
    (hk : k ≤ 8) :
    2*(-1/1000+k/2-3/4) + 11/2 - 2*Real.sqrt 2*(D/(3*c)+2*c) < 0 := by
  have hr : 7/5 < Real.sqrt 2 := by
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2), Real.sqrt_nonneg 2]
  have hv : 23/8 ≤ D/(3*c) := by
    rw [le_div_iff₀ (by linarith)]
    linarith
  nlinarith [mul_le_mul_of_nonneg_right hr.le (show 0 ≤ D/(3*c)+2*c by linarith)]

theorem old_nine {k : ℝ} (hk : 9 ≤ k) :
    16*17 < (k+3)^2 + (k+3)*(k+4) := by nlinarith

theorem average_saving (m : ℝ) (q : ℕ) :
    (∑ a ∈ Finset.range q, (a:ℝ)*(a+1)*(m+3/2-a)) =
      (m+3/2)*(q:ℝ)*(q-1)*(q+1)/3 - (q:ℝ)^2*(q-1)^2/4 -
      (q:ℝ)*(q-1)*(2*q-1)/6 := by
  induction q with
  | zero => simp
  | succ q ih =>
    rw [Finset.sum_range_succ, ih, Nat.cast_succ]
    ring

theorem average_saving_closed (m : ℕ) (hm : 2 ≤ m) :
    (∑ a ∈ Finset.range (m-1), (a:ℝ)*(a+1)*((m:ℝ)+3/2-a)) / ((m:ℝ)*(m-1)) =
      ((m:ℝ)-2)*(m+11)/12 := by
  have hv : 2 ≤ (m:ℝ) := by exact_mod_cast hm
  rw [average_saving, Nat.cast_sub (by omega : 1 ≤ m), Nat.cast_one, div_eq_iff (by
    exact mul_ne_zero (by linarith) (by linarith))]
  ring

theorem swap_floor {m : ℝ} (hm : 2 ≤ m) :
    0.56 * (3*(m-1)+(m-1)*(m-2)/2) ≤
    0.708 * (3.5*(m-1)+(m-1)*(m-2)/2-(m-2)*(m+11)/12) := by
  nlinarith

noncomputable def testCeiling (k : ℝ) : ℝ :=
  0.26001*k - 0.75099 - 4.375 + 0.02565*k

noncomputable def swapFloor (m u v : ℝ) : ℝ :=
  0.56 * (3*(m-1)+(m-1)*(m-2)/2) * u * v * 20.22

noncomputable def chargeFloor (k : ℝ) : ℝ :=
  let d := 15269/(100*(60012-119*k))
  let e := 15269/(100*(60131-119*k))
  let f := 15269/(100*(60250-119*k))
  let asym := (k+1)*20.22*d*e
  let old := 16.51*(swapFloor k d e + swapFloor (k-1) e f) + 49*d + 0.867*16.51*asym
  let orig := 2*(14.99*(swapFloor k d e + swapFloor k e f + 2*swapFloor (k+1) d e)
    + 1.733*42.5*d + 1.367*14.99*asym)
  let pairs := k*(k-1)/2
  d*((orig+7)*k + old*pairs) + d*e*(47+3*67)*pairs

noncomputable def numerator (t : ℝ) : ℝ :=
  (144306825836346897499050583 - 396545324235248203305360*t)*t^4 +
  (1263317124804817081625126174585 + 19063795407550080406162165302*t)*t^2 -
  1252796786266404490281660610998*t + 364896440877261651629437748232

theorem numerator_pos {t : ℝ} (hl : -9 ≤ t) (hu : t ≤ 25) : 0 < numerator t := by
  have h4 := mul_nonneg (show 0 ≤ 144306825836346897499050583 -
    396545324235248203305360*t by linarith) (show 0 ≤ t^4 by positivity)
  have h2 := mul_nonneg (show 0 ≤ 19063795407550080406162165302*(t+9) by linarith)
    (sq_nonneg t)
  have hq := sq_nonneg (2*1091742966136866357969666686867*t -
    1252796786266404490281660610998)
  unfold numerator
  linarith only [h4,h2,hq]

set_option maxHeartbeats 1200000 in
theorem degree120_high {k : ℝ} (hl : 18 ≤ k) (hu : k ≤ 52) :
    testCeiling k - chargeFloor k < -0.05 := by
  have ha : 0 < 60012-119*k := by linarith
  have hb : 0 < 60131-119*k := by linarith
  have hc : 0 < 60250-119*k := by linarith
  have eq : chargeFloor k - testCeiling k - 0.05 = numerator (k-27) /
      (10000000000000*(60250-119*k)*(60131-119*k)*(60012-119*k)^2) := by
    simp only [chargeFloor, swapFloor, testCeiling, numerator]
    field_simp
    ring
  have hp := numerator_pos (t := k-27) (by linarith) (by linarith)
  have : 0 < chargeFloor k - testCeiling k - 0.05 := by rw [eq]; positivity
  linarith

theorem degree120_rejection {k : ℕ} (h : k ≤ 52) (q loss : ℝ)
    (trial : q ≤ testCeiling k - loss) (hn : 0 ≤ loss)
    (hc : 18 ≤ k → chargeFloor k ≤ loss) : q < 0 := by
  by_cases hk : 18 ≤ k
  · have hb := degree120_high (k := k) (by exact_mod_cast hk) (by exact_mod_cast h)
    linarith [hc hk]
  · have hl : (k:ℝ) ≤ 17 := by exact_mod_cast (show k ≤ 17 by omega)
    unfold testCeiling at trial
    linarith


theorem temporal_obstruction_floor {j : ℝ} (hj : j ≤ 51) :
    0.30538 / (120.5 - 0.238*(j+3)) < 4 / (3*470) := by
  rw [div_lt_iff₀ (by linarith)]
  linarith

noncomputable def trialNorm (u : ℝ) : ℝ :=
  2*(1+0.77^2+u^2+0.31^2+0.35^2+0.3^2) + 0.2^2+0.08^2+0.5^2+1.23^2

noncomputable def trialFlux (u : ℝ) : ℝ :=
  trialNorm u / 3 - 4*(u+0.77*0.31)

theorem slope_free_trial :
    ∃ u ∈ Set.Icc (0.23846:ℝ) 0.23847,
      trialFlux u = 0 ∧ 0 < trialNorm u ∧
      (-1+0.31+0.3+(0.2+0.08+0.5)/2 : ℝ) = 0 := by
  have hc : Continuous trialFlux := by unfold trialFlux trialNorm; fun_prop
  have he : (0:ℝ) ∈ Set.Icc ((-trialFlux) 0.23846) ((-trialFlux) 0.23847) := by
    norm_num [trialFlux, trialNorm]
  obtain ⟨u, hu, hf⟩ := intermediate_value_Icc (by norm_num : (0.23846:ℝ) ≤ 0.23847)
    hc.neg.continuousOn he
  refine ⟨u, hu, by simpa using hf, ?_, by norm_num⟩
  unfold trialNorm
  positivity

end ModeBounds
