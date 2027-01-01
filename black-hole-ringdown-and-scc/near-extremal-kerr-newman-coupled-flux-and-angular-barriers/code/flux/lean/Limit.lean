import Window
namespace Limits
open Filter Real Drift KNRem Window
open scoped Topology
set_option maxHeartbeats 2400000

theorem pole_tangent (a r : ℝ) (hr : 17/20 ≤ r) (ha : r ≤ a) :
    1/20 < poleD r ∧ poleD r*(a-r) ≤ P a - P r := by
  obtain ⟨v,hv,rv⟩ := exists_nonneg_add_of_le hr
  obtain ⟨w,hw,aw⟩ := exists_nonneg_add_of_le ha
  rw [← aw,← rv]
  constructor
  · rw [← sub_pos]
    unfold poleD
    ring_nf
    positivity
  · rw [← sub_nonneg]
    unfold P F0 F2 poleD
    ring_nf
    positivity

theorem equator_tangent (a r : ℝ) (hr : 17/20 ≤ r) (ha : r ≤ a) :
    1/20 < equatorD r ∧ equatorD r*(a-r) ≤ Q a - Q r := by
  obtain ⟨v,hv,rv⟩ := exists_nonneg_add_of_le hr
  obtain ⟨w,hw,aw⟩ := exists_nonneg_add_of_le ha
  rw [← aw,← rv]
  constructor
  · rw [← sub_pos]
    unfold equatorD
    ring_nf
    positivity
  · rw [← sub_nonneg]
    unfold Q F0 F2 equatorD
    ring_nf
    positivity

theorem small_error (d b : ℕ → ℝ) (hd : ∀ i, 0 < d i) (hd0 : Tendsto d atTop (𝓝 0))
    (h : ∀ i, |b i| ≤ err (d i)) : Tendsto (fun i => b i/d i) atTop (𝓝 0) := by
  have hh : Tendsto d atTop (𝓝[>] 0) :=
    tendsto_nhdsWithin_iff.mpr ⟨hd0, Eventually.of_forall hd⟩
  have hlog : Tendsto (fun i => log (d i) * d i) atTop (𝓝 0) := by
    simpa only [Real.rpow_one] using! (tendsto_log_mul_rpow_nhdsGT_zero (r:=1) (by norm_num)).comp hh
  have hlim : Tendsto (fun i => err (d i)/d i) atTop (𝓝 0) := by
    have H := (hd0.sub hlog).const_mul 100
    simp only [sub_zero,mul_zero] at H
    refine H.congr' (Eventually.of_forall fun i => ?_)
    have hi := hd i
    simp only [err]
    rw [one_div,log_inv]
    field_simp
    ring
  have hn := hlim.neg
  rw [neg_zero] at hn
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le hn hlim
  · intro i
    simp only [← neg_div]
    exact div_le_div_of_nonneg_right (abs_le.mp (h i)).1 (hd i).le
  · exact fun i => div_le_div_of_nonneg_right (abs_le.mp (h i)).2 (hd i).le

noncomputable def lam (a : ℝ) : ℝ := a / sqrt (1+a^2)

theorem sequence_drift (d a : ℕ → ℝ) (F G : ℝ → ℝ) (r v : ℝ)
    (hd : ∀ i, 0 < d i) (hd0 : Tendsto d atTop (𝓝 0))
    (hf : F r = 0) (hv : 0 < v) (der : HasDerivAt F v r)
    (hg : Continuous G) (ha : ∀ i, r < a i ∧ a i ≤ r + 800*d i)
    (henv : ∀ i, |0 - (F (a i)+d i*G (a i))| ≤ err (d i)) :
    Tendsto (fun i => (a i-r)/d i) atTop (𝓝 (-G r/v)) ∧
    Tendsto (fun i => (lam (a i)-lam r)/d i) atTop (𝓝 (-G r/v/jac r)) := by
  have ha0 : Tendsto a atTop (𝓝 r) := by
    have top : Tendsto (fun i => r+800*d i) atTop (𝓝 r) := by
      simpa using (hd0.const_mul 800).const_add r
    exact tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds top
      (fun i => (ha i).1.le) (fun i => (ha i).2)
  have han : Tendsto a atTop (𝓝[≠] r) :=
    tendsto_nhdsWithin_iff.mpr ⟨ha0, Eventually.of_forall fun i => (ha i).1.ne'⟩
  have sec := (hasDerivAt_iff_tendsto_slope.mp der).comp han
  have sl : HasDerivAt lam (1 / jac r) r := lambda_deriv r
  have j := (hasDerivAt_iff_tendsto_slope.mp sl).comp han
  have he := small_error d (fun i => 0 - (F (a i)+d i*G (a i))) hd hd0 henv
  have gp := (hg.tendsto r).comp ha0
  have hq := (gp.neg.sub he).div sec hv.ne'
  rw [sub_zero] at hq
  have hα : Tendsto (fun i => (a i-r)/d i) atTop (𝓝 (-G r/v)) := by
    refine hq.congr' ?_
    have se := sec.eventually (isOpen_ne.mem_nhds hv.ne')
    filter_upwards [se] with i hi
    simp only [Pi.div_apply,Function.comp_apply,slope_def_field,hf,sub_zero] at hi ⊢
    have hne := sub_ne_zero.mpr (ha i).1.ne'
    have hfn : F (a i) ≠ 0 := by intro hh; simp [hh] at hi
    have hdi := (hd i).ne'
    field_simp
    ring
  refine ⟨hα,?_⟩
  have hLam := hα.mul j
  rw [← div_eq_mul_one_div] at hLam
  refine hLam.congr' (Eventually.of_forall fun i => ?_)
  simp only [Function.comp_apply,slope_def_field]
  have hne := sub_ne_zero.mpr (ha i).1.ne'
  have hdi := (hd i).ne'
  field_simp

variable {gp ge : ℝ → ℝ → ℝ}

theorem pole_limit (H : Env gp ge) (d a : ℕ → ℝ) (r : ℝ)
    (hd : ∀ i, 0 < d i) (hu : ∀ i, d i ≤ 1/200) (hd0 : Tendsto d atTop (𝓝 0))
    (hr : 17/20 ≤ r) (hz : P r = 0)
    (hl : ∀ i, 17/20 ≤ a i) (hh : ∀ i, a i ≤ 107/100) (h : ∀ i, gp (d i) (a i) = 0) :
    Tendsto (fun i => (a i-r)/d i) atTop (𝓝 (-P1 r/poleD r)) ∧
    Tendsto (fun i => (lam (a i)-lam r)/d i) atTop (𝓝 (-P1 r/poleD r/jac r)) := by
  apply sequence_drift d a P P1 r _ hd hd0 hz _ (pole_derivative r)
  · unfold P1 E0 E2; fun_prop
  · intro i
    have k := upward_pole H _ _ r (hd i) (hu i) (hl i) (hh i) (h i) (by linarith) hz
    obtain ⟨t,u⟩ := pole_tangent _ _ hr k.le
    have f := (signed H _ _ (hd i) (hu i) (hl i) (hh i)).1
    rw [h] at f
    exact ⟨k,by nlinarith [hd i,mul_pos (sub_pos.mpr t) (sub_pos.mpr k)]⟩
  · intro i
    have k := (H _ _ (hd i) (hu i) (hl i) (hh i)).1
    rwa [h] at k
  · linarith [(pole_tangent r r hr le_rfl).1]

theorem equator_limit (H : Env gp ge) (d a : ℕ → ℝ) (r : ℝ)
    (hd : ∀ i, 0 < d i) (hu : ∀ i, d i ≤ 1/200) (hd0 : Tendsto d atTop (𝓝 0))
    (hr : 17/20 ≤ r) (hz : Q r = 0)
    (hl : ∀ i, 17/20 ≤ a i) (hh : ∀ i, a i ≤ 107/100) (h : ∀ i, ge (d i) (a i) = 0) :
    Tendsto (fun i => (a i-r)/d i) atTop (𝓝 (-Q1 r/equatorD r)) ∧
    Tendsto (fun i => (lam (a i)-lam r)/d i) atTop (𝓝 (-Q1 r/equatorD r/jac r)) := by
  apply sequence_drift d a Q Q1 r _ hd hd0 hz _ (equator_derivative r)
  · unfold Q1 E0 E2; fun_prop
  · intro i
    have k := upward_equator H _ _ r (hd i) (hu i) (hl i) (hh i) (h i) (by linarith) hz
    obtain ⟨t,u⟩ := equator_tangent _ _ hr k.le
    have f := (signed H _ _ (hd i) (hu i) (hl i) (hh i)).2.2.1
    rw [h] at f
    exact ⟨k,by nlinarith [hd i,mul_pos (sub_pos.mpr t) (sub_pos.mpr k)]⟩
  · intro i
    have k := (H _ _ (hd i) (hu i) (hl i) (hh i)).2
    rwa [h] at k
  · linarith [(equator_tangent r r hr le_rfl).1]
end Limits
