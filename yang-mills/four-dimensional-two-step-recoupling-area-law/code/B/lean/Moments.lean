import More
import Grid
open Real Filter Topology
noncomputable section
namespace YM
set_option maxHeartbeats 1500000

theorem log_quarter {r : ℝ} (hr : 0 < r) (hc : r ≤ 1/4) :
    1+r^2 ≤ -log r := by
  have h : exp (1 + 1/16) ≤ 4 := by
    rw [exp_add]
    have hu := exp_bound_div_one_sub_of_interval (x := 1/16) (by norm_num) (by norm_num)
    nlinarith [exp_one_lt_three, exp_pos (1/16)]
  have l : exp (1 + 1/16) ≤ exp (-log r) := by
    rw [exp_neg, exp_log hr]
    exact h.trans ((le_inv_comm₀ (by norm_num) hr).mpr (by norm_num; linarith))
  nlinarith [exp_le_exp.mp l]

/-- At the endpoint the derivative of t - C t^p is nonnegative. -/
theorem derivative_cap {r p : ℝ} (hr : 0 < r) (hc : r ≤ 1/4) (hp : 1 ≤ p) :
    (1+r^2)/(1+r^(p+1)) * p * r^(p-1) ≤ 1 := by
  have h := mul_le_mul_of_nonneg_right (log_quarter hr hc) (sub_nonneg.mpr hp)
  have hi : (1+r^2)*(p-1)+1 ≤ (r^(p-1))⁻¹ := by
    rw [rpow_def_of_pos hr, ← exp_neg]
    apply le_trans _ (add_one_le_exp _)
    linarith
  rw [← one_div,le_div_iff₀ (by positivity)] at hi
  have heq : r^(p+1) = r^(p-1) * r^2 := by
    rw [show p+1 = p-1+(2:ℝ) by ring, rpow_add hr, rpow_two]
  rw [heq,div_mul_eq_mul_div,div_mul_eq_mul_div,div_le_iff₀ (by positivity)]
  nlinarith

theorem pointwise {x r p C : ℝ} (hr : 0 < r) (hx : 0 ≤ x) (hxr : x ≤ r)
    (hp : 1 ≤ p) (hC : 0 ≤ C) (h : C*p*r^(p-1) ≤ 1) :
    x^2-C*x^(p+1) ≤ x*(r-C*r^p) := by
  have ht := one_add_mul_self_le_rpow_one_add (s := x/r-1)
    (by linarith [div_nonneg hx hr.le]) hp
  rw [add_sub_cancel, div_rpow hx hr.le, le_div_iff₀ (by positivity)] at ht
  have hl : r^p - x^p ≤ p*r^(p-1)*(r-x) := by
    rw [rpow_sub_one hr.ne']
    field_simp at ht ⊢
    linarith
  have hu := mul_le_mul_of_nonneg_left hl hC
  have hv := mul_le_mul_of_nonneg_right h (sub_nonneg.mpr hxr)
  have hw : x-C*x^p ≤ r-C*r^p := by linarith
  rw [rpow_add_of_nonneg hx (by linarith : 0 ≤ p) (by norm_num : (0:ℝ) ≤ 1),rpow_one]
  nlinarith [mul_le_mul_of_nonneg_left hw hx]

theorem common_ratio {ι : Type} (x : ι → ℝ) {r p : ℝ} (hr : 0 < r)
    (hc : r ≤ 1/4) (hp : 1 ≤ p) (hx : ∀ i, 0 ≤ x i)
    (total : ∀ s : Finset ι, ∑ i ∈ s, x i ≤ r)
    (hs : Summable fun i => x i ^ 2) (ht : Summable fun i => x i ^ (p+1)) :
    1 + ∑' i, x i ^ 2 ≤ (1+r^2)/(1+r^(p+1)) * (1 + ∑' i, x i ^ (p+1)) := by
  let C := (1+r^2)/(1+r^(p+1))
  have hC : 0 ≤ C := by unfold C; positivity
  have eq : r*(r-C*r^p) = C-1 := by
    unfold C
    rw [rpow_add_one hr.ne']
    field_simp
    ring
  have h1 : 1 ≤ C := by
    unfold C
    rw [le_div_iff₀ (by positivity),one_mul]
    have y : r^(p+1) ≤ r^2 := by
      rw [← rpow_two]
      exact rpow_le_rpow_of_exponent_ge hr (by linarith) (by linarith)
    linarith
  have hf : 0 ≤ r-C*r^p := by
    apply nonneg_of_mul_nonneg_right _ hr
    rw [eq]
    linarith
  apply le_of_tendsto_of_tendsto (Tendsto.const_add 1 hs.hasSum)
    (Tendsto.const_mul C (Tendsto.const_add 1 ht.hasSum))
  filter_upwards with s
  apply common_sum s x (fun i => x i^(p+1)) r C _ hf (total s) _ eq
  intro i _
  exact pointwise hr (hx i) (by simpa using total {i}) hp hC (derivative_cap hr hc hp)

theorem cover_real (stop cap start : ℕ) (rows : List (ℕ × ℕ × ℕ))
    (ok : cover stop cap start rows = true) (D : ℝ → ℝ)
    (bounds : ∀ a b u, (a,b,u) ∈ rows → ∀ β : ℝ,
      a ≤ 1000000 * β → 1000000 * β ≤ b → 1000000000000 * D β ≤ u)
    (β : ℝ) (left : start < 1000000 * β) (right : 1000000 * β ≤ stop) :
    1000000000000 * D β ≤ cap := by
  induction rows generalizing start with
  | nil =>
    simp [cover] at ok
    subst start
    linarith
  | cons row rest ih =>
    obtain ⟨a,b,u⟩ := row
    simp [cover] at ok
    obtain ⟨⟨⟨rfl, _⟩, hu⟩, h⟩ := ok
    rcases le_or_gt (1000000*β) (b:ℝ) with hb | hb
    · exact (bounds _ _ _ (by exact List.mem_cons_self) β left.le hb).trans (by exact_mod_cast hu)
    · exact ih b h (fun i j k hs => bounds i j k (List.mem_cons_of_mem _ hs)) hb

open MeasureTheory in
theorem smooth_integral {α : Type} [MeasurableSpace α] (μ : Measure α)
    (k x y : α → ℝ) (hk : ∀ t, 0 ≤ k t)
    (h1 : Integrable (fun t => k t*x t^2) μ) (h2 : Integrable (fun t => k t*y t^2) μ)
    (h3 : Integrable (fun t => k t*x t*y t) μ)
    (hs : (∫ t, k t*x t^2 ∂μ) = ∫ t, k t*y t^2 ∂μ) :
    (∫ t, k t*x t*y t ∂μ) ≤ ∫ t, k t*x t^2 ∂μ := by
  have h := integral_mono (h3.const_mul 2) (h1.add h2) (fun t => by
    change 2*(k t*x t*y t) ≤ k t*x t^2+k t*y t^2
    rw [← mul_assoc, ← mul_assoc]
    exact tail_amgm (hk t))
  simp only [Pi.add_apply, integral_const_mul, integral_add h1 h2] at h
  linarith

end YM
