module
public import Charts.Restart

/-! The inhomogeneous sonic term in the Euler equation on a restart. -/
@[expose] public section
namespace Charts

theorem forced_source {j : ℝ} (hj : 4 ≤ j) {v : ℂ} (hv : ‖v‖ ≤ 1) (F : ℂ) :
    HasSum (fun n : ℕ ↦ F * (-1/(j:ℂ))^(n+1) * v^(n+1)) (-v/(j+v) * F) := by
  have h := (restart_series hj hv).1.mul_left (-v*F)
  have he : -v*F * ((j:ℂ)+v)⁻¹ = -v/(j+v) * F := by rw [div_eq_mul_inv]; ring
  rw [he] at h
  convert h using 1
  funext n
  unfold reciprocal
  rw [pow_succ, pow_succ]
  ring

theorem forced_residual {j : ℝ} (hj : 4 ≤ j) (F : ℂ) (N : ℕ) :
    HasSum (fun n : ℕ ↦ ‖F * (-1/(j:ℂ))^(N+n+1)‖) (‖F‖ / (j^N * (j-1))) := by
  have hp : 0 < j := by linarith
  have h := (restart_series hj (v := 0) (by simp)).2.mul_left (‖F‖/j^N)
  rw [show ‖F‖ / j^N * (1/(j-1)) = ‖F‖ / (j^N * (j-1)) by rw [div_mul_eq_div_div, one_div, ← div_eq_mul_inv]] at h
  convert h using 1
  funext n
  simp only [reciprocal, norm_mul, norm_div, norm_neg, norm_one, norm_pow,
    Complex.norm_real, Real.norm_of_nonneg hp.le, pow_succ, pow_add, one_div, inv_pow]
  ring

theorem split_step {j m : ℕ} (hj : 4 ≤ j) (hm : j+1 ≤ m)
    {v : ℝ} (hv : 0 ≤ v) (hu : v ≤ 1) :
    ∃ k : ℕ, (k = 2*j ∨ k = 2*j+1) ∧ 4 ≤ k ∧ k+1 ≤ 2*m ∧
      ∃ z : ℝ, 0 ≤ z ∧ z ≤ 1 ∧ (j+v)/m = (k+z)/(2*(m:ℝ)) := by
  have hp : (0:ℝ) < m := by exact_mod_cast (show 0 < m by omega)
  rcases le_or_gt (2*v) 1 with h|h
  · exact ⟨2*j,Or.inl rfl,by omega,by omega,2*v,by linarith,h,by push_cast; field_simp⟩
  exact ⟨2*j+1,Or.inr rfl,by omega,by omega,2*v-1,by linarith,by linarith,
    by push_cast; field_simp; ring⟩

end Charts
