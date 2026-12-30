module
public import ModeBounds.Orientation

/-! Independent statements of the phase, direction and inserted-root
controls on a geometric contour. -/
@[expose] public section
namespace Charts

open ModeBounds Function Set
open scoped unitInterval

theorem quarter_shift {ω : ℂ} {m k : ℕ} (hm : m = 4*k) (hω : ω^k = Complex.I)
    (period : ω^m = 1) (a : ℕ) :
    Complex.I * ω^((a+3*k)%m) = ω^a := by
  have hp (n : ℕ) : ω^(n%m) = ω^n := by
    calc
      _ = ω^(n%m) * (ω^m)^(n/m) := by rw [period, one_pow, mul_one]
      _ = _ := by rw [← pow_mul, ← pow_add, Nat.mod_add_div]
  rw [hp, ← hω, ← pow_add, show k+(a+3*k)=a+m by omega, pow_add, period, mul_one]

theorem insertion_cost {z v : ℂ} {F : ℝ} (hz : ‖z‖ ≤ 2) (hv : ‖v‖ ≤ F) :
    ‖z*v‖ ≤ 2*F := by
  rw [norm_mul]
  exact mul_le_mul hz hv (norm_nonneg _) (by norm_num)

theorem clockwise {f : I → ℂ} {n : ℤ} (h : Winds f n) :
    Winds (f ∘ unitInterval.symm) (-n) := by
  obtain ⟨L,hc,he,hd⟩ := h
  refine ⟨L ∘ unitInterval.symm, hc.comp unitInterval.continuous_symm, fun t ↦ he _, ?_⟩
  simp only [comp_apply,unitInterval.symm_one,unitInterval.symm_zero,Int.cast_neg,neg_mul]
  rw [← hd, neg_sub]

theorem injected (C : Contour) {f : I → ℂ} (h : Winds f 0)
    {c r : ℂ} (hc : c ∈ C.K) (hn : c ∉ range C.path) (hr : r ≠ 0) :
    let g := fun t ↦ f t * ((C.path t - c) / r)
    Winds g 1 ∧ Winds (g ∘ unitInterval.symm) (-1) ∧ Winds (f ∘ unitInterval.symm) 0 := by
  have hu : Winds (fun _ ↦ r⁻¹) 0 :=
    ⟨fun _ ↦ Complex.log (r⁻¹), continuous_const, fun _ ↦ Complex.exp_log (inv_ne_zero hr),
      by simp⟩
  have hg : Winds (fun t ↦ f t * ((C.path t - c) / r)) 1 := by
    simpa only [div_eq_mul_inv, zero_add, add_zero] using h.mul ((C.positive c hc hn).mul hu)
  exact ⟨hg,clockwise hg,by simpa using clockwise h⟩

theorem inflated_failure {P : I → ℂ} {n : ℤ} (D : Disks P n) (t : I)
    (h : ‖P t‖ ≤ D.ε) : False := (D.clearance t).not_ge h

end Charts
