module
public import Reduction.Flux
public import Mathlib.Analysis.Complex.ExponentialBounds

/-! Endpoint inequalities for the enlarged range of the current
parameter. The actual matrix entries require the analytic estimates. -/
@[expose] public section
namespace Charts

theorem general_correction {ε u v : ℂ} (he : ε ≠ 0) (hd : v ≠ u) (c χ B : ℂ) :
    let K := c*Complex.I*ε*χ*B/(v-u)
    (-Complex.I)*u/ε*K + K*(Complex.I*v/ε) = -c*χ*B := by
  dsimp
  field_simp [sub_ne_zero.mpr hd]
  linear_combination c*χ*B*(v-u)*Complex.I_sq

theorem light_parameters {l : ℕ} (hl : 12 ≤ l)
    {α η : ℝ} (ha : 0 ≤ α) (he : 0 ≤ η) (hb : η ≤ 1/3)
    (hc : α^2 * (l:ℝ) * (l+1) = 1) :
    α * η ≤ 1/36 ∧ α * η * α ≤ 1/468 := by
  have hl' : (12:ℝ) ≤ l := by exact_mod_cast hl
  have h : α^2 ≤ 1/156 := by
    have hu : (156:ℝ) ≤ (l:ℝ)*(l+1) := by nlinarith
    nlinarith only [hc, mul_le_mul_of_nonneg_left hu (sq_nonneg α)]
  have hu : α ≤ 1/12 := by nlinarith
  constructor
  · exact (mul_le_mul hu hb he (by norm_num)).trans (by norm_num)
  rw [mul_right_comm, ← sq]
  exact (mul_le_mul h hb he (by norm_num)).trans (by norm_num)

theorem light_rows {η ε εα u v w : ℝ}
    (hη : η ≤ 1/3) (hε : ε ≤ 1/36) (hεα : εα ≤ 1/468)
    (hu : u ≤ η * 130/60 + εα * 26000/(73*60))
    (hv : v ≤ 4/7 * ε * (45/100 + 55/16 * (7/100))/(47/1000))
    (hw : w ≤ 16/7 * εα / (73*65/10000)) :
    u+v ≤ 969/1000 ∧ u+w ≤ 969/1000 ∧ v+w ≤ 969/1000 := by
  constructor
  · linarith
  constructor <;> linarith

theorem light_flux {u v w : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) (hw : 0 ≤ w)
    (h : u+v ≤ 969/1000 ∧ u+w ≤ 969/1000 ∧ v+w ≤ 969/1000) (a b c : ℝ) :
    -a^2 - b^2 - Real.exp 4/49*c^2 + 2*(u*a*b + v*a*c + w*b*c)
      ≤ -(31/1000)*(a^2+b^2+c^2) := by
  have he : 1 ≤ Real.exp 4 / 49 := by
    have hi := pow_le_pow_left₀ (by norm_num) Real.exp_one_gt_d9.le 4
    rw [← Real.exp_natCast_mul] at hi
    norm_num at hi
    linarith
  obtain ⟨ha,hb,hc⟩ := h
  nlinarith only [mul_nonneg hu (sq_nonneg (a-b)), mul_nonneg hv (sq_nonneg (a-c)),
    mul_nonneg hw (sq_nonneg (b-c)), mul_le_mul_of_nonneg_right he (sq_nonneg c),
    mul_le_mul_of_nonneg_right ha (sq_nonneg a), mul_le_mul_of_nonneg_right hb (sq_nonneg b),
    mul_le_mul_of_nonneg_right hc (sq_nonneg c)]

end Charts
