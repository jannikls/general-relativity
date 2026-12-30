module
public import Contours.Caps

/-! Skew derivative-slot projections and their costs. -/
@[expose] public section
namespace Contours

theorem skew_projection {ι : Type*} [Fintype ι] (τ : ι → ι) (hi : Function.Involutive τ)
    (Y R : ι → ℝ) (hr : ∀ i, R (τ i) = -R i) :
    2 * ∑ i, Y i * R i = ∑ i, (Y i - Y (τ i)) * R i := by
  let e : ι ≃ ι := ⟨τ,τ,hi,hi⟩
  have he : (∑ i, Y (τ i)*R (τ i)) = ∑ i, Y i*R i :=
    Equiv.sum_comp e (fun i ↦ Y i * R i)
  simp only [hr, mul_neg, Finset.sum_neg_distrib] at he
  simp only [sub_mul, Finset.sum_sub_distrib]
  linarith

theorem skew_cauchy {ι : Type*} [Fintype ι] (τ : ι → ι) (hi : Function.Involutive τ)
    (Y R : ι → ℝ) (hr : ∀ i, R (τ i) = -R i)
    {u v : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hy : ∑ i, (Y i-Y (τ i))^2 ≤ (2*u)^2)
    (hn : ∑ i, (R i)^2 ≤ v^2) :
    |∑ i, Y i * R i| ≤ u*v := by
  have hs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun i ↦ Y i-Y (τ i)) R
  rw [← skew_projection τ hi Y R hr] at hs
  have hc := hs.trans (mul_le_mul hy hn (Finset.sum_nonneg fun _ _ ↦ sq_nonneg _) (sq_nonneg _))
  apply (sq_le_sq₀ (abs_nonneg _) (mul_nonneg hu hv)).mp
  rw [sq_abs]
  linarith only [hc]


open Matrix

variable {m n : Type*} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]

theorem supported_scaling (A : Matrix m n ℝ) (d : m → ℝ) (w : n → ℝ)
    (hw : ∀ i, 0 < w i) (hs : ∀ i j, A i j ≠ 0 → d i = w j) :
    diagonal d * A * diagonal (fun i ↦ (w i)⁻¹) = A := by
  apply Matrix.ext
  intro i j
  rw [mul_diagonal,diagonal_mul]
  by_cases ha : A i j = 0
  · simp [ha]
  rw [hs i j ha,mul_comm (w j),mul_assoc,mul_inv_cancel₀ (hw j).ne',mul_one]

theorem weight_bound (d : m → ℝ) (x : m → ℝ) {k : ℝ} (hd : ∀ i, 0 ≤ d i ∧ d i ≤ k) :
    ∑ i, ((diagonal d *ᵥ x) i)^2 ≤ k^2 * ∑ i, (x i)^2 := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  rw [mulVec_diagonal, mul_pow]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (hd i).1 (hd i).2 2) (sq_nonneg _)

theorem scale_budget (A : Matrix m n ℝ) (d : m → ℝ) (w : n → ℝ)
    (hd : ∀ i, 0 ≤ d i ∧ d i ≤ 1) (hw : ∀ i, 65/100 ≤ w i)
    {B : ℝ} (hb : 0 ≤ B)
    (h : ∀ x : n → ℝ, ∑ i, ((A *ᵥ x) i)^2 ≤ B * ∑ i, (x i)^2) (x : n → ℝ) :
    ∑ i, (((diagonal d * A * diagonal (fun j ↦ (w j)⁻¹)) *ᵥ x) i)^2 ≤
      B * ((100/65)^2 * ∑ i, (x i)^2) := by
  let e := fun j ↦ (w j)⁻¹
  have he : ∀ j, 0 ≤ e j ∧ e j ≤ 100/65 := by
    intro j
    have hu := hw j
    have hp : 0 < w j := lt_of_lt_of_le (by norm_num) hu
    unfold e
    exact ⟨by positivity, (inv_le_iff_one_le_mul₀ hp).mpr (by linarith)⟩
  rw [← mulVec_mulVec,← mulVec_mulVec]
  apply (weight_bound d _ hd).trans
  rw [one_pow,one_mul]
  exact (h _).trans (mul_le_mul_of_nonneg_left (weight_bound e x he) hb)

end Contours
