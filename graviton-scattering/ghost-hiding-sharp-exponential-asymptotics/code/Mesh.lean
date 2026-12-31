import Mathlib
open Finset
noncomputable section
namespace Ghost
set_option maxHeartbeats 600000

/-- Symmetric interpolation on the squares, with the origin counted once. -/
def w (n : ℕ) : ℕ → ℝ
  | 0 => 1
  | j+1 => - w n j * ((n:ℝ) - j) / ((n:ℝ) + j + 1)

def S (n : ℕ) (f : ℕ → ℝ) :=
  f 0 + ∑ j ∈ range n, 2 * w n (j+1) * f (j+1)

theorem weight_zero (n : ℕ) : w n 0 = 1 := rfl

theorem weight_step (n j : ℕ) :
    w n (j+1) * ((n:ℝ) + j + 1) = - w n j * ((n:ℝ) - j) := by
  rw [w, div_mul_cancel₀ _ (by positivity)]

theorem weight_abs (n j : ℕ) : |w n j| ≤ 1 := by
  induction j with
  | zero => simp [w]
  | succ j ih =>
    rw [w, abs_div, abs_mul, abs_neg, abs_of_pos (by positivity : 0 < (n:ℝ) + j + 1),
      div_le_iff₀ (by positivity), one_mul]
    exact (mul_le_of_le_one_left (abs_nonneg _) ih).trans
      (abs_le.mpr ⟨by linarith [(Nat.cast_nonneg (α := ℝ) n)],
        by linarith [(Nat.cast_nonneg (α := ℝ) j)]⟩)

theorem weight_next (n j : ℕ) :
    w (n+1) j * (((n:ℝ)+1)^2 - (j:ℝ)^2) = w n j * ((n:ℝ)+1)^2 := by
  induction j with
  | zero => simp [w]
  | succ j ih =>
    have h := weight_step (n+1) j
    have g := weight_step n j
    push_cast at h ⊢
    apply mul_right_cancel₀ (by positivity : (n:ℝ)+j+1 ≠ 0)
    linear_combination ((n:ℝ)-j)*((n:ℝ)+j+1)*h - ((n:ℝ)+1)^2*g - ((n:ℝ)-j)*ih

theorem weight_tel (n j : ℕ) :
    2*((n:ℝ)+1)*w (n+1) (j+1) =
      w (n+1) (j+1) * (((n:ℝ)+1) - (j+1:ℕ)) - w (n+1) j * (((n:ℝ)+1) - j) := by
  have h := weight_step (n+1) j
  push_cast at h ⊢
  linarith

theorem annihilate (n : ℕ) : S (n+1) (fun _ => 1) = 0 := by
  let F : ℕ → ℝ := fun j => w (n+1) j * (((n:ℝ)+1) - j)
  have he : ∀ j, ((n:ℝ)+1)*(2*w (n+1) (j+1)*1) = F (j+1) - F j := by
    intro j
    unfold F
    linarith [weight_tel n j]
  unfold S
  apply mul_left_cancel₀ (show (n:ℝ)+1 ≠ 0 by positivity)
  rw [mul_add, Finset.mul_sum]
  simp_rw [he]
  rw [sum_range_sub]
  simp [F, weight_zero]

def R (b s : ℝ) (j : ℕ) := s / (s + b*(j:ℝ)^2)
def step (b s : ℝ) (n : ℕ) := b*((n:ℝ)+1)^2 / (s+b*((n:ℝ)+1)^2)
def E (b s : ℝ) (n : ℕ) := ∏ j ∈ range n, step b s j

variable {b s : ℝ}
theorem at_origin (b : ℝ) (hs : 0 < s) : R b s 0 = 1 := by simp [R, hs.ne']

theorem kernel_rec (hb : 0 < b) (hs : 0 < s) (n j : ℕ) :
    w (n+1) j * R b s j =
    step b s n * (w n j * R b s j) + (1 - step b s n) * w (n+1) j := by
  unfold step R
  field_simp
  linear_combination b*s*weight_next n j

theorem last_kernel (hb : 0 < b) (hs : 0 < s) (n : ℕ) :
    R b s (n+1) = 1 - step b s n := by
  unfold R step
  push_cast
  field_simp
  ring

theorem mesh_step (hb : 0 < b) (hs : 0 < s) (n : ℕ) :
    S (n+1) (R b s) = step b s n * S n (R b s) := by
  have h : S (n+1) (R b s) =
      step b s n * S n (R b s) + (1-step b s n) * S (n+1) (fun _ => 1) := by
    unfold S
    rw [sum_range_succ, sum_range_succ (n := n) (f := fun j => 2*w (n+1) (j+1)*1),
      last_kernel hb hs, at_origin b hs]
    simp only [mul_add, Finset.mul_sum, mul_one]
    have aux : ∀ j, 2*w (n+1) j * R b s j =
        step b s n * (2*w n j * R b s j) + (1-step b s n)*(2*w (n+1) j) := by
      intro j
      linear_combination 2 * kernel_rec hb hs n j
    simp_rw [aux, Finset.sum_add_distrib]
    ring
  simpa [annihilate] using h

theorem mesh_exact (hb : 0 < b) (hs : 0 < s) (n : ℕ) : S n (R b s) = E b s n := by
  induction n with
  | zero => simp [S, E, at_origin b hs]
  | succ n ih =>
    rw [mesh_step hb hs, ih]
    unfold E
    rw [prod_range_succ, mul_comm]

theorem step_pos (hb : 0 < b) (hs : 0 < s) (j : ℕ) : 0 < step b s j := by
  unfold step
  positivity

theorem err_pos (hb : 0 < b) (hs : 0 < s) (n : ℕ) : 0 < E b s n :=
  Finset.prod_pos fun j _ => step_pos hb hs j

theorem step_half (hb : 0 < b) (hs : 0 < s) {n j : ℕ} (hj : j < n)
    (hg : b*(n:ℝ)^2 ≤ s) : step b s j ≤ 1/2 := by
  have hj' : (j:ℝ)+1 ≤ n := by exact_mod_cast hj
  have hm := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) hj' 2) hb.le
  unfold step
  rw [div_le_div_iff₀ (by positivity) (by norm_num)]
  linarith

theorem geometric (hb : 0 < b) (hs : 0 < s) {n : ℕ} (hg : b*(n:ℝ)^2 ≤ s) :
    E b s n ≤ (1/2:ℝ)^n := by
  calc E b s n ≤ ∏ _j ∈ range n, (1/2:ℝ) := by
         apply Finset.prod_le_prod₀
         · exact fun j _ => (step_pos hb hs j).le
         · exact fun _ hj => step_half hb hs (mem_range.mp hj) hg
       _ = _ := by simp

end Ghost
