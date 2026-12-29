import Joint.Data
import Mathlib.Tactic.LinearCombination

noncomputable section
namespace QG
set_option linter.concreteInstances false
set_option maxHeartbeats 1500000

def comb (n : ℕ) : ℕ → ℕ
  | 0 => 1
  | k+1 => comb n k * (n-k) / (k+1)

theorem comb_eq (n k : ℕ) : comb n k = Nat.choose n k := by
  induction k with
  | zero => simp [comb]
  | succ k ih =>
    rw [comb, ih, ← Nat.choose_succ_right_eq, Nat.mul_div_cancel _ (by omega)]

theorem ch1 (n k : ℕ) : (Nat.choose n (k+1) : ℝ) * (k+1) =
    (Nat.choose n k : ℝ) * (n-(k:ℝ)) := by
  by_cases h : k ≤ n
  · have e := congrArg (Nat.cast : ℕ → ℝ) (Nat.choose_succ_right_eq n k)
    simpa [Nat.cast_sub h] using e
  · simp [Nat.choose_eq_zero_of_lt (by omega : n < k), Nat.choose_eq_zero_of_lt (by omega : n < k+1)]

theorem ch2 (n k : ℕ) : (Nat.choose (n+1) (k+1) : ℝ) * (k+1) =
    (Nat.choose n k : ℝ) * (n+1) := by
  rw [Nat.choose_succ_succ, Nat.cast_add]
  linear_combination ch1 n k

theorem jac_rec (L : ℝ) (e k : ℕ) :
    jac L e (k+1) * ((k:ℝ)+1)^2 =
      jac L e k * (L - (e + k : ℝ) * (e + k + 1)) := by
  rw [jac, jac, Finset.prod_range_succ, Nat.factorial_succ]
  push_cast
  have hp := Nat.factorial_pos k
  field_simp

theorem jac_choose {j e : ℕ} (hj : e ≤ j) (k : ℕ) :
    jac (cas j) e k = (Nat.choose (j-e) k : ℝ) * Nat.choose (j+e+k) k := by
  induction k with
  | zero => simp [jac]
  | succ k ih =>
    apply mul_right_cancel₀ (by positivity : ((k:ℝ)+1)^2 ≠ 0)
    rw [jac_rec, ih, ← Nat.add_assoc]
    have h := ch1 (j-e) k
    rw [Nat.cast_sub hj] at h
    have g := ch2 (j+e+k) k
    push_cast at g
    unfold cas
    rw [show ∀ x y z : ℝ, x*y*z^2 = (x*z)*(y*z) by intros;ring, h, g]
    ring

def dInt (j e k : ℕ) : ℤ := (comb (j-e) k : ℤ) * comb (j+e+k) k

def ordInt (B : Bool) (J i j : ℕ) : ℤ :=
  if B then dInt J 4 j else
    ((List.range (j+1)).map fun k =>
      (-1 : ℤ)^(i+j-k) * comb (i+j-k) i * dInt J 0 k).sum

def nInt (B : Bool) (J i j : ℕ) : ℤ := ordInt B J i j - ordInt B J j i

theorem ord_eq {B : Bool} {J : ℕ} (h : B = true → 4 ≤ J) (i j : ℕ) :
    ordered B (cas J) i j = (ordInt B J i j : ℝ) := by
  cases B with
  | true =>
    simp [ordered, ordInt, dInt, comb_eq, jac_choose (h rfl)]
  | false =>
    simp only [ordered,ordInt,dInt,Bool.false_eq_true,↓reduceIte]
    have hh : ∀ (f : ℕ → ℤ) (n : ℕ), ((List.range n).map f).sum = ∑ k ∈ Finset.range n, f k := by
      intro f n
      induction n with
      | zero => simp
      | succ n ih => rw [List.sum_range_succ, ih, Finset.sum_range_succ]
    rw [hh, Int.cast_sum]
    simp [jac_choose (Nat.zero_le J), comb_eq]

theorem diff_eq {B : Bool} {J : ℕ} (h : B = true → 4 ≤ J) (i j : ℕ) (x : ℝ) :
    diff i j B (cas J) x = x^(i+j) * (nInt B J i j : ℝ) := by
  rw [diff, ord_eq h, ord_eq h, nInt, Int.cast_sub]

end QG
