module
public import ModeBounds.Multiplier
public import ModeBounds.Weights
public import Mathlib.Algebra.BigOperators.Field

/-! Positive diagonal scaling of the absolute Gram majorant and a
separate loss for each radial derivative slot. -/
@[expose] public section
namespace Contours

open ModeBounds Matrix

theorem scaled_piece {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (x y g : ℝ) :
    2 * (x*(g*y)) ≤ |g| *b/a*x^2 + |g| *a/b*y^2 := by
  calc
    _ ≤ 2 * |x*(g*y)| := mul_le_mul_of_nonneg_left (le_abs_self _) (by norm_num)
    _ = |g| * (2 * |x| * |y|) := by rw [abs_mul, abs_mul]; ring
    _ ≤ |g| * (b/a*x^2 + a/b*y^2) := by
      apply mul_le_mul_of_nonneg_left _ (abs_nonneg _)
      field_simp
      nlinarith only [sq_nonneg (b*|x|-a*|y|), show (b*|x|)^2 = b^2*x^2 by
        rw [mul_pow,sq_abs], show (a*|y|)^2 = a^2*y^2 by rw [mul_pow,sq_abs]]
    _ = _ := by ring

theorem scaled_diagonal {n : Type*} [Fintype n] (G : Matrix n n ℝ)
    (hs : Gᵀ = G) (x d : n → ℝ) (hd : ∀ i, 0 < d i)
    {B : n → ℝ} (hb : ∀ i, (∑ j, |G i j| * d j) / d i ≤ B i) :
    x ⬝ᵥ (G *ᵥ x) ≤ ∑ i, B i * (x i)^2 := by
  have he : (∑ i, ∑ j, |G i j| *d i/d j*x j^2) = ∑ i, ∑ j, |G i j| *d j/d i*x i^2 := by
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    rw [show G j i = G i j from congrFun (congrFun hs i) j]
  have h : (∑ i, ∑ j, |G i j| *d j/d i*x i^2) ≤ ∑ i, B i * (x i)^2 := by
    apply Finset.sum_le_sum
    intro i _
    rw [← Finset.sum_mul, ← Finset.sum_div]
    exact mul_le_mul_of_nonneg_right (hb i) (sq_nonneg _)
  have hc : 2 * (x ⬝ᵥ (G *ᵥ x)) ≤
      ∑ i, ∑ j, (|G i j| *d j/d i*x i^2 + |G i j| *d i/d j*x j^2) := by
    simp only [dotProduct, mulVec, Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    apply Finset.sum_le_sum
    intro j _
    exact scaled_piece (hd i) (hd j) _ _ _
  simp only [Finset.sum_add_distrib] at hc
  rw [he] at hc
  linarith

theorem scaled_rows {n : Type*} [Fintype n] (G : Matrix n n ℝ)
    (hs : Gᵀ = G) (x d : n → ℝ) (hd : ∀ i, 0 < d i)
    {B : ℝ} (hb : ∀ i, (∑ j, |G i j| * d j) / d i ≤ B) :
    x ⬝ᵥ (G *ᵥ x) ≤ B * ∑ i, (x i)^2 := by
  rw [Finset.mul_sum]
  exact scaled_diagonal G hs x d hd (B := fun _ ↦ B) hb

theorem scaled_stack {m n : Type*} [Fintype m] [Fintype n] (A : Matrix m n ℝ)
    (x d : n → ℝ) (hd : ∀ i, 0 < d i) {B : ℝ}
    (hb : ∀ i, (∑ j, |(Aᵀ*A) i j| * d j) / d i ≤ B) :
    ∑ i, (A.mulVec x i)^2 ≤ B * ∑ i, (x i)^2 := by
  have h := scaled_rows (Aᵀ*A) (by simp) x d hd hb
  rw [← mulVec_mulVec, dotProduct_mulVec, vecMul_transpose] at h
  simpa only [dotProduct, sq] using h

theorem slot_bonus {k : ℕ} {x N d bonus loss : ℝ} (y e : Fin k → ℝ)
    (hx : 0 ≤ x) (hN : 0 ≤ N) (hd : 0 ≤ d)
    (he : ∀ i, 0 ≤ e i) (hy : ∀ i, 0 ≤ y i) (h : ∀ i, x ≤ y i + e i*N)
    (hb : bonus ≤ 2*((k:ℝ)*d)/3) (hl : 2*d*(∑ i, e i^2) ≤ loss) :
    bonus*x^2 - loss*N^2 ≤ d * ∑ i, y i^2 := by
  have hc := Finset.sum_le_sum (s := Finset.univ)
    (fun i _ ↦ radial_young hx (h i) (hy i) (mul_nonneg (he i) hN))
  simp only [mul_pow, Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul,
    Finset.card_univ, Fintype.card_fin, ← Finset.mul_sum, ← Finset.sum_mul] at hc
  linarith only [mul_le_mul_of_nonneg_right hb (sq_nonneg x),
    mul_le_mul_of_nonneg_right hl (sq_nonneg N), mul_le_mul_of_nonneg_left hc hd]

/-- Doubled integer coefficients. Use p = 5 for 3.5 on metric jets
and p = 3 for 2.5 on the generator. -/
def movingCost (p k j a : ℕ) := (p+2 + 2*(k-1-a))*Nat.choose a j
def exchangeCost (p k j : ℕ) := (p+2)*Nat.choose k (j+1) + 2*Nat.choose k (j+2)
def saving (p k j i : ℕ) :=
  if j = 0 then ∑ a ∈ Finset.range i, (2*k+p-2*a) else 0

theorem exchange_all (p k j : ℕ) :
    ∑ a ∈ Finset.range k, movingCost p k j a = exchangeCost p k j := by
  simp only [movingCost, add_mul, mul_assoc, Finset.sum_add_distrib, ← Finset.mul_sum,
    original_slots, old_slots, exchangeCost]

theorem exchange_saved {k i : ℕ} (hi : i ≤ k) (p j : ℕ) :
    saving p k j i + (∑ a ∈ Finset.Ico i k, movingCost p k j a) ≤ exchangeCost p k j := by
  rw [← exchange_all, ← Finset.sum_range_add_sum_Ico _ hi]
  apply Nat.add_le_add_right
  unfold saving
  split
  next h =>
    subst j
    apply Finset.sum_le_sum
    intro a ha
    have := Finset.mem_range.mp ha
    rw [movingCost, Nat.choose_zero_right, mul_one]
    omega
  exact Nat.zero_le _

theorem exchange_previous {k i : ℕ} (hi : i ≤ k) (p j : ℕ) :
    saving p k j i + (∑ a ∈ Finset.Ico i (k-1), movingCost p (k-1) j a) ≤ exchangeCost p k j := by
  apply le_trans _ (exchange_saved hi p j)
  apply Nat.add_le_add_left
  apply le_trans _ (Finset.sum_le_sum_of_subset (Finset.Ico_subset_Ico_right (Nat.sub_le k 1)))
  apply Finset.sum_le_sum
  intro a _
  exact Nat.mul_le_mul_right _ (by omega)

theorem young_cross {a : ℝ} (ha : 0 < a) (x y : ℝ) :
    2*x*y ≤ a*x^2 + y^2/a := by
  field_simp
  nlinarith [sq_nonneg (a*x-y)]

theorem stack_skew {m n : Type*} [Fintype m] [Fintype n] (A : Matrix m n ℝ)
    (x d B : n → ℝ) (hd : ∀ i, 0 < d i)
    (hb : ∀ i, (∑ j, |(Aᵀ*A) i j| * d j) / d i ≤ B i)
    (w y z : m → ℝ) (hw : ∀ i, 0 < w i)
    (he : ∀ i, (A.mulVec x i)^2 = (z i)^2 / w i) :
    2*(∑ i, y i*z i) ≤ (∑ i, w i*y i^2) + ∑ j, B j*x j^2 := by
  have h := scaled_diagonal (Aᵀ*A) (by simp) x d hd hb
  rw [← mulVec_mulVec, dotProduct_mulVec, vecMul_transpose] at h
  have h' : (∑ i, (A.mulVec x i)^2) ≤ ∑ j, B j*x j^2 := by
    simpa only [dotProduct,sq] using h
  have hz := Finset.sum_le_sum (s := Finset.univ)
    (fun i _ ↦ young_cross (hw i) (y i) (z i))
  simp only [Finset.sum_add_distrib, ← he, mul_assoc (2:ℝ), ← Finset.mul_sum] at hz
  exact hz.trans (add_le_add_right h' _)

end Contours
