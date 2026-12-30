module
public import Mathlib.LinearAlgebra.Matrix.PosDef
public import Mathlib.Algebra.Order.Star.Real
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-!
The stack norm comes from row sums of the absolute Gram matrix.
A positive definite real matrix controls all harmonics and both
components of complex data after expansion in a real orthonormal basis.
-/
@[expose] public section
namespace ModeBounds

open Matrix

theorem gram_piece (x y g : ℝ) :
    2 * (x * (g*y)) ≤ |g| * (x^2 + y^2) := by
  calc
    _ ≤ 2 * |x * (g*y)| := mul_le_mul_of_nonneg_left (le_abs_self _) (by norm_num)
    _ = |g| * (2 * |x| * |y|) := by rw [abs_mul, abs_mul]; ring
    _ ≤ _ := mul_le_mul_of_nonneg_left
      (by nlinarith [sq_nonneg (|x|-|y|), sq_abs x, sq_abs y]) (abs_nonneg _)

theorem symmetric_rows {n : Type*} [Fintype n] (G : Matrix n n ℝ)
    (hs : Gᵀ = G) (x : n → ℝ) {B : ℝ} (hb : ∀ i, ∑ j, |G i j| ≤ B) :
    x ⬝ᵥ (G *ᵥ x) ≤ B * ∑ i, (x i)^2 := by
  have he : (∑ i, ∑ j, |G i j| * x j ^ 2) = ∑ i, ∑ j, |G i j| * x i ^ 2 := by
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    rw [show G j i = G i j from congrFun (congrFun hs i) j]
  have h : (∑ i, ∑ j, |G i j| * x i ^ 2) ≤ B * ∑ i, (x i)^2 := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    rw [← Finset.sum_mul]
    exact mul_le_mul_of_nonneg_right (hb i) (sq_nonneg _)
  have hc : 2 * (x ⬝ᵥ (G *ᵥ x)) ≤ ∑ i, ∑ j, |G i j| * (x i^2 + x j^2) := by
    simp only [dotProduct, mulVec, Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    apply Finset.sum_le_sum
    intro j _
    exact gram_piece _ _ _
  simp only [mul_add, Finset.sum_add_distrib] at hc
  rw [he] at hc
  linarith

theorem stack_bound {m n : Type*} [Fintype m] [Fintype n] (A : Matrix m n ℝ)
    (x : n → ℝ) {B : ℝ} (hb : ∀ i, ∑ j, |(Aᵀ*A) i j| ≤ B) :
    ∑ i, (A.mulVec x i)^2 ≤ B * ∑ i, (x i)^2 := by
  have h := symmetric_rows (Aᵀ*A) (by simp) x hb
  rw [← mulVec_mulVec, dotProduct_mulVec, vecMul_transpose] at h
  simpa only [dotProduct, sq] using h

def MatrixBound (E Q : ℝ) : Prop :=
  ∃ (n m : ℕ) (H : Matrix (Fin n) (Fin n) ℝ) (v : Fin m → Fin n → ℝ),
    H.PosDef ∧ E = (∑ i, ∑ j, (v i j)^2) ∧ (∑ i, v i ⬝ᵥ (H *ᵥ v i)) ≤ Q

theorem MatrixBound.positive {E Q : ℝ} (h : MatrixBound E Q) :
    0 ≤ Q ∧ (0 < E → 0 < Q) := by
  obtain ⟨n,m,H,v,hpd,he,hq⟩ := h
  have hn : ∀ i ∈ Finset.univ, 0 ≤ v i ⬝ᵥ (H *ᵥ v i) :=
    fun i _ ↦ by simpa using hpd.posSemidef.dotProduct_mulVec_nonneg (v i)
  refine ⟨(Finset.sum_nonneg hn).trans hq, fun hpos ↦ ?_⟩
  have hv : ∃ i, v i ≠ 0 := by
    by_contra! hzero
    simp [hzero] at he
    exact hpos.ne' he
  obtain ⟨i, hi⟩ := hv
  apply lt_of_lt_of_le _ hq
  exact Finset.sum_pos' hn ⟨i, Finset.mem_univ _, by simpa using hpd.dotProduct_mulVec_pos hi⟩

theorem cholesky {n : Type*} [Fintype n] (L : Matrix n n ℝ)
    (hi : Function.Injective L.mulVec) : (Lᵀ * L).PosDef := by
  simpa using PosDef.conjTranspose_mul_self L hi

end ModeBounds
