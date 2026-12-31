import Mathlib.LinearAlgebra.Matrix.Rank

/-!
The left witness is stored by rows, the screen by columns.
All integer products are verified by the kernel. No executable oracle.
-/

namespace W16
abbrev Grid := List (List ℤ)
abbrev Square (F : Type) (n : ℕ) := Matrix (Fin n) (Fin n) F

def entry (g : Grid) (i j : ℕ) : ℤ := (g.getD i []).getD j 0

def inner (u v : Grid) (i j : ℕ) : ℕ → ℤ
  | 0 => 0
  | k+1 => inner u v i j k + entry u i k * entry v j k

def valid (n : ℕ) (u v : Grid) (d : ℤ) : Bool :=
  (d != 0) && (List.range n).all fun i =>
    (List.range n).all fun j => inner u v i j n == (if i == j then d else 0)

variable {n : ℕ} {u v : Grid} {d : ℤ}

theorem scalar_ne (h : valid n u v d = true) : d ≠ 0 := by
  simpa using (Bool.and_eq_true_iff.mp h).1

theorem inner_eq (h : valid n u v d = true) (i j : Fin n) :
    inner u v i.val j.val n = if i = j then d else 0 := by
  have p := List.all_eq_true.mp (Bool.and_eq_true_iff.mp h).2 i.val (List.mem_range.mpr i.isLt)
  have q := List.all_eq_true.mp p j.val (List.mem_range.mpr j.isLt)
  simpa [Fin.ext_iff] using q

variable (F : Type) [Field F] [CharZero F]

def left (n : ℕ) (u : Grid) : Square F n :=
  Matrix.of fun i j => (entry u i.val j.val : F)

def screen (n : ℕ) (v : Grid) : Square F n :=
  Matrix.of fun i j => (entry v j.val i.val : F)

omit [CharZero F] in
theorem inner_cast (u v : Grid) (i j n : ℕ) :
    (inner u v i j n : F) =
      ∑ k : Fin n, (entry u i k.val : F) * (entry v j k.val : F) := by
  induction n with
  | zero => simp [inner]
  | succ n ih =>
    rw [Fin.sum_univ_castSucc, inner, Int.cast_add, Int.cast_mul, ih]
    rfl

omit [CharZero F] in
theorem checked_product (h : valid n u v d = true) :
    left F n u * screen F n v = (d : F) • (1 : Square F n) := by
  ext i j
  rw [Matrix.mul_apply]
  change (∑ k : Fin n, (entry u i.val k.val : F) * (entry v j.val k.val : F)) = _
  rw [← inner_cast, inner_eq h i j, Matrix.smul_apply, Matrix.one_apply]
  split <;> simp

theorem left_inverse (h : valid n u v d = true) :
    ((d : F)⁻¹ • left F n u) * screen F n v = 1 := by
  rw [Matrix.smul_mul, checked_product F h, inv_smul_smul₀]
  exact Int.cast_ne_zero.mpr (scalar_ne h)

theorem checked_rank (h : valid n u v d = true) :
    (screen F n v).rank = n := by
  have p := Matrix.rank_mul_le_right ((d : F)⁻¹ • left F n u) (screen F n v)
  rw [left_inverse F h, Matrix.rank_one, Fintype.card_fin] at p
  exact Nat.le_antisymm (by simpa using (screen F n v).rank_le_card_width) p

theorem recover (h : valid n u v d = true) (x : Fin n → F) :
    ((d : F)⁻¹ • left F n u).mulVec ((screen F n v).mulVec x) = x := by
  rw [Matrix.mulVec_mulVec, left_inverse F h, Matrix.one_mulVec]

theorem checked_injective (h : valid n u v d = true) :
    Function.Injective (screen F n v).mulVec :=
  Function.LeftInverse.injective (recover F h)

theorem checked_kernel (h : valid n u v d = true) (x : Fin n → F)
    (hx : (screen F n v).mulVec x = 0) : x = 0 :=
  checked_injective F h (hx.trans (Matrix.mulVec_zero _).symm)

theorem checked_independent (h : valid n u v d = true) :
    LinearIndependent F (screen F n v).col :=
  Matrix.mulVec_injective_iff.mp (checked_injective F h)

end W16
