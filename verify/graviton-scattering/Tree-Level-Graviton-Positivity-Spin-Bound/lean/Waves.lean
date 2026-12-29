import Tensor
namespace Cert
def dy (v : ℤ) : P → ℤ → P
| [], _ => []
| a::p, c => (a*c)::dy v p (v*c)
def diag (v : ℤ) : M → P
| [] => []
| a::p => plus (dy v a 1) (0::diag v p)
def price (b : ℤ) (p : M) := mp [[b]] p
def spin (j : ℕ) : ℤ := (j:ℤ)*(j+1)
def finite (p : M) (T : ℤ) (j : ℕ) := test 24 (diag (spin j-T) p)
def four (p : M) (T b : ℤ) := test 24 (plus [b-1,1] (diag (20-T) p))

def batch (p : M) (T : ℤ) (lo step : ℕ) : ℕ → Bool
| 0 => true
| n+1 => finite p T (lo+step*n) && batch p T lo step n

noncomputable section
theorem edy (x : ℝ) (v : ℤ) (p : P) (c : ℤ) :
    ev x (dy v p c) = c * ev (v*x) p := by
  induction p generalizing c with
  | nil => simp [ev,dy]
  | cons a p ih => simp only [dy,ev,Int.cast_mul,ih]; ring

theorem ediag (x : ℝ) (v : ℤ) (p : M) :
    ev x (diag v p) = me x (v*x) p := by
  induction p with
  | nil => simp [ev,me,diag]
  | cons a p ih => simp [diag,ep,edy,ev,ih,me]

theorem eprice (x y : ℝ) (b : ℤ) (p : M) :
    me x y (price b p) = b + me x y p := by simp [price,emp,me,ev]

def At (p : M) (T : ℤ) (j : ℕ) :=
  ∀ x, 0 < x → x ≤ 1 → 0 ≤ me x ((QG.cas j - T)*x) p

theorem atFinite (p : M) (T : ℤ) (j : ℕ) (h : finite p T j = true) : At p T j := by
  intro x hx hu
  simpa [ediag, spin, QG.cas] using sound _ _ h hx.le hu

theorem atFour (p : M) (T b : ℤ) (h : four p T b = true)
    (x : ℝ) (hx : 0 < x) (hu : x < 1) :
    0 < (b:ℝ) + me x ((QG.cas 4 - T)*x) p := by
  have hh := sound _ _ h hx.le hu.le
  norm_num [ep,ev,ediag,QG.cas] at hh ⊢
  linarith

theorem atBatch (p : M) (T : ℤ) (lo step n : ℕ) (h : batch p T lo step n = true) :
    ∀ i, i < n → At p T (lo+step*i) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [batch,Bool.and_eq_true] at h
    intro i hi
    rcases (Nat.lt_succ_iff.mp hi).eq_or_lt with he|hl
    · exact he.symm ▸ atFinite _ _ _ h.1
    exact ih h.2 i hl

theorem atTail (p : M) (J : ℕ) (h : OK p) (j : ℕ) (hj : J ≤ j) :
    At p (spin J) j := by
  intro x hx hu
  apply h _ _ hx hu
  apply mul_nonneg _ hx.le
  apply sub_nonneg.mpr
  simp only [spin,Int.cast_mul,Int.cast_add,Int.cast_natCast,Int.cast_one,QG.cas]
  gcongr
end
end Cert
