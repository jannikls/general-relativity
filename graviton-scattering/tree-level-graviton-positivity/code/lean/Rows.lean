import Waves
namespace Cert
open QG
def mono : P → M
| [] => []
| a::p => [a]::(mono p).map (fun r => 0::r)
def expand : M → M
| [] => []
| a::p => mp (mono a) ([]::expand p)
def negM (p : M) := p.map (times (-1))
def equal (p q : M) := (mp p (negM q)).all (fun r => r.all (fun a => a == 0))

def jp (T : ℤ) (e : ℕ) : ℕ → P
| 0 => [1]
| k+1 => let q := jp T e k; plus (0::q) (times (T-spin (e+k)) q)
def jc (T : ℤ) (n e k : ℕ) :=
  times (((n.factorial / k.factorial : ℕ) : ℤ)^2) (jp T e k)
def ordA (T : ℤ) (n d i : ℕ) : ℕ → P
| 0 => []
| k+1 => plus (ordA T n d i k)
    (times ((-1:ℤ)^(d-k) * Nat.choose (d-k) i) (jc T n 0 k))
def ord (T : ℤ) (n : ℕ) (B : Bool) (i j : ℕ) :=
  if B then jc T n 4 j else ordA T n (i+j) i (j+1)
def dr (T : ℤ) (n : ℕ) (B : Bool) (i j : ℕ) :=
  plus (ord T n B i j) (times (-1) (ord T n B j i))
def block (T : ℤ) (n : ℕ) (B : Bool) (d : ℕ) : ℕ → P → P
| _, [] => []
| i, a::p => plus (times a (dr T n B i (d-i))) (block T n B d (i+1) p)
def matrix (T : ℤ) (n : ℕ) (B : Bool) : ℕ → M → M
| _, [] => []
| d, a::p => block T n B d 0 a :: matrix T n B (d+1) p
def good (T : ℤ) (n : ℕ) (B : Bool) (c p : M) :=
  equal (expand p) ([] :: matrix T n B 1 c)

noncomputable section
theorem emono (x z : ℝ) (p : P) : me x z (mono p) = ev (z*x) p := by
  have H (q : M) : me x z (q.map (fun r => 0::r)) = z * me x z q := by
    induction q with
    | nil => simp [me]
    | cons a q ih => simp only [List.map_cons,me,ev,Int.cast_zero,ih]; ring
  induction p with
  | nil => simp [mono,me,ev]
  | cons a p ih => simp only [mono,me,H,ih,ev]; ring

theorem eexpand (x z : ℝ) (p : M) : me x z (expand p) = me x (z*x) p := by
  induction p with
  | nil => simp [expand,me]
  | cons a p ih => simp [expand,emp,emono,me,ev,ih]

theorem eeq {p q : M} (h : equal p q = true) (x z : ℝ) : me x z p = me x z q := by
  have e (r : P) (hr : r.all (fun a => a == 0) = true) : ev z r = 0 := by
    induction r with
    | nil => simp [ev]
    | cons a r ih =>
      simp only [List.all_cons,Bool.and_eq_true,beq_iff_eq] at hr
      simp [ev,hr.1,ih hr.2]
  have zero (r : M) (hr : r.all (fun s => s.all (fun a => a == 0)) = true) :
      me x z r = 0 := by
    induction r with
    | nil => simp [me]
    | cons a r ih =>
      rw [List.all_cons,Bool.and_eq_true] at hr
      simp [me,e _ hr.1,ih hr.2]
  have ne : me x z (negM q) = -me x z q := by
    unfold negM
    clear h
    induction q with
    | nil => simp [me]
    | cons a q ih => simp only [List.map_cons,me,et,ih,Int.cast_neg,Int.cast_one]; ring
  have hh := zero _ h
  rw [emp, ne] at hh
  linarith

theorem ejp (T : ℤ) (e k : ℕ) (L : ℝ) :
    ev (L-T) (jp T e k) =
    ∏ r ∈ Finset.range k, (L - (e + r : ℝ)*(e + r + 1)) := by
  induction k with
  | zero => simp [jp,ev]
  | succ k ih =>
    rw [jp,ep,et,ev,ih,Finset.prod_range_succ]
    simp only [spin,Int.cast_sub,Int.cast_mul,Int.cast_natCast,Nat.cast_add,
      Int.cast_add,Int.cast_one,Int.cast_zero]
    ring

theorem ejc (T : ℤ) (n e k : ℕ) (L : ℝ) (h : k ≤ n) :
    ev (L-T) (jc T n e k) = (n.factorial:ℝ)^2 * jac L e k := by
  simp only [jc,et,ejp,Int.cast_pow,Int.cast_natCast,jac,
    Nat.cast_div (Nat.factorial_dvd_factorial h) (by positivity : (k.factorial:ℝ) ≠ 0)]
  ring

theorem eord (T : ℤ) (n : ℕ) (B : Bool) (i j : ℕ) (L : ℝ) (h : j ≤ n) :
    ev (L-T) (ord T n B i j) = (n.factorial:ℝ)^2 * ordered B L i j := by
  cases B with
  | true => exact ejc _ _ _ _ _ h
  | false =>
    have H (m : ℕ) (hm : m ≤ n+1) :
        ev (L-T) (ordA T n (i+j) i m) = (n.factorial:ℝ)^2 *
        ∑ k ∈ Finset.range m, (-1 : ℝ)^(i+j-k) * Nat.choose (i+j-k) i * jac L 0 k := by
      induction m with
      | zero => simp [ordA,ev]
      | succ k ih =>
        rw [ordA,ep,et,ejc _ _ _ _ _ (by omega),ih (by omega),Finset.sum_range_succ]
        push_cast
        ring
    exact H (j+1) (by omega)

theorem edr (T : ℤ) (n : ℕ) (B : Bool) (i j : ℕ) (L x : ℝ) (hi : i ≤ n) (hj : j ≤ n) :
    x^(i+j) * ev (L-T) (dr T n B i j) = (n.factorial:ℝ)^2 * diff i j B L x := by
  rw [dr,ep,et,eord _ _ _ _ _ _ hj,eord _ _ _ _ _ _ hi,diff]
  push_cast
  ring
end
end Cert
