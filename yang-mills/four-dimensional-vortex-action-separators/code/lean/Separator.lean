import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.Prod
import Mathlib.Tactic.Group
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

open Finset
namespace Wall
set_option maxHeartbeats 600000

-- The two shift permutations, valid on an arbitrary rectangular periodic plane.
theorem defect {ι : Type} [Fintype ι] (s t : Equiv.Perm ι) (a b w : ι → ℤˣ)
    (hw : ∏ i, w i = -1) :
    ∃ i, w i * a i * b (s i) * a (t i) * b i = -1 := by
  by_contra! h
  have he (i : ι) : w i * a i * b (s i) * a (t i) * b i = 1 :=
    (Int.units_eq_one_or _).resolve_right (h i)
  have he' := congrArg (fun f : ι → ℤˣ => ∏ i, f i) (funext he)
  simp only [prod_mul_distrib, Equiv.prod_comp, hw, prod_const_one] at he'
  have sqU (v : ℤˣ) : v * v = 1 := by
    rcases Int.units_eq_one_or v with hv|hv <;> simp [hv]
  have r : (-1 : ℤˣ) * (∏ i, a i) * (∏ i, b i) * (∏ i, a i) * (∏ i, b i) = -1 := by
    rw [mul_assoc (-1 : ℤˣ), mul_assoc (-1 : ℤˣ), mul_assoc (-1 : ℤˣ)]
    rw [show (∏ i, a i) * (∏ i, b i) * (∏ i, a i) * (∏ i, b i)
        = (∏ i, a i) * (∏ i, a i) * ((∏ i, b i) * (∏ i, b i)) by ac_rfl]
    rw [sqU, sqU, one_mul, mul_one]
  rw [r] at he'
  exact (by decide : (-1 : ℤˣ) ≠ 1) he'

theorem plane {ι : Type} [Fintype ι] (s t : Equiv.Perm ι) (a b w : ι → ℤˣ)
    (hw : ∏ i, w i = -1) (E : ι → ℝ) (c : ℝ) (pos : ∀ i, 0 ≤ E i)
    (cost : ∀ i, w i * a i * b (s i) * a (t i) * b i = -1 → c ≤ E i) :
    c ≤ ∑ i, E i := by
  obtain ⟨i, hi⟩ := defect s t a b w hw
  exact (cost i hi).trans (single_le_sum (f := E) (fun j _ => pos j) (mem_univ i))

theorem stack (N : ℕ) (E : Fin N × Fin N → ℝ) (c : ℝ) (cost : ∀ i, c ≤ E i) :
    c * (N : ℝ)^2 ≤ ∑ i, E i := by
  have h := sum_le_sum (s := (univ : Finset (Fin N × Fin N))) (fun i _ => cost i)
  simpa [sq, mul_comm, mul_assoc] using h

-- For two rounded unit quaternions the imaginary dot is controlled by Cauchy.
theorem pair (a b d : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (ha' : a ≤ 1) (hb' : b ≤ 1)
    (ht : 1 ≤ a^2+b^2) (hd : d^2 ≤ (1-a^2)*(1-b^2)) :
    1 - (a*b-d) ≤ (1-a^2)+(1-b^2) := by
  have e : 0 ≤ (1-a^2-b^2+a*b)^2 - (1-a^2)*(1-b^2) := by
    have m : (1-a^2-b^2+a*b)^2 - (1-a^2)*(1-b^2) =
        (a^2+b^2-1)*(a-b)^2 := by ring
    rw [m]; exact mul_nonneg (by linarith) (sq_nonneg _)
  have y : 0 ≤ 1-a^2-b^2+a*b := by
    nlinarith [mul_nonneg (sub_nonneg.mpr ha') (sub_nonneg.mpr hb')]
  nlinarith

theorem higgs (κ p t : ℝ) (hk : 0 < κ) (hp : 0 ≤ p) (ht : 0 ≤ t)
    (h : 1 ≤ t ∨ 2 ≤ p + 2*t) :
    2 * min 1 κ ≤ p + κ * (2*t) := by
  have h1 := min_le_left (1 : ℝ) κ
  have h2 := min_le_right (1 : ℝ) κ
  have h3 : 0 ≤ min 1 κ := le_min (by norm_num) hk.le
  rcases h with z|z
  · nlinarith
  · nlinarith [mul_le_mul_of_nonneg_left z h3]

-- Generic bi-invariant chord distance and quantitative conjugation estimate.
section
variable {G : Type} [Group G]
def loop (a b c d : G) := c⁻¹ * d⁻¹ * a * b
theorem splitLoop (s a b c d u v w z : G) (hs : ∀ x, s*x=x*s) :
    s * loop (a*u) (b*v) (c*w) (d*z) =
    (w⁻¹ * (c⁻¹ * z⁻¹ * c)) * (s * loop a b c d) * (b⁻¹ * u * b * v) := by
  rw [← mul_assoc _ s, ← hs]
  unfold loop
  group

theorem transplant (D : G → G → ℝ) (C : ℝ)
    (triangle : ∀ x y z, D x z ≤ D x y + D y z)
    (left : ∀ a x y, D (a*x) (a*y) = D x y)
    (right : ∀ a x y, D (x*a) (y*a) = D x y)
    (comm : ∀ a b x, D (a⁻¹*x*a) (b⁻¹*x*b) ≤ C*D a b*D x 1)
    (s t a b c d A B F H u v w z : G)
    (hs : ∀ x, s*x=x*s) (ht : ∀ x, t*x=x*t) (flat : t*loop A B F H = 1)
    (inv : D z⁻¹ 1 = D z 1) :
    D (s * loop (a*u) (b*v) (c*w) (d*z)) 1 ≤ D (s*loop a b c d) 1 +
    D (t * loop (A*u) (B*v) (F*w) (H*z)) 1 + C*D c F*D z 1 + C*D b B*D u 1 := by
  rw [splitLoop _ _ _ _ _ _ _ _ _ hs, splitLoop _ _ _ _ _ _ _ _ _ ht, flat, mul_one]
  let X := w⁻¹ * (c⁻¹*z⁻¹*c)
  let Y := b⁻¹*u*b*v
  let X' := w⁻¹ * (F⁻¹*z⁻¹*F)
  let Y' := B⁻¹*u*B*v
  let V := s*loop a b c d
  have h0 := triangle (X*V*Y) (X*Y) 1
  have h1 := triangle (X*Y) (X'*Y) 1
  have h2 := triangle (X'*Y) (X'*Y') 1
  have h3 : D (X*V*Y) (X*Y) = D V 1 := by
    rw [right, show D (X*V) X = D V 1 by simpa using left X V 1]
  rw [h3] at h0
  rw [right] at h1
  rw [left] at h2
  have hx : D X X' ≤ C*D c F*D z 1 := by
    unfold X X'; rw [left, ← inv]; apply comm
  have hy : D Y Y' ≤ C*D b B*D u 1 := by
    unfold Y Y'; rw [right]; apply comm
  change D (X*V*Y) 1 ≤ D V 1 + D (X'*Y') 1 + _ + _
  linarith
end

theorem pressure (b N L C a e : ℝ) (hN : 0 ≤ N) (hL : 0 < L)
    (ha : 0 < a) (hb : C*N^4*L ≤ b) (hc : e+5 ≤ (4/5)*C*a) :
    5*N^4 ≤ (4/5)*b*(a/L) - e*N^4 := by
  rw [← mul_div_assoc, le_sub_iff_add_le, le_div_iff₀ hL]
  nlinarith only [mul_le_mul_of_nonneg_right hc (mul_nonneg (pow_nonneg hN 4) hL.le),
    mul_le_mul_of_nonneg_right hb ha.le]

theorem pressure2 : (154/10 : ℝ)*(13/3)^2 + 5 ≤ (4/5)*625000*(59/100000) := by norm_num
theorem pressure3 : (68 : ℝ)*(15/2)^2 + 5 ≤ (4/5)*14500000*(34/100000) := by norm_num

theorem budget (x y : ℝ) (hx : x ≤ 9.87617) (hy : y ≤ 4.38754) :
    x < 9.88 ∧ y < 4.40 := by constructor <;> linarith

-- A four-dimensional action bound after link costs are rounded on every plane.
theorem frameStack {ι : Type} [Fintype ι] (N : ℕ) (s t : Equiv.Perm ι)
    (a b w : Fin N × Fin N → ι → ℤˣ) (p l : Fin N × Fin N → ι → ℝ)
    (κ : ℝ) (hk : 0 < κ) (hw : ∀ j, ∏ i, w j i = -1)
    (hp : ∀ j i, 0 ≤ p j i) (hl : ∀ j i, 0 ≤ l j i)
    (bad : ∀ j i, w j i*a j i*b j (s i)*a j (t i)*b j i = -1 →
      1 ≤ l j i ∨ 2 ≤ p j i+2*l j i) :
    2*min 1 κ * (N : ℝ)^2 ≤ ∑ j, ∑ i, (p j i + κ*(2*l j i)) := by
  apply stack
  intro j
  apply plane s t (a j) (b j) (w j) (hw j)
  · intro i
    exact add_nonneg (hp j i) (mul_nonneg hk.le (mul_nonneg (by norm_num) (hl j i)))
  · intro i h
    exact higgs κ _ _ hk (hp j i) (hl j i) (bad j i h)

theorem discreteStack {ι : Type} [Fintype ι] (N : ℕ) (s t : Equiv.Perm ι)
    (a b w : Fin N × Fin N → ι → ℤˣ) (hw : ∀ j, ∏ i, w j i = -1) :
    2*(N : ℝ)^2 ≤ ∑ j, ∑ i,
      (if w j i*a j i*b j (s i)*a j (t i)*b j i = -1 then (2 : ℝ) else 0) := by
  apply stack
  intro j
  apply plane s t (a j) (b j) (w j) (hw j)
  · intro i; split <;> norm_num
  · intro i h; simp [h]

end Wall
#print axioms Wall.discreteStack
#print axioms Wall.frameStack
#print axioms Wall.defect
#print axioms Wall.plane
#print axioms Wall.stack
#print axioms Wall.pair
#print axioms Wall.higgs
#print axioms Wall.splitLoop
#print axioms Wall.transplant
#print axioms Wall.pressure
#print axioms Wall.pressure2
#print axioms Wall.pressure3
#print axioms Wall.budget
