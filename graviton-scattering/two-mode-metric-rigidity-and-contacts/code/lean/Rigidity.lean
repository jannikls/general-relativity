import Mathlib.Basic.Complex.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

set_option maxHeartbeats 900000
namespace Rigidity

-- Rows of the Fourier operator, before imposing the two tunings.
def eJ (r n : ℚ) := 3*n*(-9*n^2+7*r^2)/(2*(n^2+r^2)^3)
def eS (r n : ℚ) := 2*n*(-3*n^2+r^2)/(n^2+r^2)^3
def oJ (r n : ℚ) := -3*(5*n^4-24*n^2*r^2+3*r^4)/(4*r*(n^2+r^2)^3)
def oS (r n : ℚ) := 2*n^2*(-n^2+3*r^2)/(r*(n^2+r^2)^3)

theorem four_samples :
    oJ 1 0 - 3/4*oS 1 0 = -9/4 ∧
    oJ 2 0 - 3/4*oS 2 0 = -9/32 ∧
    eJ 1 (1/2) - 3/4*eS 1 (1/2) = 216/125 ∧
    eJ 1 (1/3) - 3/4*eS 1 (1/3) = 243/125 ∧
    oJ 1 (1/2) - 3/4*oS 1 (1/2) = 63/125 := by
  norm_num [eJ,oJ,eS,oS]

theorem cubic_kernel (a b c d : ℝ)
    (t4 : 3*a + 4*c = 0)
    (n4 : 2*(3*a + 4*c) + 11*(3*b + 4*d) = 0)
    (t3 : -9/4*b = 0)
    (n3 : 216/125*a + 63/125*b = 0) :
    a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 := by
  refine ⟨?_,?_,?_,?_⟩
  all_goals linarith

theorem octic_det (X y a b c : ℝ) :
    (X + y*a)*(X + y*c) - (y*b/2)^2 =
    X^2 + (a+c)*X*y + (4*a*c-b^2)*y^2/4 := by ring

theorem rotation (X z y a b c : ℝ) :
    (X + y*a)*(X + y*c) - ((y*b/2)^2 + 4*z^2) =
    (X-2*z)*(X+2*z) + (a+c)*X*y + (4*a*c-b^2)*y^2/4 := by ring

theorem real_kernel (a b c : ℝ) (t : a+c = 0) (d : 4*a*c=b^2) :
    a = 0 ∧ b = 0 ∧ c = 0 := by
  have E : c = -a := by linarith
  rw [E] at d
  have A : a = 0 := by nlinarith [sq_nonneg b]
  have B : b = 0 := by nlinarith [sq_nonneg a]
  exact ⟨A,B, by linarith⟩

theorem chiral_iff (a b c : ℂ) :
    a+c = 0 ∧ 4*a*c=b^2 ↔ c = -a ∧ (b = 2*Complex.I*a ∨ b = -(2*Complex.I*a)) := by
  have H : (b - 2*Complex.I*a)*(b + 2*Complex.I*a) = b^2 + 4*a^2 := by
    calc
      _ = b^2 - 4*Complex.I^2*a^2 := by ring
      _ = _ := by rw [Complex.I_sq]; ring
  constructor
  · rintro ⟨h,k⟩
    have hc : c = -a := by linear_combination h
    rw [hc] at k
    have hh : (b - 2*Complex.I*a)*(b + 2*Complex.I*a) = 0 := by
      rw [H]; linear_combination -k
    rw [mul_eq_zero] at hh
    exact ⟨hc,hh.imp sub_eq_zero.mp eq_neg_of_add_eq_zero_left⟩
  · rintro ⟨rfl,h|h⟩
    · rw [h]; constructor
      · ring
      · linear_combination -4*a^2 * Complex.I_sq
    · rw [h]; constructor
      · ring
      · linear_combination -4*a^2 * Complex.I_sq

theorem sector_zero (e o u v : ℝ) (t : e+o + (e-o) = 0)
    (h : (e+o)*(e-o)-u^2-v^2 = 0) : e=0 ∧ o=0 ∧ u=0 ∧ v=0 := by
  have h0 : e=0 := by linarith
  rw [h0] at h
  refine ⟨h0,?_,?_,?_⟩
  all_goals nlinarith [sq_nonneg o, sq_nonneg u, sq_nonneg v]

-- A single insertion in a two-dimensional kernel starts with one factor of X.
theorem schur (X t a b c d : ℝ) :
    (X+t*a)*(X+t*d)-t*b*(t*c) = X^2+t*X*(a+d)+t^2*(a*d-b*c) := by ring

theorem allowed (a b c : ℕ) (wave : 0 < b) (data : 2*a + 4*b + c ≤ 4) :
    a=0 ∧ b=1 ∧ c=0 := by omega

theorem isolated (min w u v : ℕ) (low : min ≤ u) (low' : min ≤ v)
    (cut : w + 2 < 2*min) : w+2 < u+v := by omega

theorem single_y (n : ℕ) (p : Fin n → ℕ) (lo : ∀ i, 4 ≤ p i)
    (total : ∑ i, p i = 4) : n=1 := by
  have h := Finset.card_nsmul_le_sum Finset.univ p 4 (fun i _ => lo i)
  simp [total] at h
  have ne : n ≠ 0 := by
    intro E
    subst n
    simp at total
  omega

theorem pp_selection (n N s : ℕ) (varied : s ≤ 2)
    (budget : 2*(n-s) ≤ 2*s+N) : n ≤ 4+N/2 := by omega

theorem pp_strict (n N : ℕ) (budget : 2*(n-1) ≤ 2+N) : 2*n ≤ 4+N := by omega

theorem mixed_hard (z : ℕ) : 2 < 4+z := by omega

-- r is maximal dotted degree in the third leg of the eliminated polynomial.
theorem two_divisors (r : ℕ) (bound : (r+2)+(r+2) ≤ 4+r) : r = 0 := by omega

theorem pure_hard (n : ℕ) (h : 4 ≤ n) (brackets : 2*(n-1) ≤ 4) : False := by omega

theorem four_counts :
    (2*1+1, 2*1+1) = (3,3) ∧
    (2*(1+1+1)+1, 1) = (7,1) ∧
    (2*(2+1+1+1+2+1)+2+1, 2*(1+1)+2) = (19,6) ∧
    (2*(1+3+2+6+2+3+1+1+1)+2+1, 2*(2+1)+2) = (43,8) := by decide

-- Exact Gaussian shift. k = x - i y, c = sqrt(kappa), q scaled by 2 sqrt(2).
theorem shifted_growth (μ c B : ℝ) (nz : μ ≠ 0) (hc : 0 ≤ c) (hb : 0 ≤ B) :
    ∃ x y q : ℝ, 0 < x ∧ B < y ∧ B < |q| ∧
      μ*(x^3 - 3*x*y^2) + 2*x = q+c ∧
      μ*(y^3 - 3*x^2*y) - 2*y = c := by
  have hm := abs_pos.mpr nz
  obtain ⟨y,hy⟩ := exists_gt (max (max B 1) ((3*B+5*c+10+3*|μ|)/|μ|))
  have hy1 := (max_lt_iff.mp hy)
  have hyB := (max_lt_iff.mp hy1.1)
  have yp : 0 < y := by linarith [hyB.2]
  have big := (div_lt_iff₀ hm).mp hy1.2
  have large : 3*B+5*c+10+3*|μ| < y^2 * |μ| := by
    nlinarith [mul_le_mul_of_nonneg_right (show y ≤ y^2 by nlinarith [hyB.2]) hm.le]
  have hlow : 0 ≤ c/y := by positivity
  have hu : c/y ≤ c := (div_le_iff₀ yp).mpr (by nlinarith [hyB.2])
  have ht : 3 < y^2 - (2+c/y)/μ := by
    rcases lt_or_gt_of_ne nz with h|h
    · rw [abs_of_neg h] at large hm
      have hh : (2+c/y)/μ < y^2-3 := (div_lt_iff_of_neg h).mpr (by nlinarith)
      linarith
    · rw [abs_of_pos h] at large hm
      have hh : (2+c/y)/μ < y^2-3 := (div_lt_iff₀ h).mpr (by nlinarith)
      linarith
  let x := Real.sqrt ((y^2 - (2+c/y)/μ)/3)
  have xx : x^2 = (y^2 - (2+c/y)/μ)/3 := Real.sq_sqrt (by linarith)
  have xp : 1 < x := by nlinarith [show 0 ≤ x from Real.sqrt_nonneg _]
  have eq : μ*(y^2-3*x^2) = 2+c/y := by rw [xx]; field_simp; ring
  let k := μ*(x^2-3*y^2)+2
  have ke : 3*k = -8*μ*y^2+4-c/y := by dsimp [k]; linear_combination -eq
  refine ⟨x,y,x*k-c,by linarith,hyB.1,?_,?_,?_⟩
  · rcases lt_or_gt_of_ne nz with h|h
    · rw [abs_of_neg h] at large hm
      have kp : B+c < k := by nlinarith
      exact lt_of_lt_of_le (by nlinarith : B < x*k-c) (le_abs_self _)
    · rw [abs_of_pos h] at large hm
      have kn : k < -B-c := by nlinarith
      exact lt_of_lt_of_le (by nlinarith : B < -(x*k-c)) (neg_le_abs _)
  · dsimp [k]; ring
  · have eq' := (eq_div_iff yp.ne').mp (show μ*(y^2-3*x^2)-2 = c/y by linarith)
    linear_combination eq'

end Rigidity
#print axioms Rigidity.four_samples
#print axioms Rigidity.cubic_kernel
#print axioms Rigidity.octic_det
#print axioms Rigidity.rotation
#print axioms Rigidity.real_kernel
#print axioms Rigidity.chiral_iff
#print axioms Rigidity.sector_zero
#print axioms Rigidity.schur
#print axioms Rigidity.allowed
#print axioms Rigidity.isolated
#print axioms Rigidity.single_y
#print axioms Rigidity.pp_selection
#print axioms Rigidity.pp_strict
#print axioms Rigidity.mixed_hard
#print axioms Rigidity.two_divisors
#print axioms Rigidity.pure_hard
#print axioms Rigidity.four_counts
#print axioms Rigidity.shifted_growth
