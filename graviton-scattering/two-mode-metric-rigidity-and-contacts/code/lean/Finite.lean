import Mathlib.Analysis.Complex.Polynomial.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

open Polynomial
namespace FiniteOrder
-- For a normalized finite scalar factor, every nonconstant coefficient,
-- however high its index, forces at least one root different from zero.
theorem nonzero_frequency (q : ℂ[X]) (k : ℕ) (hk : k > 0)
    (constant : q.eval 0 = 1) (higher : q.coeff k ≠ 0) :
    ∃ z : ℂ, z ≠ 0 ∧ q.eval z = 0 := by
  have pos := lt_of_lt_of_le hk (le_natDegree_of_ne_zero higher)
  obtain ⟨z,hz⟩ := Complex.exists_root (natDegree_pos_iff_degree_pos.mp pos)
  change q.eval z = 0 at hz
  refine ⟨z,?_,hz⟩
  rintro rfl
  exact one_ne_zero (constant.symm.trans hz)

-- Time derivatives of the scalar Ricci operator flank the middle operator.
theorem two_sided_order (a b c : ℕ) (ha : a = 2) (hc : c = 2)
    (bound : a + b + c ≤ 4) : b = 0 := by omega

-- Single insertion on each shifted Einstein root, for U box^j U + V box^j V.
theorem tower (j : ℕ) (k α κ : ℝ) (hk : k ≠ 0) (ha : α ≠ 0) (hw : κ ≠ 0) :
    κ^2*k^4*(2*α*k)^j ≠ 0 ∧ κ^2*k^4*(-2*α*k)^j ≠ 0 := by
  constructor <;> exact mul_ne_zero (mul_ne_zero (pow_ne_zero _ hw) (pow_ne_zero _ hk))
    (pow_ne_zero _ (mul_ne_zero (mul_ne_zero (by norm_num) ha) hk))

theorem tower_weights (w : ℕ) (even : 2 ∣ w) (lo : 8 ≤ w) :
    ∃ j : ℕ, w = 8+2*j ∧ 4+j > 2 := by
  refine ⟨(w-8)/2,?_⟩
  omega

theorem rotating_trace (z a b c : ℝ) (nonzero : z ≠ 0)
    (root : (2*z)^2*(a+c)+b*0=0) : a+c=0 := by
  rw [mul_zero,add_zero] at root
  exact (mul_eq_zero.mp root).resolve_left (pow_ne_zero _ (mul_ne_zero (by norm_num) nonzero))

-- Bilinear orthogonal polarization map. d is its mixed matrix entry.
theorem transformed (a b c x y : ℝ) :
    let p := a*x^2-b*x*y+c*y^2
    let q := a*y^2+b*x*y+c*x^2
    let d := (a-c)*x*y + b*(x^2-y^2)/2
    p+q = (a+c)*(x^2+y^2) ∧
    p*q-d^2 = (a*c-b^2/4)*(x^2+y^2)^2 := by
  dsimp
  constructor <;> ring

-- A scalar wave with a nonzero transverse Gaussian shift.
theorem gaussian_real_q (s y μ c Q : ℝ)
    (re : μ*(s^3-3*s*y^2)+2*s=Q+c)
    (im : μ*(y^3-3*s^2*y)-2*y=c) :
    let k : ℂ := s-Complex.I*y
    (μ:ℂ)*k^3+2*k=(Q:ℂ)+c*(1+Complex.I) := by
  dsimp
  have hr := congrArg (fun r : ℝ => (r : ℂ)) re
  have hi := congrArg (fun r : ℝ => (r : ℂ)) im
  simp only [Complex.ofReal_add, Complex.ofReal_mul, Complex.ofReal_sub,
    Complex.ofReal_pow, Complex.ofReal_ofNat] at hr hi
  have ic : Complex.I^3 = -Complex.I := by rw [pow_succ,Complex.I_sq]; ring
  linear_combination hr + Complex.I * hi - (μ:ℂ)*(y:ℂ)^3 * ic +
    3*(μ:ℂ)*s*(y:ℂ)^2 * Complex.I_sq
end FiniteOrder
#print axioms FiniteOrder.nonzero_frequency
#print axioms FiniteOrder.two_sided_order
#print axioms FiniteOrder.tower
#print axioms FiniteOrder.tower_weights
#print axioms FiniteOrder.rotating_trace
#print axioms FiniteOrder.transformed
#print axioms FiniteOrder.gaussian_real_q
