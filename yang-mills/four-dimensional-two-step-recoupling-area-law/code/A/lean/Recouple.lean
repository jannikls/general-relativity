import Mathlib
open Real
noncomputable section
namespace YM
set_option maxHeartbeats 1500000

theorem shared_channel {l h r c L H R : ℝ} (hl : 0 ≤ l) (hr : 0 ≤ r)
    (lo : l ≤ L) (hi : h ≤ H) (near : r ≤ R) (cc : c^2 ≤ l*r) :
    l+h+2*c ≤ L+H+2*Real.sqrt (L*R) := by
  have t := mul_le_mul lo near hr (hl.trans lo)
  have hc : c ≤ Real.sqrt (L*R) :=
    (le_abs_self c).trans (by rw [← Real.sqrt_sq_eq_abs]; exact Real.sqrt_le_sqrt (cc.trans t))
  linarith

theorem parseval_block {ι : Type} (s : Finset ι) (x : ι → ℝ) (M E : ℝ)
    (hi : ∀ i ∈ s, |x i| ≤ M) (moment : ∑ i ∈ s, x i ^ 2 ≤ E) :
    ∑ i ∈ s, x i ^ 4 ≤ M^2*E := by
  refine le_trans ?_ (mul_le_mul_of_nonneg_left moment (sq_nonneg M))
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i h
  have a := pow_le_pow_left₀ (abs_nonneg _) (hi i h) 2
  rw [sq_abs] at a
  nlinarith [mul_le_mul_of_nonneg_right a (sq_nonneg (x i))]

theorem square_increment {a b d m : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hd : 0 ≤ d)
    (ua : a ≤ m) (ub : b ≤ m) (step : a ≤ b+d) :
    a^2 ≤ b^2 + 2*m*d := by
  nlinarith [mul_le_mul_of_nonneg_right step (add_nonneg ha hb),
    mul_le_mul_of_nonneg_right (add_le_add ua ub) hd]

theorem two_doublings {a b d m : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hd : 0 ≤ d) (ua : a ≤ m^2) (ub : b ≤ m^2) (hm : 0 ≤ m)
    (first : a ≤ b+2*m*d) : a^2 ≤ b^2 + 4*m^3*d := by
  have t := square_increment ha hb (show 0 ≤ 2*m*d by positivity) ua ub first
  linarith

theorem conditional_tail {c g a x y : ℝ} (ha : a ≤ g)
    (hy : 0 ≤ y-x) :
    c*a + x*g + (y-x)*a ≤ c*a + y*g := by
  linarith [mul_nonneg hy (sub_nonneg.mpr ha)]

theorem adjoint_minor {a b z p h : ℝ} (hz : 1 ≤ z) (_hp : 0 ≤ p)
    (_hh : 0 ≤ h) (d : (1+h)*z ≤ a) (e : |b| ≤ p*z)
    (guard : p^2 ≤ 1+h) : (1+h-p^2)^2 ≤ (z*a-b^2)^2 := by
  have hz0 : 0 ≤ z := by linarith
  have t := pow_le_pow_left₀ (abs_nonneg _) e 2
  rw [sq_abs] at t
  have g : 0 ≤ 1+h-p^2 := by linarith
  apply pow_le_pow_left₀ g
  linarith [mul_le_mul_of_nonneg_left d hz0, mul_nonneg g (show 0 ≤ z^2-1 by nlinarith)]

theorem page_variance {x y : ℝ} (moment : x^2 ≤ y) :
    (1+2*x+y) - (1+x)^2 = y-x^2 ∧ 0 ≤ y-x^2 := by
  exact ⟨by ring,sub_nonneg.mpr moment⟩

theorem page_third (x y z : ℝ) :
    (1+3*x+3*y+z)-3*(1+2*x+y)*(1+x)+2*(1+x)^3 = z-3*x*y+2*x^3 := by ring

theorem mass_budget {m i : ℝ} (h : 6000000000 ≤ i) (e : i ≤ 1000000000000*m) :
    6/1000 ≤ m := by linarith

theorem fourth_budget {N a b c d E H : ℝ} (hn : 0 ≤ N)
    (h1 : a ≤ E) (h2 : b ≤ E^2) (h3 : c ≤ E*H^2) (h4 : d ≤ H^4) :
    N^4+4*N^3*a+6*N^2*b+4*N*c+d ≤
    N^4+4*N^3*E+6*(N*E)^2+4*N*E*H^2+H^4 := by
  linarith [mul_le_mul_of_nonneg_left h1 (show 0 ≤ N^3 by positivity),
    mul_le_mul_of_nonneg_left h2 (sq_nonneg N), mul_le_mul_of_nonneg_left h3 hn]

theorem cubic_budget {c b d E H : ℝ} (he : 0 ≤ E) (hd : 0 ≤ d)
    (hcs : c^2 ≤ b*d) (h2 : b ≤ E^2) (h4 : d ≤ H^4) :
    c ≤ E*H^2 := by
  have t := mul_le_mul h2 h4 hd (sq_nonneg E)
  by_contra! h
  have hc := pow_lt_pow_left₀ h (by positivity) (show (2:ℕ) ≠ 0 by decide)
  linarith

end YM
