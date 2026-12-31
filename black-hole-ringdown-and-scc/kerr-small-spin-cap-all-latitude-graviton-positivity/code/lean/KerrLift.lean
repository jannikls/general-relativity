import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic
open Real Finset
namespace KerrLift

-- 1 absorbed one-dimensional Sobolev inequality: G^4 <= n (K n + G) forces G to be small compared with n
theorem sobolev_absorb (G K n : ℝ) (hK : 0 ≤ K) (hn : 0 ≤ n) (h : G^4 ≤ n*(K*n+G)) :
    G ≤ 1/50*((K+1)*n) + 9 := by
  by_contra hc
  have hc := not_le.mp hc
  set N := (K+1)*n with hN
  have hN0 : 0 ≤ N := by positivity
  have hG : 9 < G := by linarith
  have h1 : N < 50*(G-9) := by linarith
  have h2 : (K+1)^2*(n*(K*n+G)) = K*N^2 + (K+1)*(N*G) := by rw [hN]; ring
  have h3 : K*N^2 ≤ (K+1)^2*(N^2/4) := by nlinarith [mul_nonneg (sq_nonneg (K-1)) (sq_nonneg N)]
  have hNG : 0 ≤ N*G := by positivity
  have h4 : (K+1)*(N*G) ≤ (K+1)^2*(N*G) := by nlinarith [mul_nonneg (mul_nonneg hK (by linarith : 0 ≤ K+1)) hNG]
  have h5 : (K+1)^2*G^4 ≤ (K+1)^2*(N^2/4+N*G) := by
    have := mul_le_mul_of_nonneg_left h (sq_nonneg (K+1)); linarith
  have h6 : G^4 ≤ N^2/4+N*G := le_of_mul_le_mul_left h5 (by positivity)
  have h7 : N^2 ≤ (50*(G-9))^2 := pow_le_pow_left₀ hN0 h1.le 2
  have h8 : N*G ≤ 50*(G-9)*G := mul_le_mul_of_nonneg_right h1.le (by linarith)
  have h9 : G^4 - (625*(G-9)^2+50*(G-9)*G) = (G^2-25*(G-9))*(G^2+25*(G-9)) - 50*(G-9)*G := by ring
  have h10 : 0 < G^2-25*(G-9) := by nlinarith [sq_nonneg (G-25/2)]
  have h11 : (G^2-25*(G-9))*G^2 ≤ (G^2-25*(G-9))*(G^2+25*(G-9)) :=
    mul_le_mul_of_nonneg_left (by linarith) h10.le
  have h12 : 0 < G*(G*(G^2-25*G+175)+450) := by
    have : 0 < G^2-25*G+175 := by nlinarith [sq_nonneg (G-25/2)]
    positivity
  have h13 : (G^2-25*(G-9))*G^2 - 50*(G-9)*G = G*(G*(G^2-25*G+175)+450) := by ring
  nlinarith
-- 2 form norm of the Green function, no 1/y^2 any more
theorem form_norm_sharp (G K n N : ℝ) (hK : 0 ≤ K) (hn : 0 ≤ n) (h : G^4 ≤ n*(K*n+G)) (hN : N ≤ K*n+G) :
    N ≤ 102/100*((K+1)*n) + 9 := by
  have := sobolev_absorb G K n hK hn h
  nlinarith
-- 3 optimal contour height: exp(2 x^2) >= 2 e x^2 , equality at x^2 = 1/2
theorem contour_opt (x : ℝ) : 2*exp 1*x^2 ≤ (exp (x^2))^2 := by
  have h := add_one_le_exp (2*x^2-1)
  have h2 : (exp (x^2))^2 = exp (2*x^2-1)*exp 1 := by rw [sq, ← exp_add, ← exp_add]; congr 1; ring
  rw [h2]; nlinarith [exp_pos 1]
theorem contour_attained (x : ℝ) (hx : x^2 = 1/2) : (exp (x^2))^2 = 2*exp 1*x^2 := by                 -- 4
  rw [hx, sq, ← exp_add]; norm_num; ring
-- 5 Poisson tail split: local mass over y plus y/d^2 times total mass
theorem poisson_split {ι : Type*} (s : Finset ι) (E w : ι → ℝ) (c y d : ℝ) (hy : 0 < y) (hd : 0 < d) (hw : ∀ i, 0 ≤ w i) :
    ∑ i ∈ s, w i*(y/((E i-c)^2+y^2)) ≤ 1/y*(∑ i ∈ s with |E i-c| < d, w i) + y/d^2*∑ i ∈ s, w i := by
  rw [Finset.sum_filter, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum; intro i _
  have h0 := hw i
  have hp : 0 < (E i-c)^2+y^2 := by positivity
  split_ifs with h
  · have h1 : y/((E i-c)^2+y^2) ≤ 1/y := by
      rw [div_le_div_iff₀ hp hy]; nlinarith [sq_nonneg (E i-c)]
    have h2 : 0 ≤ y/d^2*w i := by positivity
    nlinarith [mul_le_mul_of_nonneg_left h1 h0]
  · have h1 : d^2 ≤ (E i-c)^2 := by
      rw [← sq_abs (E i-c)]; exact pow_le_pow_left₀ hd.le (not_lt.mp h) 2
    have h2 : y/((E i-c)^2+y^2) ≤ y/d^2 := div_le_div_of_nonneg_left hy.le (by positivity) (by nlinarith [sq_nonneg y])
    nlinarith [mul_le_mul_of_nonneg_left h2 h0]
-- 6 forbidden region: the form density is (V+Y)/(V-E) times the coercive part
theorem forbidden_ratio (V E Y : ℝ) (h : E < V) : (V+Y)/(V-E) = 1 + (Y+E)/(V-E) := by
  have : V-E ≠ 0 := by linarith
  field_simp; ring
-- 7 Agmon absorption with phi'^2 <= 4/5 (V-E)
theorem agmon_absorb (V E f u : ℝ) (h : f^2 ≤ 4/5*(V-E)) : 1/5*(V-E)*u^2 ≤ (V-E)*u^2 - f^2*u^2 := by
  nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg u)]
-- 8 coercivity shift 51, direct chart p <= 24
theorem coercive_direct (v P : ℝ) (hv : 0 ≤ v) (hP : P ≤ 222/100) : (v^4+1)/2 ≤ v^4 - 8*P*v - 16 + 51 := by
  have h : 0 ≤ (v-21/10)^2*(v^2+2*(21/10)*v+3*(21/10)^2) := by positivity
  nlinarith [mul_le_mul_of_nonneg_right hP hv]
-- 9 shift 33, chart 3.56 <= xi <= 100
theorem coercive_mid (v P : ℝ) (hv : 0 ≤ v) (hP : P ≤ 34/25) : (v^4+1)/2 ≤ v^4 - 8*P*v - 16 + 33 := by
  have h : 0 ≤ (v-44/25)^2*(v^2+2*(44/25)*v+3*(44/25)^2) := by positivity
  nlinarith [mul_le_mul_of_nonneg_right hP hv]
-- 10 shift 20, chart xi >= 100
theorem coercive_far (v P : ℝ) (hv : 0 ≤ v) (hP : P ≤ 47/100) : (v^4+1)/2 ≤ v^4 - 8*P*v - 16 + 20 := by
  have h : 0 ≤ (v-2469/2000)^2*(v^2+2*(2469/2000)*v+3*(2469/2000)^2) := by positivity
  nlinarith [mul_le_mul_of_nonneg_right hP hv]
-- 11 every cell with xi >= 100 has p <= 0.048, hence P = p^{1/4} <= 0.47
theorem far_cells (P : ℝ) (h : P^4 ≤ 48/1000) : P ≤ 47/100 := by
  by_contra hc
  have := pow_lt_pow_left₀ (not_le.mp hc) (by norm_num) (by norm_num : (4:ℕ) ≠ 0)
  norm_num at this h; linarith
-- 12 Liouville coordinate X = sin(a s)/a : the metric factor is exactly quadratic in a
theorem sec_identity (a ph : ℝ) (ha : a ≠ 0) (hc : cos ph ≠ 0) :
    (sin ph/a)^2/cos ph = (1/cos ph - cos ph)/a^2 := by
  have := sin_sq_add_cos_sq ph
  field_simp; linarith
-- 13 tangential matching in s^2 leaves an exact square
theorem even_match (S S0 : ℝ) : S^2 - (S0^2 + 2*S0*(S-S0)) = (S-S0)^2 := by ring
-- 14 the square is controlled by the classical variable w = (p^2 S - k)/r at both wells
theorem even_match_well (p r k w S S0 dl : ℝ) (hp : p ≠ 0) (hS : r*w = p^2*S - k) (h0 : r*dl = p^2*S0 - k) :
    (S-S0)^2 = r^2*(w-dl)^2/p^4 := by
  have h : S-S0 = r*(w-dl)/p^2 := by field_simp; linarith
  rw [h]; field_simp
-- 15 credit tolerance: an amplitude error x costs at most 9.2 x of credit while the amplitude is at most 4.6
theorem credit_tolerance (s x : ℝ) (hs : s ≤ 46/10) (hx : 0 ≤ x) : s^2 - 92/10*x ≤ (s-x)^2 := by
  nlinarith [sq_nonneg x, mul_le_mul_of_nonneg_right hs hx]
-- 16 the certified loss is monotone in the amplitude, so capping the credit is harmless
theorem credit_monotone (s0 se x : ℝ) (h0 : x ≤ s0) (hx : |se - s0| ≤ x) : (s0-x)^2 ≤ se^2 := by
  have := (abs_le.mp hx).1
  exact pow_le_pow_left₀ (by linarith) (by linarith) 2
-- 17 deformation parameter times radial momentum
theorem eps_p (a d s p : ℝ) (hs : s ≠ 0) (hd : d ≠ 0) (hd1 : 1+d ≠ 0) (ha : a^2 = 1-d^2) (hp : p = 2*(1-d)*s/d) :
    1/s*p = 2*a^2/((1+d)*d) := by
  rw [ha, hp]; field_simp; ring
-- 18 eps p <= 1.001 a^2
theorem eps_p_bound (a d : ℝ) (h0 : 0 < d) (ha : a^2 = 1-d^2) (h : a^2 ≤ 1/10^6) : 2*a^2/((1+d)*d) ≤ 1001/1000*a^2 := by
  have h1 : 1 - 1/10^6 ≤ d := by nlinarith
  rw [div_le_iff₀ (by positivity)]
  have h2 : 2 ≤ 1001/1000*((1+d)*d) := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right h2 (sq_nonneg a)]

-- 19 removing a helicity slope l by a shift of the root: the price is a constant and a quadratic term, both kept
theorem helicity_shift (dl b r q l : ℝ) (hb : b ≠ 0) :
    (dl+2*b*q+r*q^2)^2 + l*q
      = (dl+l/(4*b)+2*b*q+r*q^2)^2 - 2*(l/(4*b))*dl - (l/(4*b))^2 - 2*(l/(4*b))*r*q^2 := by
  field_simp; ring

noncomputable def a0 : ℝ := 1/10^8
theorem a0_pos : 0 < a0 := by unfold a0; positivity                                                -- 19
theorem lift_factor : a0 = 50000000*(2/10^16) := by unfold a0; norm_num                             -- 20
-- 21 range of eps on the rows (b >= .005, xi <= 10^6) for the power-series lemma
theorem eps_rows (a p : ℝ) (h : 0 ≤ a) (ha : a ≤ a0) (hp : 5/1000/10^6 ≤ p) : 1001/1000*a^2/p ≤ 1/10^7 := by
  unfold a0 at ha
  have h1 : a^2 ≤ (1/10^8)^2 := pow_le_pow_left₀ h ha 2
  rw [div_le_iff₀ (by linarith)]; linarith
-- 22 range of eps where the inherited Volterra constant is used (p >= .00185)
theorem eps_volterra (a p : ℝ) (h : 0 ≤ a) (ha : a ≤ a0) (hp : 185/100000 ≤ p) : 1001/1000*a^2/p ≤ 1/10^13 := by
  unfold a0 at ha
  have h1 : a^2 ≤ (1/10^8)^2 := pow_le_pow_left₀ h ha 2
  rw [div_le_iff₀ (by linarith)]; linarith
-- 23 range of eps in the outer region (table used for b >= .11)
theorem eps_outer (a b : ℝ) (ha : a ≤ a0) (hb : 11/100 ≤ b) : 1001/1000*a/b ≤ 1/10^7 := by
  unfold a0 at ha
  rw [div_le_iff₀ (by linarith)]; linarith
-- 24, 25 repaired minorant f' = max(f,-L): still above the row function, and no larger jumps
theorem minorant_ge (f L : ℝ) : f ≤ max f (-L) := le_max_left _ _
theorem minorant_jumps (f g L M : ℝ) (h : L ≤ M) : |max f (-L) - max g (-M)| ≤ max |f - g| (M - L) := by
  have h1 := abs_max_sub_max_le_max f (-L) g (-M)
  have h2 : |-L - -M| = M - L := by rw [show -L - -M = M - L by ring]; exact abs_of_nonneg (by linarith)
  rwa [h2] at h1
-- 26 a jump never costs more than the larger of the two masses
theorem two_mass (m1 m2 M : ℝ) (h1 : 0 ≤ m1) (h2 : 0 ≤ m2) (h3 : m1 ≤ M) (h4 : m2 ≤ M) : |m1 - m2| ≤ M := by
  rw [abs_le]; constructor <;> linarith
-- 27 cell alternative: forfeit the limit gain and charge the finite loss once
theorem forfeit (E G L A : ℝ) (hE : -A ≤ E) (hL : 0 ≤ L) : (G - L) - (G + A) ≤ E := by linarith
-- 28 frequencies below 10^6
theorem low_frequency (a : ℝ) (h : 0 ≤ a) (ha : a ≤ a0) :
    a^3*(10/(8*π^3))*(64*(10^6)^3/3+1000*10^6) ≤ 1/10^6 := by
  unfold a0 at ha
  have h1 : a^3 ≤ (1/10^8)^3 := pow_le_pow_left₀ h ha 3
  have h2 : (27:ℝ) ≤ π^3 := by
    have := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 3) pi_gt_three.le 3; linarith
  have h3 : 10/(8*π^3) ≤ 10/(8*27) := div_le_div_of_nonneg_left (by norm_num) (by norm_num) (by linarith)
  have h4 : a^3*(10/(8*π^3)) ≤ (1/10^8)^3*(10/(8*27)) := mul_le_mul h1 h3 (by positivity) (by positivity)
  linarith
-- 29 the four charts cover the whole latitude range
theorem charts_cover (a x : ℝ) (ha : 0 < a) :
    x ≤ 36/10*a ∨ (356/100*a ≤ x ∧ x ≤ 100*a) ∨ (100*a ≤ x ∧ x ≤ 10^6*a) ∨ 10^6*a ≤ x := by
  rcases le_total x (36/10*a) with h | h
  · exact Or.inl h
  rcases le_total x (100*a) with h2 | h2
  · exact Or.inr (Or.inl ⟨by linarith, h2⟩)
  rcases le_total x (10^6*a) with h3 | h3
  · exact Or.inr (Or.inr (Or.inl ⟨h2, h3⟩))
  · exact Or.inr (Or.inr (Or.inr h3))

end KerrLift
