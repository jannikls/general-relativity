import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
namespace Cls

/-! ### 1. Bubble chains -/
/-- half-angle factorisation (with `x_i² - x_j² = X_i² - X_j² = e_j - e_i` the left side is `(R_i+R_j)² - (e_i-e_j)²`) -/
theorem half_angle (xi xj Xi Xj : ℂ) :
    (xi*Xi + xj*Xj)^2 - (xi^2 - xj^2)*(Xi^2 - Xj^2) = (xi*Xj + xj*Xi)^2 := by ring
/-- two rods: the potential on null infinity is a sum of exact (genus-0) pieces -/
theorem two_rod_exact (x y z : ℂ) (hx : x ≠ 0) (hy : y ≠ 0) (hz : z ≠ 0) :
    (x+y)*(y+z)*(z+x)/(8*(x*y*z)) = 1/4 + ((x^2+y^2)/(x*y) + (y^2+z^2)/(y*z) + (z^2+x^2)/(z*x))/8 := by
  field_simp; ring
/-- three rods on distinct circles: numerator of the potential on null infinity. Divided by `16abcd`, the two terms
`a²c² + b²d²` give the piece with all four square roots (elliptic), every other term has at most two -/
theorem three_rod_component (a b c d : ℂ) :
    (a+b)*(b+c)*(c+d)*(d+a) = (a^2*c^2 + b^2*d^2) + 2*(a*b*c*d) + a*b*(c^2+d^2) + c*d*(a^2+b^2) + a*c*(b^2+d^2)
      + b*d*(a^2+c^2) + b*c*(a^2+d^2) + a*d*(b^2+c^2) := by ring
/-- cut weight of one pair of rods -/
theorem cut_pair (f p q r s : ℝ) :
    -f*(1-q*s)/2 + f*(1-q*r)/2 + f*(1-p*s)/2 - f*(1-p*r)/2 = f/2*((q-p)*(s-r)) := by ring
/-- the obstruction: if the infinity values are a pure pair function then there are at most three rod ends -/
theorem at_most_three (n : ℕ) (c : Fin n → Fin n → ℝ) (hn : 0 < n) (hd : ∀ j, c j j = 0)
    (row : ∀ j, ∑ k, c j k = 1/2) (pos : ∀ j k, j ≠ k → 0 ≤ 4*c j k - 1) : n ≤ 3 := by
  let j : Fin n := ⟨0, hn⟩
  have h1 : ∑ k ∈ Finset.univ.erase j, (1/4:ℝ) ≤ ∑ k ∈ Finset.univ.erase j, c j k :=
    Finset.sum_le_sum (fun k hk => by have := pos j k (Finset.ne_of_mem_erase hk).symm; linarith)
  have h2 : ∑ k ∈ Finset.univ.erase j, c j k = 1/2 := by
    have := Finset.add_sum_erase Finset.univ (c j) (Finset.mem_univ j)
    rw [hd j, zero_add] at this; rw [this]; exact row j
  rw [h2, Finset.sum_const, Finset.card_erase_of_mem (Finset.mem_univ j), Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at h1
  have h3 : ((n-1 : ℕ):ℝ) ≤ 2 := by linarith
  have h4 : n - 1 ≤ 2 := by exact_mod_cast h3
  omega
/-- last step for odd `m`: `f(s) = -f(-s)` around the middle branch point kills both Frobenius coefficients -/
theorem odd_kills (A B L₁ L₂ : ℂ) (h12 : L₁ ≠ L₂)
    (h1 : A*L₁ + B = -(A*(L₁ - Complex.I*Real.pi) + B)) (h2 : A*L₂ + B = -(A*(L₂ - Complex.I*Real.pi) + B)) : A = 0 ∧ B = 0 := by
  have h : A*(L₁-L₂) = 0 := by linear_combination (h1 - h2)/2
  have hA : A = 0 := (mul_eq_zero.mp h).resolve_right (sub_ne_zero.mpr h12)
  subst hA; exact ⟨rfl, by linear_combination h1/2⟩

/-! ### 2. Two centres. `D = d/M`, `p` fixes the mass ratio -/
noncomputable def F (D p : ℝ) : ℝ := 27*(7*D-16)*(4+D)*p^2*(p-2/3*(1-2*D)) + 3*(44*D^4+140*D^3-159*D^2+320*D-64)*p
    + 2*D*(16*D^4+112*D^3+105*D^2+91*D-26)
noncomputable def k2 (D p : ℝ) : ℝ := D*(4+D)*p*F D p/486
/-- `m₁m₂/M²` -/
noncomputable def mr (D p : ℝ) : ℝ := p*(3*p+2*D-1)*(4+D)/(9*D)

/-- where one constituent mass vanishes -/
theorem k2_massless (D : ℝ) : k2 D ((1-2*D)/3) = D^3*(4+D)^2*(1-2*D)/27 := by unfold k2 F; ring

/-- positivity for `D ≤ 1/2` -/
theorem F_pos_small (D p : ℝ) (hD : 0 < D) (hD2 : D ≤ 1/2) (hp : 0 < p) (hs : 0 ≤ 3*p+2*D-1)
    (hm : 4*(4+D)*p*(3*p+2*D-1) ≤ 9*D) : 0 < F D p := by
  obtain ⟨s, rfl⟩ : ∃ s, p = (1-2*D)/3 + s := ⟨p-(1-2*D)/3, by ring⟩
  have hs' : 0 ≤ s := by linarith
  have e : F D ((1-2*D)/3+s) = 54*D^2*(4+D) + 6*D*(26+69*D+60*D^2+8*D^3)*s - 27*(16-7*D)*(4+D)*(s*(s*((1-2*D)/3+s))) := by unfold F; ring
  have b1 : (4+D)*(s*((1-2*D)/3+s)) ≤ 3*D/4 := by nlinarith
  have b2 : 27*(16-7*D)*(4+D)*(s*(s*((1-2*D)/3+s))) ≤ 81/4*D*(16-7*D)*s := by
    have : 0 ≤ 27*(16-7*D)*s := by apply mul_nonneg <;> nlinarith
    calc _ = 27*(16-7*D)*s*((4+D)*(s*((1-2*D)/3+s))) := by ring
      _ ≤ 27*(16-7*D)*s*(3*D/4) := mul_le_mul_of_nonneg_left b1 this
      _ = _ := by ring
  have b3 : 4*(4+D)*(1-2*D)*s ≤ 9*D := by nlinarith [mul_nonneg hs' hs', mul_nonneg (mul_nonneg hs' hs') hD.le]
  have key : 0 < 54*D*(4+D) + 6*(26+69*D+60*D^2+8*D^3)*s - 81/4*(16-7*D)*s := by
    by_cases hc : 0 ≤ 168 - 2223/4*D
    · have hh : 0 < 1 - 2*D := by nlinarith
      have h4 : 0 < 4*(4+D)*(1-2*D) := by positivity
      have : 0 < 4*(4+D)*(1-2*D)*(54*D*(4+D) + 6*(26+69*D+60*D^2+8*D^3)*s - 81/4*(16-7*D)*s) := by
        have e2 : 4*(4+D)*(1-2*D)*(54*D*(4+D) + 6*(26+69*D+60*D^2+8*D^3)*s - 81/4*(16-7*D)*s)
          = 4*(4+D)*(1-2*D)*(54*D*(4+D)) + (4*(4+D)*(1-2*D)*s)*(360*D^2+48*D^3) - (4*(4+D)*(1-2*D)*s)*(168-2223/4*D) := by ring
        have h5 : (4*(4+D)*(1-2*D)*s)*(168-2223/4*D) ≤ 9*D*(168-2223/4*D) := mul_le_mul_of_nonneg_right b3 hc
        have h6 : 0 ≤ (4*(4+D)*(1-2*D)*s)*(360*D^2+48*D^3) := by positivity
        have hD3 : D ≤ 56/183 := by linarith
        have h7 : 0 < 4*(4+D)*(1-2*D)*(54*D*(4+D)) - 9*D*(168-2223/4*D) := by
          have : 4*(4+D)*(1-2*D)*(54*D*(4+D)) - 9*D*(168-2223/4*D) = D*(1944 - 729/4*D - 3240*D^2 - 432*D^3) := by ring
          rw [this]; apply mul_pos hD; nlinarith [mul_pos hD hD, mul_pos (mul_pos hD hD) hD]
        rw [e2]; linarith
      exact (pos_iff_pos_of_mul_pos this).mp h4
    · push Not at hc
      have : 0 ≤ (6*(26+69*D+60*D^2+8*D^3) - 81/4*(16-7*D))*s := by
        apply mul_nonneg _ hs'; nlinarith [mul_pos hD hD, mul_pos (mul_pos hD hD) hD]
      have : 0 < 54*D*(4+D) := by positivity
      nlinarith
  rw [e]; nlinarith [mul_pos hD key]

/-- positivity for `D ≥ 1/2` -/
theorem F_pos_large (D p : ℝ) (hD : 1/2 ≤ D) (hp : 0 < p) (hm : 4*(4+D)*p*(3*p+2*D-1) ≤ 9*D) : 0 < F D p := by
  have hD0 : 0 < D := by linarith
  have hA : 0 < 16*D^4+112*D^3+105*D^2+91*D-26 := by nlinarith [pow_pos hD0 4, pow_pos hD0 3, pow_pos hD0 2]
  by_cases h : 16 ≤ 7*D
  · have hB : 0 < 44*D^4+140*D^3-159*D^2+320*D-64 := by nlinarith [pow_pos hD0 4, mul_nonneg (sq_nonneg D) (by linarith : (0:ℝ) ≤ 140*D-159)]
    have t1 : 0 ≤ 27*(7*D-16)*(4+D)*p^2*(p-2/3*(1-2*D)) := by
      have : 0 ≤ p-2/3*(1-2*D) := by linarith
      have : 0 ≤ 7*D-16 := by linarith
      positivity
    unfold F; nlinarith [mul_pos hB hp, mul_pos hD0 hA]
  · push Not at h
    have hg : 0 ≤ (2*D-1)/3 := by linarith
    have a1 : (4+D)*(p*(p+(2*D-1)/3)) ≤ 3*D/4 := by nlinarith
    have a2 : (4+D)*p^2 ≤ 3*D/4 := by nlinarith [mul_nonneg (mul_nonneg hp.le hg) (by linarith : (0:ℝ) ≤ 4+D)]
    have hc : 0 < 27*(16-7*D) := by linarith
    have b1 : 27*(16-7*D)*p*((4+D)*(p*(p+(2*D-1)/3))) ≤ 27*(16-7*D)*p*(3*D/4) := mul_le_mul_of_nonneg_left a1 (by positivity)
    have b2 : 27*(16-7*D)*((2*D-1)/3)*((4+D)*p^2) ≤ 27*(16-7*D)*((2*D-1)/3)*(3*D/4) := mul_le_mul_of_nonneg_left a2 (by positivity)
    have e : F D p = -(27*(16-7*D)*p*((4+D)*(p*(p+(2*D-1)/3)))) - 27*(16-7*D)*((2*D-1)/3)*((4+D)*p^2)
      + 3*(44*D^4+140*D^3-159*D^2+320*D-64)*p + 2*D*(16*D^4+112*D^3+105*D^2+91*D-26) := by unfold F; ring
    have c1 : 0 < 3*(44*D^4+140*D^3-159*D^2+320*D-64) - 27*(16-7*D)*(3*D/4) := by
      have e1 : 3*(44*D^4+140*D^3-159*D^2+320*D-64) - 27*(16-7*D)*(3*D/4) = 132*D^4+420*D^3-1341/4*D^2+636*D-192 := by ring
      rw [e1]; nlinarith [pow_pos hD0 4, pow_pos hD0 3, mul_nonneg hD0.le (sq_nonneg (D-1/2)), sq_nonneg (D-1)]
    have c2 : 0 < 2*D*(16*D^4+112*D^3+105*D^2+91*D-26) - 27*(16-7*D)*((2*D-1)/3)*(3*D/4) := by
      have e2 : 2*D*(16*D^4+112*D^3+105*D^2+91*D-26) - 27*(16-7*D)*((2*D-1)/3)*(3*D/4)
        = D*(32*D^4+224*D^3+609/2*D^2-325/4*D+56) := by ring
      rw [e2]; apply mul_pos hD0; nlinarith [pow_pos hD0 4, pow_pos hD0 3, sq_nonneg (D-1/2)]
    rw [e]; nlinarith [mul_pos c1 hp]

/-- **Both constituent masses `≥ 0`: `k₂ > 0` at every separation.** -/
theorem k2_pos (D p : ℝ) (hD : 0 < D) (hp : 0 < p) (h0 : 0 ≤ mr D p) (h1 : mr D p ≤ 1/4) : 0 < k2 D p := by
  have h4 : 0 < 4 + D := by linarith
  have hs : 0 ≤ 3*p+2*D-1 := by
    unfold mr at h0; by_contra hc; push Not at hc
    have : p*(3*p+2*D-1)*(4+D)/(9*D) < 0 := div_neg_of_neg_of_pos (mul_neg_of_neg_of_pos (mul_neg_of_pos_of_neg hp hc) h4) (by positivity)
    linarith
  have hm : 4*(4+D)*p*(3*p+2*D-1) ≤ 9*D := by
    unfold mr at h1; rw [div_le_iff₀ (by positivity)] at h1; nlinarith
  have hF : 0 < F D p := by
    rcases le_total D (1/2) with h | h
    · exact F_pos_small D p hD h hp hs hm
    · exact F_pos_large D p h hp hm
  unfold k2; positivity
/-- equal masses in the parametrisation `D = 16X/((3-X)(1-3X))` -/
theorem k2_equal (X : ℝ) (h0 : 0 < X) (h1 : X < 1/3) :
    0 < -2048*X^3*(42*X^4-45*X^3+90*X^2-37*X-6)/(3*(X-3)^4*(3*X-1)^6) := by
  have a : X - 3 ≠ 0 := by intro h; linarith
  have b : 3*X - 1 ≠ 0 := by intro h; linarith
  have c : 42*X^4-45*X^3+90*X^2-37*X-6 < 0 := by nlinarith [pow_pos h0 3, pow_pos h0 2, mul_pos (pow_pos h0 3) (by linarith : (0:ℝ) < 45-42*X), mul_pos h0 (by linarith : (0:ℝ) < 37-90*X)]
  apply div_pos _ (by positivity)
  nlinarith [pow_pos h0 3, mul_neg_of_pos_of_neg (pow_pos h0 3) c]
/-- the separation map of the equal-mass branch is strictly increasing on `(0,1/3)` -/
theorem sep_mono (X Y : ℝ) (h0 : 0 < X) (hXY : X < Y) (h1 : Y < 1/3) : 16*X/((3-X)*(1-3*X)) < 16*Y/((3-Y)*(1-3*Y)) := by
  have a : 0 < (3-X)*(1-3*X) := mul_pos (by linarith) (by linarith)
  have b : 0 < (3-Y)*(1-3*Y) := mul_pos (by linarith) (by linarith)
  rw [div_lt_div_iff₀ a b]
  nlinarith [mul_pos (sub_pos.mpr hXY) (by nlinarith : (0:ℝ) < 1 - X*Y)]
/-- a regular solution with one negative constituent mass and `k₂ < 0` -/
theorem k2_neg_example : k2 (1/10) (1/10) < 0 ∧ mr (1/10) (1/10) < 0 := by unfold k2 F mr; norm_num
/-- the two-centre quartic invariant in prolate coordinates (`d = 1`, `u = 2/(x+y)`, `v = 2/(x-y)`, `e = E - 8n²`) -/
theorem quartic_form (x y m1 m2 n E : ℝ) (h1 : x+y ≠ 0) (h2 : x-y ≠ 0) :
    (x^2-y^2)*(1 + 4*m1*(2/(x+y)) + 4*m2*(2/(x-y)) + (E-8*n^2)*(2/(x+y))*(2/(x-y)) + 8*n^2*(2/(x+y))*(2/(x-y))*(2/(x+y)+2/(x-y))
      - 4*n^2*((2/(x+y))^2+(2/(x-y))^2+(2/(x+y))^2*(2/(x-y))^2))
    = (x^2-y^2) + 8*((m1+m2)*x+(m2-m1)*y) + 4*E - 64*n^2*(x-1)^2/((x+y)*(x-y)) := by field_simp; ring
/-- regularity: `e^{-4U} - ω²/ρ² > 0` (no curvature singularity, no closed timelike curves). `k = 0` for non-negative
constituent masses, `k = |m₁|` if one of them is negative -/
theorem regular_of (x y M δ n E k : ℝ) (hx : 1 ≤ x) (hy : y^2 < 1) (hM : 0 < M) (hk : 0 ≤ k) (hδ : |δ| ≤ M + 2*k)
    (hE : 4*k ≤ E - 16*n^2) :
    0 < (x^2-y^2) + 8*(M*x+δ*y) + 4*E - 64*n^2*(x-1)^2/(x^2-y^2) - 16*n^2*(1-y^2)*(x-1)/((x+1)*(x^2-y^2)) := by
  have hq : 0 < x^2-y^2 := by nlinarith
  have hx1 : 0 < x+1 := by linarith
  have hy1 : |y| ≤ 1 := by rw [abs_le]; constructor <;> nlinarith
  have h1 : -(2*k) ≤ M*x+δ*y := by
    have : |δ*y| ≤ (M+2*k)*1 := by rw [abs_mul]; exact mul_le_mul hδ hy1 (abs_nonneg _) (by linarith)
    have := (abs_le.mp this).1; nlinarith
  have h2 : 64*n^2*(x-1)^2/(x^2-y^2) + 16*n^2*(1-y^2)*(x-1)/((x+1)*(x^2-y^2)) ≤ 64*n^2 := by
    rw [div_add_div _ _ hq.ne' (by positivity), div_le_iff₀ (by positivity)]
    have e : 64*n^2*(x^2-y^2)*((x+1)*(x^2-y^2)) - (64*n^2*(x-1)^2*((x+1)*(x^2-y^2)) + (x^2-y^2)*(16*n^2*(1-y^2)*(x-1)))
       = 16*n^2*(x^2-y^2)*(8*(x^2-1) + (1-y^2)*(3*x+5)) := by ring
    have : 0 ≤ 16*n^2*(x^2-y^2)*(8*(x^2-1) + (1-y^2)*(3*x+5)) := by
      apply mul_nonneg (by positivity); nlinarith [mul_pos (sub_pos.mpr hy) (by linarith : (0:ℝ) < 3*x+5)]
    linarith
  linarith
/-! ### 3. Gravity on the double bubble (rods `[-1,0]`, `[0,1]`), coordinates `t = t₁ > 1`, `s = t₂ < -1` -/
/-- the flip `t₁ ↔ t₂` inverts both circle radii -/
theorem flip_circle (t s : ℝ) (h1 : t+1 ≠ 0) (h2 : t ≠ 0) (h3 : s+1 ≠ 0) (h4 : s ≠ 0) :
    ((-1-s)*t/((t+1)*(-s))) * ((-1-t)*s/((s+1)*(-t))) = 1 := by field_simp; ring
/-- diagonal `(2,2)` tide of the kind `u₁ - u₂`: numerators over `(t-s)^4` -/
def p11 (t s : ℚ) : ℚ := (-s^2-s^3-t*s+t*s^2+2*t^2+t^2*s+3*t^2*s^2-t^3-3*t^3*s)/3
def p22 (t s : ℚ) : ℚ := (-2*s^2-s^3+t*s+t*s^2+3*t*s^3+t^2+t^2*s-3*t^2*s^2-t^3)/3
def pff (t s : ℚ) : ℚ := (-4*s^2-2*s^3+s^4+2*t*s^2+2*t*s^3+4*t^2+2*t^2*s-2*t^3-2*t^3*s-t^4)/6
def py1 (t s : ℚ) : ℚ := (-s^2+s^3+8*t*s-t*s^2-3*t*s^3-t^2-t^2*s-6*t^2*s^2+t^3-3*t^3*s+6*t^3*s^3)/6
def py2 (t s : ℚ) : ℚ := (s^2+s^3-8*t*s-t*s^2+3*t*s^3+t^2-t^2*s+6*t^2*s^2+t^3+3*t^3*s-6*t^3*s^3)/6
/-- both rods stay smooth -/
theorem rods_smooth (t s : ℚ) : p11 1 s = py2 1 s ∧ p22 t (-1) = py1 t (-1) := by
  unfold p11 p22 py1 py2; constructor <;> ring
/-- exact flip parity: the tide carries no tail -/
theorem tide_parity (t s : ℚ) : py1 t s = py1 s t ∧ py2 t s = py2 s t ∧ 
    p11 t s + py1 t s + py2 t s = -(p22 s t + py1 s t + py2 s t) ∧ pff t s + py1 t s + py2 t s = -(pff s t + py1 s t + py2 s t) := by
  unfold p11 p22 pff py1 py2; refine ⟨?_, ?_, ?_, ?_⟩ <;> ring
/-- in-plane source cancels along the lapse direction `(1,-1/3,-1/3)` -/
theorem lapse_direction (a b n : ℝ) : a*(-n/3) + b*(-n/3) + (a+b)*(n + -n/3 + -n/3) = 0 := by ring
end Cls
#print axioms Cls.half_angle
#print axioms Cls.two_rod_exact
#print axioms Cls.three_rod_component
#print axioms Cls.cut_pair
#print axioms Cls.at_most_three
#print axioms Cls.odd_kills
#print axioms Cls.k2_massless
#print axioms Cls.F_pos_small
#print axioms Cls.F_pos_large
#print axioms Cls.k2_pos
#print axioms Cls.k2_equal
#print axioms Cls.sep_mono
#print axioms Cls.k2_neg_example
#print axioms Cls.quartic_form
#print axioms Cls.regular_of
#print axioms Cls.flip_circle
#print axioms Cls.rods_smooth
#print axioms Cls.tide_parity
#print axioms Cls.lapse_direction
