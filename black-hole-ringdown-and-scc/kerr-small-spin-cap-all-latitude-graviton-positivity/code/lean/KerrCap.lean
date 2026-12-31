import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.Floor.Ring
import Mathlib.Order.Interval.Finset.Basic
import Mathlib.Data.Int.Interval
import Mathlib.Tactic
open Real Finset
namespace KerrCap

-- 1 trace identity for the finite-spin kernel, Rc = 1+n
theorem trace_identity (Rc q r : ℝ) (hr : 1 - r ≠ 0) :
    (-(Rc*(1-q)*(1-r)+q+r) + q*r + r)/(1-r) = Rc*(q-1) - q := by
  field_simp; ring
-- 2 thermal subtraction in the same variables
theorem kernel_occupation (t n q : ℝ) (hq : q - 1 ≠ 0) :
    t*(n - 1/(q-1)) = t/(q-1)*((1+n)*(q-1) - q) := by
  field_simp; ring
-- 3 kernel in terms of the initial amplitude W = |S(0)|^2
theorem kernel_amplitude (t n q W : ℝ) (hq : q - 1 ≠ 0) (hq0 : q ≠ 0) (hW : W = t*(1+t^2)*(1+n)) :
    t*(n - 1/(q-1)) = W/(1+t^2) - t/(1 - 1/q) := by
  have h1 : (1+t^2) ≠ 0 := by positivity
  have h2 : 1 - 1/q ≠ 0 := by
    intro h; apply hq; field_simp at h; linarith
  subst hW; field_simp; ring
-- 4 both horizon exponents combine to the frequency only
theorem horizon_exponents (w t : ℝ) : exp (2*π*t) * exp (-(2*(π*(4*w+t)))) = exp (-(8*π*w)) := by
  rw [← exp_add]; congr 1; ring
-- 5 trace of a unimodular frame matrix with largest singular value s <= S
theorem trace_bound (T s S : ℝ) (hs : 1 ≤ s) (hS : s ≤ S) (hT : T ≤ s + 1/s) : T ≤ S + 1/S := by
  have h0 : 0 < s := by linarith
  have h1 : 0 < S := by linarith
  have : S + 1/S - (s + 1/s) = (S-s)*(s*S-1)/(s*S) := by field_simp; ring
  have h2 : 0 ≤ (S-s)*(s*S-1)/(s*S) := by
    apply div_nonneg _ (by positivity)
    exact mul_nonneg (by linarith) (by nlinarith)
  linarith
-- 7 x/(e^x-1) <= (1+x) e^{-x}
theorem bose_upper (x : ℝ) (hx : 0 < x) : x/(exp x - 1) ≤ (1+x)*exp (-x) := by
  have h1 := add_one_lt_exp hx.ne'
  have h2 : 0 < exp x - 1 := by linarith
  rw [div_le_iff₀ h2, exp_neg]
  have h3 := exp_pos x
  have : (1+x)*(exp x)⁻¹*(exp x - 1) = (1+x) - (1+x)/exp x := by field_simp
  rw [this]
  have : (1+x)/exp x ≤ 1 := by rw [div_le_one h3]; linarith
  linarith
-- 8 repaired thermal bound with constant 10, both signs of t
theorem thermal_ten (t v : ℝ) (h0 : 0 ≤ v) (h6 : v ≤ 6) :
    |t|/(exp (2*π*|t|) - 1) ≤ 10*exp (-(v*t))/(2*π) := by
  have hp := pi_gt_d4
  have hpi : 0 < 2*π := by positivity
  rcases eq_or_ne t 0 with rfl | ht
  · simp; positivity
  set u := |t| with hu
  have hu0 : 0 < u := abs_pos.mpr ht
  have hb := bose_upper (2*π*u) (by positivity)
  have e1 : u/(exp (2*π*u) - 1) = (2*π*u/(exp (2*π*u) - 1))/(2*π) := by field_simp
  rw [e1]; apply div_le_div_of_nonneg_right _ hpi.le
  refine hb.trans ?_
  have hc : 0 < 2*π-6 := by linarith
  have g1 : (2*π-6)*u*exp 1 ≤ exp ((2*π-6)*u) := by
    have h := add_one_le_exp ((2*π-6)*u - 1)
    have h2 : exp ((2*π-6)*u) = exp ((2*π-6)*u-1)*exp 1 := by rw [← exp_add]; congr 1; ring
    rw [h2]; exact mul_le_mul_of_nonneg_right (by linarith) (exp_pos 1).le
  have g2 : 1 ≤ exp ((2*π-6)*u) := one_le_exp (by positivity)
  have he := exp_one_gt_d9
  have g3 : 2*π ≤ 9*((2*π-6)*exp 1) := by nlinarith
  have g4 : 1 + 2*π*u ≤ 10*exp ((2*π-6)*u) := by nlinarith
  have g5 : exp ((2*π-6)*u)*exp (-(2*π*u)) = exp (-(6*u)) := by rw [← exp_add]; congr 1; ring
  have g6 : exp (-(6*u)) ≤ exp (-(v*t)) := by
    apply exp_le_exp.mpr
    have : v*t ≤ v*u := mul_le_mul_of_nonneg_left (le_abs_self t) h0
    nlinarith
  calc (1+2*π*u)*exp (-(2*π*u)) ≤ 10*exp ((2*π-6)*u)*exp (-(2*π*u)) :=
        mul_le_mul_of_nonneg_right g4 (exp_pos _).le
    _ = 10*exp (-(6*u)) := by rw [mul_assoc, g5]
    _ ≤ 10*exp (-(v*t)) := by linarith
-- 9 the proposed constant 6 is false: explicit counterexample t = 3
theorem thermal_six_false : 6*exp (-(6*3))/(2*π) < 3/(exp (2*π*3) - 1) := by
  have hp := pi_gt_three
  have h1 : 1 < exp (2*π*3) := one_lt_exp_iff.mpr (by positivity)
  rw [div_lt_div_iff₀ (by positivity) (by linarith)]
  have h2 : exp (2*π*3) = exp (6*3)*exp (2*π*3-18) := by rw [← exp_add]; congr 1; ring
  have h3 : exp (2*π*3-18) < 2.7182818286 :=
    (exp_lt_exp.mpr (by have := pi_lt_d2; linarith)).trans exp_one_lt_d9
  have h4 : exp (-(6*3:ℝ))*exp (6*3) = 1 := by rw [← exp_add]; norm_num
  have h5 := exp_pos (-(6*3:ℝ))
  rw [h2]
  nlinarith [mul_pos h5 (exp_pos (6*3:ℝ))]
-- 10 linear tilt traded against the angular potential, y = d (T-t)
theorem tilt_trade (T t L a d : ℝ) (ha : a ≠ 0) (hd : d ≠ 0) :
    2*L*(T-t) - L^2*a^2/d^2 ≤ (d*(T-t))^2/a^2 := by
  have h : (d*(T-t))^2/a^2 - (2*L*(T-t) - L^2*a^2/d^2) = (d*(T-t)/a - L*a/d)^2 := by field_simp; ring
  nlinarith [sq_nonneg (d*(T-t)/a - L*a/d)]
-- 11 splitting off the helicity shift
theorem split_square (A B e : ℝ) (he : 0 < e) : (1-e)*A^2 - B^2/e ≤ (A+B)^2 := by
  have h : (A+B)^2 - ((1-e)*A^2 - B^2/e) = (e*A+B)^2/e + B^2 := by field_simp; ring
  have : 0 ≤ (e*A+B)^2/e := by positivity
  nlinarith [sq_nonneg B]
-- 12 lower spectral edge on the forbidden side, D = |k|
theorem forbidden_edge (u Y D : ℝ) (hu : 0 < u) (hD : 0 < D) : D^2 - 8*u/D ≤ (u*Y^2+D)^2 + 8*u*Y := by
  have h : (u*Y^2+D)^2 + 8*u*Y - (D^2 - 8*u/D) = (u*Y^2)^2 + 2*D*u*(Y+2/D)^2 := by field_simp; ring
  have : 0 ≤ (u*Y^2)^2 + 2*D*u*(Y+2/D)^2 := by positivity
  linarith
-- 13 exact angular coefficient mu = a^4 w in the variable p
theorem mu_exact (a d w p : ℝ) (hd : d ≠ 0) (ha : a^2 = 1-d^2) (hp : p^2 = 4*(1-d)^2*w/d) :
    a^4*w = p^2*(1+d)^2*d/4 := by
  have h : a^4 = (1-d^2)^2 := by rw [← ha]; ring
  rw [h, hp]; field_simp; ring
-- 14 the numerator of the finite-spin potential minus the limit numerator
theorem numerator_difference (a d p t X s N N0 : ℝ) (ha : a^2 = 1-d^2)
    (hN : N = p^2*(1+d)^2*d/4*X^2 + d*p^2/4 - d*t + s*a^2*X) (hN0 : N0 = p^2*X^2 + p^2/4 - t) :
    N - d*N0 = d*p^2*X^2*((1+d)^2/4 - 1) + s*(1-d^2)*X := by
  rw [hN, hN0, ha]; ring
-- 23 lattice points of a half-open interval
theorem lattice_mem (x y : ℝ) (n : ℤ) : n ∈ Finset.Ico ⌈x⌉ ⌈y⌉ ↔ x ≤ n ∧ (n:ℝ) < y := by
  rw [Finset.mem_Ico, Int.ceil_le, Int.lt_ceil]
-- 24 count with spacing σ = a/d: error at most one spacing, also for clipped intervals
theorem lattice_count (x y σ : ℝ) (h : x ≤ y) (hs : 0 < σ) :
    |σ*((Finset.Ico ⌈x⌉ ⌈y⌉).card : ℝ) - (σ*y-σ*x)| ≤ σ := by
  have hc : ((Finset.Ico ⌈x⌉ ⌈y⌉).card : ℝ) = (⌈y⌉:ℝ) - ⌈x⌉ := by
    rw [Int.card_Ico]
    have : (0:ℤ) ≤ ⌈y⌉ - ⌈x⌉ := sub_nonneg.mpr (Int.ceil_mono h)
    exact_mod_cast Int.toNat_of_nonneg this
  rw [hc, abs_le]
  have a1 := Int.le_ceil x; have a2 := Int.ceil_lt_add_one x
  have b1 := Int.le_ceil y; have b2 := Int.ceil_lt_add_one y
  constructor <;> nlinarith
-- 25 deformation parameter: m = sqrt M, m^3 = Q/s, s = sqrt(w d), kappa^2 = m/(4 s)
theorem kappa_sixth (k m s Q : ℝ) (hs : s ≠ 0) (hm : m^3 = Q/s) (hk : k^2 = m/(4*s)) :
    k^6 = Q/(64*s^4) := by
  have : k^6 = (k^2)^3 := by ring
  rw [this, hk, div_pow, hm]; field_simp; ring
-- 27 pointwise projection bound behind Lemma U
theorem projection_pointwise {ι : Type*} (s : Finset ι) (c u r : ι → ℝ) (hr : ∀ i ∈ s, r i ≠ 0) :
    (∑ i ∈ s, c i*u i)^2 ≤ (∑ i ∈ s, (r i*c i)^2)*(∑ i ∈ s, (u i/r i)^2) := by
  have h : ∑ i ∈ s, c i*u i = ∑ i ∈ s, (r i*c i)*(u i/r i) := by
    apply Finset.sum_congr rfl; intro i hi; have := hr i hi; field_simp
  rw [h]; exact Finset.sum_mul_sq_le_sq_mul_sq s _ _
-- 28 window mass from the coherent state value v and the two defects
theorem window_mass (W v e1 e2 z : ℝ) (hz : |v - z| ≤ e1 + e2) (hW : z^2 ≤ W) (hp : e1 + e2 ≤ v) :
    (v - e1 - e2)^2 ≤ W := by
  have h := (abs_le.mp hz).2
  have h1 : v - e1 - e2 ≤ z := by linarith
  have h0 : 0 ≤ v - e1 - e2 := by linarith
  nlinarith
end KerrCap
