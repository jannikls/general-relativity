import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp

set_option autoImplicit false
namespace Bridge
open Filter

-- Q is the magnetic second variation on w = a + b cos(2x).
noncomputable def Q (a b : ℝ) : ℝ := (4367/8)*a^2 + 1095*a*b + (17231/32)*b^2

theorem witness : Q 1 (-1) = -(341/32) := by
  norm_num [Q]

theorem unbounded (k : ℝ) (hk : 0 < k) :
    k^4 * Q 1 (-1) < -10*k^4 := by
  rw [witness]
  nlinarith [show 0 < k^4 by positivity]

theorem noScalar (t u : ℝ) (ht : t = 12/32) (hu : u = 16/64) :
    t ≠ u := by
  linarith

theorem stripError {a b d k : ℝ} (hb : k ≤ b) (ha : b ≤ a)
    (hd : a^2 - b^2 = d) : 2*k*(a-b) ≤ d := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr hb)]

theorem stripSubtract {e₀ e₁ l h f g : ℝ} (h₀ : l ≤ e₀) (h₁ : e₀ ≤ h)
    (h₂ : l + 2*f ≤ e₁) (h₃ : e₁ ≤ h + 2*g) :
    2*f - (h-l) ≤ e₁-e₀ ∧ e₁-e₀ ≤ 2*g + (h-l) := by
  constructor <;> linarith

theorem kinetic {x m : ℝ} (hx : 0 < x) (h : 0 ≤ x^2 - m*x) :
    m ≤ x := by
  by_contra! hlt
  nlinarith [mul_pos (sub_pos.mpr hlt) hx]

-- Bounded shifts vanish from the limiting determinant comparison.
theorem eventuallyNegative {F : ℝ → ℝ} {a : ℝ}
    (h : Tendsto F atTop (nhds a)) (ha : a < 0) :
    ∀ᶠ x in atTop, F x < 0 :=
  h.eventually (gt_mem_nhds ha)

-- When the direction-dependent integrals divide the scaled determinants.
theorem weightBound {t s i : ℝ} (hi : 0 < i)
    (ht : t ≤ (1+2/1000)*i + (15/1000)*s) (hs : 2*s ≤ i) :
    t/i ≤ 1 + 19/2000 := by
  apply (div_le_iff₀ hi).mpr
  linarith

-- The two swapped seam endpoints and the mixed endpoint, in logarithms.
theorem seam {a b c d I : ℝ} (h : I = a - b - c + d)
    (h₁ : a = d) (h₂ : b = c) : I = 2*(a-b) := by
  linarith

-- A one-parameter bound on the integral of the diagonal covariance.
theorem diagonalCap {D L θ : ℝ} (h : 2*(1-Real.exp (-D)) ≤ L)
    (hL : L ≤ 2*(1-Real.exp (-θ))) : D ≤ θ := by
  have he : Real.exp (-θ) ≤ Real.exp (-D) := by linarith
  linarith [Real.exp_le_exp.mp he]

-- n is a width in single steps.
theorem physical {n x r R a N G M : ℝ}
    (hn : 0 < n) (ha : 0 < a) (hN : 0 < N) (hG : 0 < G)
    (hR : 0 < R) (hr : 0 < r)
    (hβ : x*a*G = 2*N) (hlift : r ≤ n*M) (hwidth : n ≤ R*x) :
    r*G/(2*N*R) ≤ M/a := by
  have hm : 0 ≤ M := by
    by_contra! hneg
    linarith [mul_neg_of_pos_of_neg hn hneg]
  apply (div_le_div_iff₀ (by positivity) ha).mpr
  calc
    r * G * a ≤ n*M * (G*a) := by
      rw [mul_assoc]
      exact mul_le_mul_of_nonneg_right hlift (by positivity)
    _ ≤ (R*x)*M * (G*a) := by gcongr
    _ = M*(2*N*R) := by rw [← hβ]; ring

theorem oneWindow (D L : ℕ → ℝ) {x r R a N G M θ : ℝ}
    (ha : 0 < a) (hN : 0 < N) (hG : 0 < G) (hR : 0 < R) (hr : 0 < r)
    (hβ : x*a*G = 2*N)
    (hchord : ∀ n : ℕ, 0 < n → Even n → 2*(1-Real.exp (-D n)) ≤ L n)
    (hlift : ∀ n : ℕ, 0 < n → Even n → D n ≤ θ → r ≤ (n:ℝ)*M)
    (hw : ∃ n : ℕ, 0 < n ∧ Even n ∧ (n:ℝ) ≤ R*x ∧ L n ≤ 2*(1-Real.exp (-θ))) :
    r*G/(2*N*R) ≤ M/a := by
  obtain ⟨n, hn, hev, hwidth, hcap⟩ := hw
  have hn' : 0 < (n : ℝ) := by exact_mod_cast hn
  exact physical hn' ha hN hG hR hr hβ (hlift n hn hev (diagonalCap (hchord n hn hev) hcap)) hwidth

-- Positive shifts below the thresholds make the inverse clocks increase.
theorem budgets (k l : ℝ) :
    (0 < 4.3535 - 2*k ↔ k < 2.17675) ∧ (0 < 2.75 - 2*l ↔ l < 1.375) := by
  constructor <;> constructor <;> intro h <;> linarith

-- A signed integral suffices. No pointwise covariance sign enters.
theorem signedWindow (D I : ℕ → ℝ) {x r R a N G M : ℝ}
    (ha : 0 < a) (hN : 0 < N) (hG : 0 < G) (hR : 0 < R) (hr : 0 < r)
    (hβ : x*a*G = 2*N)
    (hid : ∀ n : ℕ, 0 < n → Even n → I n = 2*D n)
    (hlift : ∀ n : ℕ, 0 < n → Even n → D n ≤ 0.119 → r ≤ (n:ℝ)*M)
    (hw : ∃ n : ℕ, 0 < n ∧ Even n ∧ (n:ℝ) ≤ R*x ∧ I n ≤ 0.238) :
    r*G/(2*N*R) ≤ M/a := by
  obtain ⟨n, hn, hev, hwidth, hcap⟩ := hw
  have hn' : 0 < (n : ℝ) := by exact_mod_cast hn
  have hD : D n ≤ 0.119 := by linarith [hid n hn hev]
  exact physical hn' ha hN hG hR hr hβ (hlift n hn hev hD) hwidth

-- A dyadic path can spend its actual seed slack across all steps.
theorem path {k : ℕ} (d e : ℕ → ℝ) {θ : ℝ}
    (step : ∀ j < k, d (j+1) ≤ d j + e j)
    (budget : d 0 + ∑ j ∈ Finset.range k, e j ≤ θ) : d k ≤ θ := by
  suffices d k ≤ d 0 + ∑ j ∈ Finset.range k, e j from this.trans budget
  clear budget
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Finset.sum_range_succ]
    have prev := ih (fun j hj => step j (Nat.lt_succ_of_lt hj))
    linarith [step k (Nat.lt_succ_self k)]

-- Absolute quadrature error from a bound on its square.
theorem quadrature {m u r : ℝ} (hr : 0 ≤ r)
    (he : (4000*(u-m))^2 ≤ r^2) :
    m-r/4000 ≤ u ∧ u ≤ m+r/4000 := by
  constructor
  · by_contra! h
    have hu : r < 4000*(m-u) := by linarith
    nlinarith [sq_lt_sq' (show -(4000*(m-u)) < r by linarith) hu]
  · by_contra! h
    have hu : r < 4000*(u-m) := by linarith
    nlinarith [sq_lt_sq' (show -(4000*(u-m)) < r by linarith) hu]

end Bridge
