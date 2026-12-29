import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Series
import Mathlib.MeasureTheory.Integral.DominatedConvergence
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.Tactic.LinearCombination
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

/-!
Algebraic and analytic components of the wedge and radial arguments.
The first section treats the algebra of the projected field.
The spacetime integral identities and estimates enter as hypotheses.
No symmetry of the two real components of the fundamental is required.
-/
noncomputable section

namespace Breathers

def effective (b c : ℝ) : ℝ := 5 * b^2 / 6 + 3 * c / 4

theorem coefficients :
    effective 0 (1/6) = 1/8 ∧
    effective 1 (1/2) = 29/24 ∧
    effective (3/2) (-1/2) = 3/2 := by norm_num [effective]

/-- At every spatial point, the real two-mode vector has a static square
and a pair of components in the second harmonic. -/
theorem square_modes (p q t : ℝ) :
    (p * Real.cos t + q * Real.sin t)^2 =
    (p^2 + q^2)/2 + (p^2 - q^2)/2 * Real.cos (2*t) +
      p*q * Real.sin (2*t) := by
  rw [Real.cos_two_mul, Real.sin_two_mul]
  linear_combination (q^2) * Real.sin_sq_add_cos_sq t

/-- The order-two source is divided by 1, -3, -3 on the static, second
cosine and second sine rows. -/
def staticRow (b p q : ℝ) : ℝ := b*(p^2+q^2)/2
def cosRow (b p q : ℝ) : ℝ := -b*(p^2-q^2)/6
def sinRow (b p q : ℝ) : ℝ := -b*p*q/3

theorem even_rows (b p q t : ℝ) :
    staticRow b p q + (-3)*cosRow b p q*Real.cos (2*t) +
      (-3)*sinRow b p q*Real.sin (2*t) =
      b*(p*Real.cos t+q*Real.sin t)^2 := by
  rw [square_modes]
  unfold staticRow cosRow sinRow
  ring

theorem static_positive (b p q : ℝ) (hb : 0 < b) (h : 0 < p^2+q^2) :
    0 < staticRow b p q := by unfold staticRow; positivity

theorem feedback (b c p q : ℝ) :
    2*b*(p*staticRow b p q + (p*cosRow b p q + q*sinRow b p q)/2) +
      (3/4)*c*p*(p^2+q^2) = effective b c * p*(p^2+q^2) ∧
    2*b*(q*staticRow b p q + (p*sinRow b p q - q*cosRow b p q)/2) +
      (3/4)*c*q*(p^2+q^2) = effective b c * q*(p^2+q^2) := by
  unfold staticRow cosRow sinRow effective
  constructor <;> ring

/-- With a nonzero quadratic term a nonzero solution cannot obey a half-turn
sign law. At a point the linear left side would take opposite values too. -/
theorem odd_shift_zero (b c u y : ℝ) (hb : b ≠ 0)
    (h : y = b*u^2 + c*u^3) (ht : -y = b*(-u)^2 + c*(-u)^3) : u = 0 := by
  have he : b*u^2 = 0 := by linarith
  exact sq_eq_zero_iff.mp ((mul_eq_zero.mp he).resolve_left hb)

theorem shift_action (p q t d : ℝ) :
    p * Real.cos (t+d) + q * Real.sin (t+d) =
    (p * Real.cos d + q * Real.sin d) * Real.cos t +
    (q * Real.cos d - p * Real.sin d) * Real.sin t := by
  rw [Real.cos_add, Real.sin_add]
  ring

theorem common_phase_necessary (p q u v d : ℝ)
    (h₁ : q * Real.cos d - p * Real.sin d = 0)
    (h₂ : v * Real.cos d - u * Real.sin d = 0) : p*v-q*u = 0 := by
  have hs : Real.sin d ^ 2 + Real.cos d ^ 2 = 1 := Real.sin_sq_add_cos_sq d
  linear_combination -(u * Real.cos d + v * Real.sin d) * h₁
    + (p * Real.cos d + q * Real.sin d) * h₂ - (p*v-q*u) * hs

theorem phase_countertest : ¬ ∃ d : ℝ,
    0 * Real.cos d - 1 * Real.sin d = 0 ∧
    1 * Real.cos d - 0 * Real.sin d = 0 := by
  rintro ⟨d,h₁,h₂⟩
  have h := common_phase_necessary 1 0 0 1 d h₁ h₂
  norm_num at h

/-- Pointwise product-rule algebra after angular integration by parts.
A represents the angular Dirichlet integral, C its cross term, D the
quartic integral and F the cubic pairing with the radial derivative.
The term 2(C-F)/r² is the wave equation's contribution. -/
theorem angular_balance (r A C D F : ℝ) (hr : 0 < r) :
    2*(C-F)/r^2 - (2*C/r^2 - 2*A/r^3) + (2*F/r^2 - D/r^3)
      = (2*A - D)/r^3 := by
  field_simp
  ring

theorem angular_sign (r A D : ℝ) (hr : 0 < r) :
    0 < (2*A-D)/r^3 ↔ D < 2*A := by
  rw [lt_div_iff₀ (by positivity : 0 < r^3), zero_mul, sub_pos]

/-- The two inequalities follow from the virial and the time spectrum
estimates. Normalization uses total squared mass one. -/
theorem first_bounds (a s G : ℝ) (ha : 0 ≤ a)
    (hg : G ≤ 6*a*s + 3*a^2)
    (hs : s^2 ≤ G + 12*a*s + a^2) :
    s ≤ 20*a ∧ G ≤ 123*a^2 := by
  have h : s ≤ 20*a := by
    by_contra! h
    have hc : 0 < (s-20*a)*(s+2*a) := mul_pos (by linarith) (by linarith)
    nlinarith [sq_nonneg a]
  exact ⟨h, by nlinarith [mul_le_mul_of_nonneg_left h ha]⟩

theorem complement_bounds (a s H m ε : ℝ) (ha : 0 ≤ a) (hs : 0 ≤ s)
    (hm : 1 ≤ m) (he : 0 < ε) (hgap : m*ε^2 ≤ 1/10^20)
    (hcap : a ≤ 3*ε) (hb : s ≤ 20*a) (hH : H^2 ≤ m*s^2) :
    H ≤ 1/10^8 ∧ a ≤ 3/10^10 ∧ ε^2 ≤ 1/10^20 := by
  have he2 : ε^2 ≤ 1/10^20 := by nlinarith [mul_le_mul_of_nonneg_right hm (sq_nonneg ε)]
  have he1 : ε ≤ 1/10^10 := by nlinarith
  have hs2 : s^2 ≤ 3600*ε^2 := by nlinarith [sq_le_sq₀ hs (by positivity : 0 ≤ 60*ε)]
  have hH2 : H^2 ≤ 3600/10^20 := by
    nlinarith [mul_le_mul_of_nonneg_left hs2 (show 0 ≤ m by linarith)]
  exact ⟨by nlinarith, by linarith, he2⟩

theorem cap_tests :
    effective 0 (1/6) * (28/10)^2 ≤ (99/100)^2 ∧
    effective 1 (1/2) * (9/10)^2 ≤ (99/100)^2 ∧
    effective (3/2) (-1/2) * (8/10)^2 ≤ (99/100)^2 := by
  norm_num [effective]

theorem wedge_contradiction (a s G H m ε L : ℝ) (ha : 0 ≤ a) (hs : 0 ≤ s)
    (hH : 0 ≤ H) (hm : 1 ≤ m) (he : 0 < ε) (hgap : m*ε^2 ≤ 1/10^20)
    (hcap : a ≤ 3*ε) (heff : L*a^2 ≤ (99/100)^2*ε^2)
    (hg : G ≤ 6*a*s + 3*a^2)
    (hsg : s^2 ≤ G + 12*a*s + a^2) (hcomp : H^2 ≤ m*s^2)
    (hmain : ε^2*(1-H^2) ≤ L*a^2*(1001/1000+100*H) + 10^4*a^2*(a+H+ε^2)) :
    False := by
  obtain ⟨hbound,_⟩ := first_bounds a s G ha hg hsg
  obtain ⟨hh,hb,he2⟩ := complement_bounds a s H m ε ha hs hm he hgap hcap hbound hcomp
  have h₁ : L*a^2*(1001/1000+100*H) ≤ (99/100)^2*ε^2*(1001/1000+100/10^8) :=
    mul_le_mul heff (by linarith) (by positivity) (by positivity)
  have h₂ : 10^4*a^2*(a+H+ε^2) ≤ 10^4*(9*ε^2)*(3/10^10+1/10^8+1/10^20) :=
    mul_le_mul (by nlinarith [sq_le_sq₀ ha (by positivity : 0 ≤ 3*ε)])
      (by linarith) (by positivity) (by positivity)
  have h₃ : ε^2*(1-1/10^16) ≤ ε^2*(1-H^2) :=
    mul_le_mul_of_nonneg_left (by nlinarith [sq_le_sq₀ hH (by norm_num : (0:ℝ) ≤ 1/10^8)])
      (sq_nonneg ε)
  linarith only [hmain,h₁,h₂,h₃,sq_pos_of_pos he]

/- The sine-Gordon first curvature coefficient. The index n here is j-2.
The first two terms are 8 and -16. -/
def bracket (j : ℕ) : ℝ := 10 - 8/((j:ℝ)+1) + 6/(2*(j:ℝ)+1)
def mag (j : ℕ) : ℝ := 2^j / ((j.factorial:ℝ)^2) * bracket j
def sgJump : ℝ := 8 - 16 + ∑' n : ℕ, (-1:ℝ)^n * mag (n+2)

theorem bracket_range (j : ℕ) (hj : 1 ≤ j) :
    6 < bracket j ∧ bracket j < 12 := by
  have hj' : 1 ≤ (j:ℝ) := by exact_mod_cast hj
  have ha : 8/((j:ℝ)+1) ≤ 4 := (div_le_iff₀ (by positivity)).mpr (by linarith)
  have hb : 6/(2*(j:ℝ)+1) ≤ 2 := (div_le_iff₀ (by positivity)).mpr (by linarith)
  unfold bracket
  constructor
  · linarith [show 0 < 6/(2*(j:ℝ)+1) by positivity]
  · linarith [show 0 < 8/((j:ℝ)+1) by positivity]

theorem mag_pos (j : ℕ) (hj : 1 ≤ j) : 0 < mag j := by
  have h : 0 < bracket j := lt_trans (by norm_num) (bracket_range j hj).1
  have hh : 0 < j.factorial := Nat.factorial_pos j
  unfold mag
  positivity

theorem mag_step (j : ℕ) (hj : 2 ≤ j) : mag (j+1) ≤ (1/2)*mag j := by
  have hj' : 2 ≤ (j:ℝ) := by exact_mod_cast hj
  have h₀ : 0 < j.factorial := Nat.factorial_pos j
  have h₁ := (bracket_range j (by omega)).1
  have h₂ := (bracket_range (j+1) (by omega)).2
  have h₃ : 4*bracket (j+1) ≤ ((j:ℝ)+1)^2 * bracket j := by
    have hc : 9 ≤ ((j:ℝ)+1)^2 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_right hc (by linarith : 0 ≤ bracket j)]
  unfold mag
  rw [Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one, pow_succ]
  field_simp
  nlinarith

theorem sg_summable : Summable (fun n : ℕ => mag (n+2)) := by
  apply summable_of_ratio_norm_eventually_le (r := 1/2) (by norm_num)
  apply Filter.Eventually.of_forall
  intro n
  simp only [Real.norm_eq_abs, abs_of_pos (mag_pos _ (by omega : 1 ≤ n+1+2)),
    abs_of_pos (mag_pos _ (by omega : 1 ≤ n+2))]
  exact mag_step (n+2) (by omega)

theorem sg_sign : sgJump < -1118/945 ∧ (-1118/945 : ℝ) < -1 := by
  have hm : Antitone (fun n : ℕ => mag (n+2)) := by
    apply antitone_nat_of_succ_le
    intro n
    exact (mag_step (n+2) (by omega)).trans (by linarith [mag_pos (n+2) (by omega)])
  have hu := hm.tendsto_le_alternating_series sg_summable.tendsto_alternating_series_tsum 2
  have hsum : (∑ i ∈ Finset.range (2*2+1), (-1:ℝ)^i * mag (i+2)) < 8 - 1118/945 := by
    norm_num [Finset.sum_range_succ, mag, bracket, Nat.factorial]
  constructor
  · unfold sgJump
    linarith only [hu, hsum]
  · norm_num

/-- For n equal to the absolute Fourier index, all nonresonant rows are at
least 1/m away in squared temporal frequency, including the static row. -/
theorem subharmonic_gap (n m : ℕ) (ω ε : ℝ) (hm : 1 ≤ m) (hne : n ≠ m)
    (hw : ω^2 = 1-ε^2) (hg : (m:ℝ)*ε^2 ≤ 1/10^20) :
    1/(m:ℝ) ≤ |((n:ℝ)*ω/m)^2 - 1| := by
  have hm' : 1 ≤ (m:ℝ) := by exact_mod_cast hm
  have hp : 0 < (m:ℝ) := by linarith
  have hn : 0 ≤ (n:ℝ) := Nat.cast_nonneg n
  rcases lt_or_gt_of_ne hne with hl | hr
  · have hl' : (n:ℝ) + 1 ≤ (m:ℝ) := by exact_mod_cast (show n+1 ≤ m by omega)
    apply le_trans _ (neg_le_abs _)
    field_simp
    nlinarith [mul_le_mul_of_nonneg_right hl' (show 0 ≤ (m:ℝ) + n by positivity),
      mul_le_mul_of_nonneg_left (show ω^2 ≤ 1 by nlinarith) (sq_nonneg (n:ℝ))]
  · have hr' : (m:ℝ) + 1 ≤ (n:ℝ) := by exact_mod_cast (show m+1 ≤ n by omega)
    have hω : ((m:ℝ)+1)*ε^2 ≤ 1 := by
      nlinarith [mul_le_mul_of_nonneg_right hm' (sq_nonneg ε)]
    have hk' : (m:ℝ)^2 + m ≤ ((m:ℝ)+1)^2 * ω^2 := by
      rw [hw]
      nlinarith [mul_le_mul_of_nonneg_left hω (show 0 ≤ (m:ℝ)+1 by positivity)]
    apply le_trans _ (le_abs_self _)
    field_simp
    nlinarith [mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (by positivity) hr' 2)
      (sq_nonneg ω)]

theorem resonant_gap (m ω ε : ℝ) (hm : 1 ≤ m) (hw : ω^2 = 1-ε^2) :
    1 - (m*ω/m)^2 = ε^2 := by
  rw [mul_div_cancel_left₀ _ (show m ≠ 0 by linarith), hw]
  ring

theorem cap_rescale (a C L ε : ℝ) (ha : 0 ≤ a) (he : 0 < ε) (hL : 0 ≤ L)
    (hc : a ≤ C*ε) (hC : C ≤ 3) (hl : L*C^2 ≤ (99/100)^2) :
    a ≤ 3*ε ∧ L*a^2 ≤ (99/100)^2*ε^2 := by
  constructor
  · exact hc.trans (mul_le_mul_of_nonneg_right hC he.le)
  · have h := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ ha hc 2) hL
    nlinarith only [h, mul_le_mul_of_nonneg_right hl (sq_nonneg ε)]

/-- The remaining hypotheses are the real-variable estimates obtained
from the PDE. The three cap tests above feed directly into this result. -/
theorem exclude_three (a s G H m ε b c C : ℝ)
    (models : (b=0 ∧ c=1/6 ∧ C=28/10) ∨ (b=1 ∧ c=1/2 ∧ C=9/10) ∨
      (b=3/2 ∧ c= -1/2 ∧ C=8/10))
    (ha : 0 ≤ a) (hs : 0 ≤ s) (hH : 0 ≤ H) (hm : 1 ≤ m)
    (he : 0 < ε) (hgap : m*ε^2 ≤ 1/10^20) (hcap : a ≤ C*ε)
    (hg : G ≤ 6*a*s + 3*a^2)
    (hsg : s^2 ≤ G + 12*a*s + a^2) (hcomp : H^2 ≤ m*s^2)
    (hmain : ε^2*(1-H^2) ≤ effective b c*a^2*(1001/1000+100*H) +
      10^4*a^2*(a+H+ε^2)) : False := by
  have tests : 0 ≤ effective b c ∧ C ≤ 3 ∧ effective b c*C^2 ≤ (99/100)^2 := by
    rcases models with ⟨rfl,rfl,rfl⟩ | ⟨rfl,rfl,rfl⟩ | ⟨rfl,rfl,rfl⟩ <;>
      norm_num [effective]
  obtain ⟨h₁,h₂⟩ := cap_rescale a C (effective b c) ε ha he tests.1 hcap tests.2.1 tests.2.2
  exact wedge_contradiction a s G H m ε (effective b c) ha hs hH hm he hgap h₁ h₂
    hg hsg hcomp hmain

theorem virial (K G N P : ℝ) (hu : K = G+1-N) (hd : 3*K-G-3+6*P=0) :
    G = (3/2)*(N-2*P) := by linarith

theorem translate_products (u U f F v V h H : ℝ) :
    u^2*f + U^2*F = (u-U)*(u+U)*f + U^2*(f+F) ∧
    v*h^2 + V*H^2 = (v+V)*h^2 + V*(H-h)*(H+h) := by
  constructor <;> ring

/-- Squared Fourier multiplier of I plus translation by physical time π. -/
theorem translate_gap (ν : ℝ) (hn : 0 ≤ ν) :
    (1+Real.cos (Real.pi*ν))^2 + (Real.sin (Real.pi*ν))^2 ≤
      16*|1-ν^2| := by
  have hb : (ν-1)^2 ≤ |1-ν^2| := by
    rcases le_total ν 1 with h | h
    · nlinarith [le_abs_self (1-ν^2)]
    · nlinarith [neg_le_abs (1-ν^2)]
  have hp : Real.pi^2 ≤ 16 := by nlinarith [Real.pi_pos, Real.pi_lt_four]
  have hc := Real.one_sub_sq_div_two_le_cos (x := Real.pi*ν - Real.pi)
  rw [Real.cos_sub, Real.cos_pi, Real.sin_pi] at hc
  nlinarith only [Real.sin_sq_add_cos_sq (Real.pi*ν), hc, hb,
    mul_le_mul_of_nonneg_right hp (sq_nonneg (ν-1))]

/-- Fourth moment pairing from the inverse on exactly rows 0 and ±2m.
The variable d here equals 1-4ω², while r² equals p²+q². -/
theorem inverse_pairing (b p q d : ℝ) (hd : d ≠ 0) :
    2*b^2*(((p^2+q^2)/2)^2 + (((p^2-q^2)/2)^2 + (p*q)^2)/(2*d)) =
      b^2 * (1+1/(2*d)) * ((p^2+q^2)^2/2) := by
  field_simp
  ring

theorem inverse_error (ω ε : ℝ) (hw : ω^2 = 1-ε^2) (he : ε^2 ≤ 1/10^20) :
    |(1+1/(2*(1-4*ω^2))) - 5/6| ≤ ε^2 := by
  have hd : 2 ≤ 4*ω^2-1 := by linarith
  have hp : 0 < 4*ω^2-1 := by linarith
  have h : (1+1/(2*(1-4*ω^2))) - 5/6 = -(2*ε^2/(3*(4*ω^2-1))) := by
    rw [show (1:ℝ)-4*ω^2 = -(4*ω^2-1) by ring]
    field_simp
    linarith
  rw [h, abs_neg, abs_of_nonneg (by positivity)]
  apply (div_le_iff₀ (by positivity)).mpr
  nlinarith [mul_le_mul_of_nonneg_left hd (sq_nonneg ε)]

theorem peak_bound (a R X : ℝ) (ha : 0 ≤ a) (hr : 0 ≤ R) (hx : 0 ≤ X)
    (h₂ : R^2 ≤ 2*a^2) (hwindow : R * Real.cos (1/50) ≤ a + 9*X) :
    R^2 ≤ (1001/1000)*a^2 + 30*a*X := by
  have hc := Real.one_sub_sq_div_two_le_cos (x := 1/50)
  have h : R ≤ (3/2)*a := by nlinarith
  have hd : R-a ≤ (3/2)*a/5000 + 9*X := by
    linarith [mul_le_mul_of_nonneg_left hc hr]
  have he := mul_le_mul hd (by linarith : R+a ≤ (5/2)*a)
    (by positivity) (by positivity)
  nlinarith [mul_nonneg ha hx]

/-- Bridge between the integrated errors and the final one-variable estimate. -/
theorem test_bound (ε H a L I Gv N : ℝ) (hL : 0 ≤ L) (hGv : 0 ≤ Gv)
    (htest : ε^2*(1-H^2)+Gv=N)
    (hN : |N-L*I| ≤ 10^4*a^2*(a+H+ε^2))
    (hI : I ≤ (1001/1000+100*H)*a^2) :
    ε^2*(1-H^2) ≤ L*a^2*(1001/1000+100*H) + 10^4*a^2*(a+H+ε^2) := by
  linarith [le_abs_self (N-L*I), mul_le_mul_of_nonneg_left hI hL]

theorem inverse_total (b Q I ω ε a : ℝ) (hw : ω^2 = 1-ε^2)
    (he : ε^2 ≤ 1/10^20) (hb : |b| ≤ 3/2)
    (hi : 0 ≤ I) (hi' : I ≤ 2*a^2)
    (hq : 2*Q = (1+1/(2*(1-4*ω^2)))*I) :
    |2*b^2*Q - 5/6*b^2*I| ≤ 10*a^2*ε^2 := by
  have hb' : b^2 ≤ 9/4 := by nlinarith [sq_abs b, abs_nonneg b]
  have h : b^2*I ≤ 10*a^2 := by
    nlinarith [mul_le_mul hb' hi' hi (by norm_num)]
  rw [show 2*b^2*Q - 5/6*b^2*I = b^2*I*((1+1/(2*(1-4*ω^2))) - 5/6) by
        linear_combination b^2 * hq, abs_mul, abs_of_nonneg (by positivity : 0 ≤ b^2*I)]
  exact mul_le_mul h (inverse_error ω ε hw he) (abs_nonneg _) (by positivity)

/-- X = ∫v²h, Y = ∫vh², Z = ∫v(u³-v³), Q = ∫qv² and R is the
Taylor remainder paired against v. N is the projected nonlinear source. -/
theorem source_error (b c a H ε G I X Y Z Q R N : ℝ)
    (ha : 0 ≤ a) (ha' : a ≤ 1) (hH : 0 ≤ H) (hH' : H ≤ 1)
    (he : ε^2 ≤ 2*a^2) (hg : G ≤ 123*a^2) (hb : |b| ≤ 3/2) (hc : |c| ≤ 1/2)
    (hx : |X-b*Q| ≤ 4*a*G+10*a^2*H+2*a^3)
    (hy : |Y| ≤ 4*a*ε^2*H^2+160*a^2*H) (hz : |Z| ≤ 7*a^2*H) (hr : |R| ≤ a^4)
    (hq : |2*b^2*Q - 5/6*b^2*I| ≤ 10*a^2*ε^2)
    (hn : N = b*(2*X+Y)+c*(3*I/4+Z)+R) :
    |N-effective b c*I| ≤ 10^4*a^2*(a+H+ε^2) := by
  have h₁ : |2*b*(X-b*Q)| ≤ 3*(494*a^3+10*a^2*H) := by
    rw [abs_mul, abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 2)]
    apply mul_le_mul (by linarith : 2*|b| ≤ 3) _ (abs_nonneg _) (by norm_num)
    nlinarith only [hx, mul_le_mul_of_nonneg_left hg ha]
  have h₂ : |b*Y| ≤ (3/2)*(8*a^3+160*a^2*H) := by
    rw [abs_mul]
    apply mul_le_mul hb _ (abs_nonneg _) (by norm_num)
    have h := mul_le_mul he (by nlinarith : H^2 ≤ 1) (sq_nonneg _) (by positivity)
    nlinarith only [hy, mul_le_mul_of_nonneg_left h ha]
  have h₃ : |c*Z| ≤ (1/2)*(7*a^2*H) := by
    rw [abs_mul]
    exact mul_le_mul hc hz (abs_nonneg _) (by norm_num)
  have heq : N-effective b c*I =
      2*b*(X-b*Q) + b*Y + c*Z + R + (2*b^2*Q - 5/6*b^2*I) := by
    rw [hn, effective]
    ring
  rw [heq]
  calc
    _ ≤ |2*b*(X-b*Q)| + |b*Y| + |c*Z| + |R| + |2*b^2*Q - 5/6*b^2*I| := by
      exact (abs_add_le _ _).trans (add_le_add_left
        ((abs_add_le _ _).trans (add_le_add_left
          ((abs_add_le _ _).trans (add_le_add_left (abs_add_le _ _) _)) _)) _)
    _ ≤ _ := by
      nlinarith only [h₁, h₂, h₃, hr, hq,
        mul_le_mul_of_nonneg_left ha' (pow_nonneg ha 3), pow_nonneg ha 3,
        mul_nonneg (sq_nonneg a) hH, mul_nonneg (sq_nonneg a) (sq_nonneg ε)]

theorem radial_coefficient (b c : ℝ) :
    2*b^2*(1+1/(2*(-3))) + 3*c/2 = 2*effective b c := by
  unfold effective
  ring

/-- Joint exclusion from the scalar consequences of the PDE tests. The
arguments a, s and H are the cap, square root of the absolute temporal
gap, and norm of the complementary modes. No field symmetry occurs here. -/
theorem integrated_exclusion (a s G H m ε ω b c C I X Y Z Q R N Gv : ℝ)
    (models : (b=0 ∧ c=1/6 ∧ C=28/10) ∨ (b=1 ∧ c=1/2 ∧ C=9/10) ∨
      (b=3/2 ∧ c= -1/2 ∧ C=8/10))
    (hs : 0 ≤ s) (hH : 0 ≤ H) (hm : 1 ≤ m)
    (he : 0 < ε) (hw : ω^2 = 1-ε^2) (hgap : m*ε^2 ≤ 1/10^20) (hcap : a = C*ε)
    (hg : G ≤ 6*a*s + 3*a^2)
    (hsg : s^2 ≤ G + 12*a*s + a^2) (hcomp : H^2 ≤ m*s^2)
    (hx : |X-b*Q| ≤ 4*a*G+10*a^2*H+2*a^3)
    (hy : |Y| ≤ 4*a*ε^2*H^2+160*a^2*H) (hz : |Z| ≤ 7*a^2*H) (hr : |R| ≤ a^4)
    (hQ : 2*Q = (1+1/(2*(1-4*ω^2)))*I)
    (hi : 0 ≤ I) (hi' : I ≤ 2*a^2) (hI : I ≤ (1001/1000+100*H)*a^2)
    (hn : N = b*(2*X+Y)+c*(3*I/4+Z)+R)
    (hGv : 0 ≤ Gv) (htest : ε^2*(1-H^2)+Gv=N) : False := by
  obtain ⟨hb,hc,hL,hC,hC'⟩ : |b| ≤ 3/2 ∧ |c| ≤ 1/2 ∧ 0 ≤ effective b c ∧
      4/5 ≤ C ∧ C ≤ 3 := by
    rcases models with ⟨rfl,rfl,rfl⟩ | ⟨rfl,rfl,rfl⟩ | ⟨rfl,rfl,rfl⟩ <;>
      norm_num [effective]
  have ha : 0 ≤ a := by nlinarith
  have he' : ε^2 ≤ 2*a^2 := by
    have h : (4/5)*ε ≤ a := by nlinarith
    nlinarith
  obtain ⟨hs',hg'⟩ := first_bounds a s G ha hg hsg
  obtain ⟨hh,hbnd,he2⟩ := complement_bounds a s H m ε ha hs hm he hgap
    (by nlinarith) hs' hcomp
  have hq := inverse_total b Q I ω ε a hw he2 hb hi hi' hQ
  have hN := source_error b c a H ε G I X Y Z Q R N ha (by linarith) hH (by linarith)
    he' hg' hb hc hx hy hz hr hq hn
  have hmain := test_bound ε H a (effective b c) I Gv N hL hGv htest hN hI
  exact exclude_three a s G H m ε b c C models ha hs hH hm he hgap hcap.le
    hg hsg hcomp hmain

open Real MeasureTheory Filter Topology

/-! Spectral inequalities for both signs of detuning. The index n is the
absolute harmonic, so w(n) combines the energies of ±n for n > 0. -/

def gapWeight (ω : ℝ) (m n : ℕ) : ℝ := |((n:ℝ)*ω/m)^2 - 1|

theorem signed_row_gap (n m : ℕ) (ω : ℝ) (hm : 1 ≤ m) (hne : n ≠ m)
    (hg : 4*(m:ℝ)*|1-ω^2| ≤ 1) : 1/(m:ℝ) ≤ gapWeight ω m n := by
  have hm' : 1 ≤ (m:ℝ) := by exact_mod_cast hm
  have hp : 0 < (m:ℝ) := by linarith
  have hn : 0 ≤ (n:ℝ) := Nat.cast_nonneg n
  have hmε : (m:ℝ)*|1-ω^2| ≤ 1/4 := by linarith
  unfold gapWeight
  rcases lt_or_gt_of_ne hne with hl | hr
  · have hl' : (n:ℝ) + 1 ≤ (m:ℝ) := by exact_mod_cast (show n+1 ≤ m by omega)
    have hω : (n:ℝ)*ω^2 ≤ m := by
      nlinarith [mul_le_mul_of_nonneg_left (neg_le_abs (1-ω^2)) hn,
        mul_le_mul_of_nonneg_right (show (n:ℝ) ≤ m by linarith) (abs_nonneg (1-ω^2))]
    apply le_trans _ (neg_le_abs _)
    field_simp
    nlinarith only [mul_le_mul_of_nonneg_left hω hn, mul_le_mul_of_nonneg_left hl' hp.le]
  · have hr' : (m:ℝ) + 1 ≤ (n:ℝ) := by exact_mod_cast (show m+1 ≤ n by omega)
    have hω : (m:ℝ) ≤ ((m:ℝ)+1)*ω^2 := by
      nlinarith [mul_le_mul_of_nonneg_left (le_abs_self (1-ω^2))
        (show 0 ≤ (m:ℝ)+1 by positivity),
        mul_le_mul_of_nonneg_right hm' (abs_nonneg (1-ω^2))]
    apply le_trans _ (le_abs_self _)
    field_simp
    nlinarith only [mul_le_mul_of_nonneg_left hω (show 0 ≤ (m:ℝ)+1 by positivity),
      mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (by positivity) hr' 2) (sq_nonneg ω)]

theorem signed_min_gap (n m : ℕ) (ω : ℝ) (hm : 1 ≤ m)
    (hg : 4*(m:ℝ)*|1-ω^2| ≤ 1) : |1-ω^2| ≤ gapWeight ω m n := by
  have hp : 0 < (m:ℝ) := by exact_mod_cast (show 0 < m by omega)
  by_cases hn : n = m
  · rw [gapWeight, hn, mul_div_cancel_left₀ ω hp.ne', abs_sub_comm]
  · apply le_trans _ (signed_row_gap n m ω hm hn hg)
    apply (le_div_iff₀ hp).mpr
    linarith

theorem signed_spectral_sums (w : ℕ → ℝ) (m : ℕ) (ω s : ℝ) (hm : 1 ≤ m)
    (hg : 4*(m:ℝ)*|1-ω^2| ≤ 1)
    (hw : ∀ n, 0 ≤ w n) (hw₁ : HasSum w 1)
    (hs : HasSum (fun n => gapWeight ω m n * w n) (s^2)) :
    |1-ω^2| ≤ s^2 ∧ 1-w m ≤ (m:ℝ)*s^2 := by
  constructor
  · simpa only [mul_one] using hasSum_le (fun n =>
      mul_le_mul_of_nonneg_right (signed_min_gap n m ω hm hg) (hw n))
      (hw₁.mul_left |1-ω^2|) hs
  · have hδ := hasSum_ite_eq m (w m)
    apply hasSum_le _ (hw₁.sub hδ) (hs.mul_left (m:ℝ))
    intro n
    by_cases hn : n = m
    · simp only [hn, ite_true, sub_self]
      exact mul_nonneg (Nat.cast_nonneg _) (mul_nonneg (abs_nonneg _) (hw m))
    · rw [ite_eq_right hn, sub_zero, ← mul_assoc]
      have hp : 0 < (m:ℝ) := by exact_mod_cast (show 0 < m by omega)
      have h := (div_le_iff₀ hp).mp (signed_row_gap n m ω hm hn hg)
      nlinarith only [mul_le_mul_of_nonneg_right h (hw n)]

def translateWeight (ν : ℝ) := (1+cos (π*ν))^2 + (sin (π*ν))^2

theorem translate_sum (w : ℕ → ℝ) (m : ℕ) (ω s : ℝ) (hω : 0 ≤ ω)
    (hw : ∀ n, 0 ≤ w n) (hs : HasSum (fun n => gapWeight ω m n * w n) (s^2)) :
    ∃ T : ℝ, HasSum (fun n : ℕ => translateWeight ((n:ℝ)*ω/m) * w n) T ∧ T ≤ 16*s^2 := by
  have hu (n : ℕ) : translateWeight ((n:ℝ)*ω/m) * w n ≤ 16*(gapWeight ω m n * w n) := by
    rw [← mul_assoc, gapWeight, abs_sub_comm]
    exact mul_le_mul_of_nonneg_right (translate_gap _ (by positivity)) (hw n)
  have hc := Summable.of_nonneg_of_le (fun n =>
    mul_nonneg (by unfold translateWeight; positivity) (hw n)) hu (hs.mul_left 16).summable
  exact ⟨_, hc.hasSum, hasSum_le hu hc.hasSum (hs.mul_left 16)⟩

theorem coarse_frequency (w : ℕ → ℝ) (m : ℕ) (ω s G a : ℝ) (hm : 1 ≤ m)
    (hg : 4*(m:ℝ)*|1-ω^2| ≤ 1)
    (hw : ∀ n, 0 ≤ w n) (hw₁ : HasSum w 1)
    (hs : HasSum (fun n => gapWeight ω m n * w n) (s^2))
    (ha : 0 ≤ a) (hs₀ : 0 ≤ s)
    (hv : G ≤ 6*a*s + 3*a^2) (hz : s^2 ≤ G + 12*a*s + a^2) :
    √|1-ω^2| ≤ 20*a ∧ 1-w m ≤ 400*m*a^2 := by
  obtain ⟨hd,hc⟩ := signed_spectral_sums w m ω s hm hg hw hw₁ hs
  have hb := (first_bounds a s G ha hv hz).1
  constructor
  · exact (Real.sqrt_le_iff.mpr ⟨by positivity, hd.trans (pow_le_pow_left₀ hs₀ hb 2)⟩)
  · nlinarith only [hc, mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hs₀ hb 2)
      (Nat.cast_nonneg (α := ℝ) m)]

/-! Actual time integrals. The angle may be chosen independently at each point. -/

theorem cosine_two_four (θ : ℝ) :
    (∫ t in (0:ℝ)..2*π, cos (t+θ)^2) = π ∧
    (∫ t in (0:ℝ)..2*π, cos (t+θ)^4) = 3*π/4 := by
  rw [intervalIntegral.integral_comp_add_right (fun t => cos t ^ 2),
    intervalIntegral.integral_comp_add_right (fun t => cos t ^ 4)]
  have hs : sin (2*π+θ) = sin θ := by rw [add_comm, Real.sin_periodic]
  have hc : cos (2*π+θ) = cos θ := by rw [add_comm, Real.cos_periodic]
  rw [zero_add, integral_cos_pow 2, integral_cos_sq, hs, hc]
  norm_num
  ring

def invSquare (R θ d t : ℝ) : ℝ := R^2/2*(1+cos (2*(t+θ))/d)

theorem inverse_integral (R θ d : ℝ) (hd : d ≠ 0) :
    (∫ t in (0:ℝ)..2*π, invSquare R θ d t * (R*cos (t+θ))^2) =
      π*R^4/2*(1+1/(2*d)) := by
  have h (t : ℝ) : invSquare R θ d t * (R*cos (t+θ))^2 =
      (R^4/2*(1-1/d))*cos (t+θ)^2 + (R^4/d)*cos (t+θ)^4 := by
    rw [invSquare, Real.cos_two_mul]
    field_simp
    ring
  simp only [h]
  rw [intervalIntegral.integral_add, intervalIntegral.integral_const_mul,
    intervalIntegral.integral_const_mul, (cosine_two_four θ).1, (cosine_two_four θ).2]
  · field_simp
    ring
  all_goals apply Continuous.intervalIntegrable; fun_prop

theorem projected_force_integral (R θ d b c : ℝ) (hd : d ≠ 0) :
    (∫ t in (0:ℝ)..2*π, 2*b^2*(invSquare R θ d t * (R*cos (t+θ))^2)
      + c*(R*cos (t+θ))^4) =
      π*R^4*(b^2*(1+1/(2*d))+3*c/4) := by
  rw [intervalIntegral.integral_add, intervalIntegral.integral_const_mul,
    inverse_integral R θ d hd, intervalIntegral.integral_const_mul]
  · simp only [mul_pow R, intervalIntegral.integral_const_mul, (cosine_two_four θ).2]
    ring
  · apply Continuous.intervalIntegrable
    unfold invSquare
    fun_prop
  · apply Continuous.intervalIntegrable
    fun_prop

theorem positive_detuning (G Gv d M I L : ℝ) (hI : 1 ≤ I) (hM : 0 ≤ M) (hL : 1/8 ≤ L)
    (hv : Gv ≤ G) (hg : |G-3*L*I/4| ≤ 1/1000)
    (ht : |d*M+Gv-L*I| ≤ 1/1000) : 0 < d := by
  have h : 1/8 ≤ L*I := by nlinarith
  by_contra! hle
  linarith [le_abs_self (G-3*L*I/4), neg_le_abs (d*M+Gv-L*I), mul_nonpos_of_nonpos_of_nonneg hle hM]

theorem peak_tangent (y : ℝ) (hy : 0 ≤ y) :
    2 + 5/2*(y-1) ≤ y*(1+√y) := by
  have hp : 0 ≤ (√y-1)^2*(2*√y+1) := by positivity
  have hs := Real.sq_sqrt hy
  nlinarith only [hp, hs, congrArg (fun z => z*√y) hs]

/-- A′ (11), with the fourth-moment normalization. -/
theorem signed_first_bounds (s G : ℝ) (hv : G ≤ 9*s/2+1)
    (hz : s^2 ≤ G+69*s+11) : s < 80 ∧ G < 400 := by
  have hs : s < 80 := by
    by_contra! h
    nlinarith
  exact ⟨hs, by linarith⟩

/-- A′ (13). X, Y, W are the v²h, vh² and h³ moments, Z the cubic
correction paired with v. Both signs of detuning are allowed at entry. -/
theorem signed_moments (b c G Gv d M I X Y W Z E R σ : ℝ)
    (hb : |b| ≤ 3/2) (hc : |c| ≤ 1/2)
    (hi : |1-3*I/4| ≤ 720*σ)
    (hx : |X-5*b*I/12| ≤ 3000*σ) (hy : |Y| ≤ 45000*σ)
    (hw : |W| ≤ 116000*σ) (hz : |Z| ≤ 960*σ)
    (he : |E| ≤ 2*σ) (hr : |R| ≤ 2*σ)
    (hv : G = b/2*(3*X+3*Y+W)+3*c/4+E)
    (ht : d*M+Gv = b*(2*X+Y)+c*(3*I/4+Z)+R) :
    |G-3*effective b c*I/4| ≤ 10^6*σ ∧ |d*M+Gv-effective b c*I| ≤ 10^6*σ := by
  have hσ : 0 ≤ σ := by linarith [abs_nonneg E]
  have hx' : |b*(X-5*b*I/12)| ≤ 3/2*(3000*σ) := by
    rw [abs_mul]
    exact mul_le_mul hb hx (abs_nonneg _) (by norm_num)
  have hy' : |b*Y| ≤ 3/2*(45000*σ) := by
    rw [abs_mul]
    exact mul_le_mul hb hy (abs_nonneg _) (by norm_num)
  have hw' : |b*W| ≤ 3/2*(116000*σ) := by
    rw [abs_mul]
    exact mul_le_mul hb hw (abs_nonneg _) (by norm_num)
  have hz' : |c*Z| ≤ 1/2*(960*σ) := by
    rw [abs_mul]
    exact mul_le_mul hc hz (abs_nonneg _) (by norm_num)
  have hi' : |c*(1-3*I/4)| ≤ 1/2*(720*σ) := by
    rw [abs_mul]
    exact mul_le_mul hc hi (abs_nonneg _) (by norm_num)
  unfold effective
  rw [abs_le, abs_le]
  simp only [abs_le] at hx' hy' hw' hz' hi' he hr
  constructor <;> constructor <;> linarith only [hv,ht,hx',hy',hw',hz',hi',he,hr,hσ]

theorem signed_consequences (G Gv d M I L a σ : ℝ)
    (hσ : 0 ≤ σ) (hσ' : σ ≤ 1/10^9)
    (hM : 0 ≤ M) (hm : 1-6400*σ^2 ≤ a^2*M) (hi : |1-3*I/4| ≤ 720*σ)
    (hi' : I ≤ 2) (hl : 1/8 ≤ L) (hl' : L ≤ 3/2) (hv : Gv ≤ G) (hv' : 0 ≤ Gv)
    (hg : |G-3*L*I/4| ≤ 10^6*σ) (ht : |d*M+Gv-L*I| ≤ 10^6*σ) :
    0 < d ∧ d ≤ 8*a^2 ∧ G < 3 := by
  have hI : 1 ≤ I := by linarith [le_abs_self (1-3*I/4)]
  have hd := positive_detuning G Gv d M I L hI hM hl hv (by linarith) (by linarith)
  have hu : L*I ≤ 3 := by nlinarith
  have hvd : d*M ≤ 4 := by linarith [le_abs_self (d*M+Gv-L*I)]
  have hlm : 1/2 ≤ a^2*M := by nlinarith
  refine ⟨hd, ?_, by linarith [le_abs_self (G-3*L*I/4)]⟩
  nlinarith only [mul_le_mul_of_nonneg_left hlm hd.le,
    mul_le_mul_of_nonneg_left hvd (sq_nonneg a)]

theorem quartic_endpoint (d a m L b : ℝ) (ha : 0 < a) (hm : m*a ≤ 1/10^10)
    (hl : 1 ≤ L) (hb : 1 ≤ b)
    (hd : d ≤ a^2*(L*(1-2*b*a/3)+10^9*m*a^2)) : d < L*a^2 := by
  have hc : 1 ≤ L*b := by nlinarith
  have he : L*(1-2*b*a/3)+10^9*m*a^2 < L := by
    nlinarith only [ha, mul_le_mul_of_nonneg_right hc ha.le,
      mul_le_mul_of_nonneg_right hm ha.le]
  exact hd.trans_lt ((mul_lt_mul_of_pos_left he (sq_pos_of_pos ha)).trans_eq (mul_comm _ _))

theorem peak_correction (y t σ : ℝ) (hy : 0 ≤ y) (ht : 0 ≤ t) (ht' : t ≤ σ/2)
    (h : y + t*y*(1+√y) ≤ 1+60000*σ^2) :
    y ≤ 1-2*t+60002*σ^2 := by
  by_cases hu : y ≤ 1-2*t
  · linarith [sq_nonneg σ]
  have hm := mul_le_mul_of_nonneg_left (peak_tangent y hy) ht
  have hl := mul_le_mul_of_nonneg_left (le_of_not_ge hu) ht
  nlinarith only [hm, hl, h, pow_le_pow_left₀ ht ht' 2, sq_nonneg σ]

theorem detuning_correction (I y M a b d L σ : ℝ) (ha : 0 < a) (ha' : a ≤ σ)
    (hb : 0 ≤ b) (hb' : b ≤ 3/2) (hl : 0 ≤ L) (hl' : L ≤ 3/2)
    (hm : 1/2 ≤ a^2*M) (hi : 0 ≤ I) (hy : y = I/(a^2*M))
    (hpeak : y + b*a/3*y*(1+√y) ≤ 1+60000*σ^2)
    (hd : d*M ≤ L*I+3*10^6*σ^2) :
    d ≤ a^2*(L*(1-2*b*a/3)+10^9*σ^2) := by
  have hp : 0 < a^2*M := by linarith
  have hm' : 0 < M := pos_of_mul_pos_right hp (sq_nonneg a)
  have hy' := peak_correction y (b*a/3) σ (hy.symm ▸ div_nonneg hi hp.le)
    (by positivity) (by nlinarith) hpeak
  rw [hy, div_le_iff₀ hp] at hy'
  have hu : L*σ^2 ≤ 3/2*σ^2 := mul_le_mul_of_nonneg_right hl' (sq_nonneg σ)
  have hsmall := mul_le_mul_of_nonneg_right hm (sq_nonneg σ)
  apply le_of_mul_le_mul_right _ hm'
  nlinarith only [mul_le_mul_of_nonneg_left hy' hl, hd, hsmall, sq_nonneg σ,
    mul_le_mul_of_nonneg_right hu hp.le]

/-- A′ (15). Dimensionless frequencies x = n/m, y = j/m, with the larger
absolute frequency listed first. -/
theorem divisor_difference (x y ω : ℝ) (hw : 3/4 ≤ ω^2)
    (hxy : |x+y| = 1) (hx : 9/10 ≤ |x|) :
    1/2 ≤ |(1-(x*ω)^2) - (1-(y*ω)^2)| := by
  have hd : 4/5 ≤ |x-y| := by
    have hu := abs_add_le (x+y) (x-y)
    rw [show x+y+(x-y) = 2*x by ring, abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 2)] at hu
    linarith
  rw [show (1-(x*ω)^2) - (1-(y*ω)^2) = -(ω^2*(x+y)*(x-y)) by ring,
    abs_neg, abs_mul, abs_mul, abs_of_nonneg (sq_nonneg _), hxy]
  nlinarith

theorem projected_refinement (b c Gv d M I X Y Z R σ a g : ℝ)
    (hb : |b| ≤ 3/2) (hc : |c| ≤ 1/2)
    (ha : 0 ≤ a) (ha' : a ≤ σ) (hv : Gv = g^2)
    (hx : |X-5*b*I/12| ≤ 50000*σ^2 + 6*a*g)
    (hy : |Y| ≤ 500000*σ^2 + 48*a*g)
    (hz : |Z| ≤ 90000*σ^2) (hr : |R| ≤ 2*a^2)
    (ht : d*M+Gv = b*(2*X+Y)+c*(3*I/4+Z)+R) :
    d*M ≤ effective b c*I+3*10^6*σ^2 := by
  have hx' : |b*(X-5*b*I/12)| ≤ 3/2*(50000*σ^2 + 6*a*g) := by
    rw [abs_mul]
    exact mul_le_mul hb hx (abs_nonneg _) (by norm_num)
  have hy' : |b*Y| ≤ 3/2*(500000*σ^2 + 48*a*g) := by
    rw [abs_mul]
    exact mul_le_mul hb hy (abs_nonneg _) (by norm_num)
  have hz' : |c*Z| ≤ 1/2*(90000*σ^2) := by
    rw [abs_mul]
    exact mul_le_mul hc hz (abs_nonneg _) (by norm_num)
  simp only [abs_le] at hx' hy' hz' hr
  unfold effective
  nlinarith only [hx'.2,hy'.2,hz'.2,hr.2,hv,ht,sq_nonneg (g-45*a),
    pow_le_pow_left₀ ha ha' 2,sq_nonneg σ]

/-- Probability moment inequality used in the test at the peaks. -/
theorem third_moment {α : Type*} [MeasurableSpace α] (μ : Measure α) [IsProbabilityMeasure μ]
    (R : α → ℝ) (hR : ∀ᵐ x ∂μ, 0 ≤ R x)
    (h₂ : Integrable (fun x => R x ^ 2) μ) (h₃ : Integrable (fun x => R x ^ 3) μ) :
    (∫ x, R x ^ 2 ∂μ)*√(∫ x, R x ^ 2 ∂μ) ≤ ∫ x, R x ^ 3 ∂μ := by
  let t := √(∫ x, R x ^ 2 ∂μ)
  have ht : 0 ≤ t := Real.sqrt_nonneg _
  have ht' : t^2 = ∫ x, R x ^ 2 ∂μ :=
    Real.sq_sqrt (integral_nonneg (fun _ => sq_nonneg _))
  have hm : ∀ᵐ x ∂μ, 3*t*(R x^2) - t^3 ≤ 2*(R x^3) := by
    filter_upwards [hR] with x hx
    nlinarith only [mul_nonneg (sq_nonneg (R x-t)) (show 0 ≤ 2*R x+t by linarith)]
  have he := integral_mono_ae ((h₂.const_mul (3*t)).sub (integrable_const (t^3)))
    (h₃.const_mul 2) hm
  simp only [Pi.sub_apply] at he
  rw [integral_sub (h₂.const_mul (3*t)) (integrable_const (t^3)), integral_const_mul,
    integral_const, integral_const_mul, probReal_univ, one_smul] at he
  change (∫ x, R x ^ 2 ∂μ)*t ≤ _
  rw [← ht'] at he ⊢
  linarith

theorem peak_normalize (I J M a b y σ : ℝ) (hb : 0 ≤ b) (hm : 1/2 ≤ a^2*M)
    (hy : y = I/(a^2*M)) (hj : a*I*(1+√y) ≤ J)
    (hp : I-a^2*M+b/3*J ≤ 30000*σ^2) :
    y + b*a/3*y*(1+√y) ≤ 1+60000*σ^2 := by
  have hM : 0 < a^2*M := by linarith
  rw [eq_div_iff hM.ne'] at hy
  rw [← hy] at hj hp
  apply le_of_mul_le_mul_right _ hM
  nlinarith only [hp, mul_le_mul_of_nonneg_left hj hb,
    mul_le_mul_of_nonneg_right hm (sq_nonneg σ)]

theorem signed_refinement (b c M I J d X Y Z R σ a g : ℝ)
    (hb : 0 ≤ b) (hb' : b ≤ 3/2) (hc : |c| ≤ 1/2)
    (hl : 0 ≤ effective b c) (hl' : effective b c ≤ 3/2)
    (ha : 0 < a) (ha' : a ≤ σ)
    (hm : 1/2 ≤ a^2*M) (hi : 0 ≤ I)
    (hx : |X-5*b*I/12| ≤ 50000*σ^2 + 6*a*g)
    (hy : |Y| ≤ 500000*σ^2 + 48*a*g)
    (hz : |Z| ≤ 90000*σ^2) (hr : |R| ≤ 2*a^2)
    (ht : d*M+g^2 = b*(2*X+Y)+c*(3*I/4+Z)+R)
    (hj : a*I*(1+√(I/(a^2*M))) ≤ J)
    (hp : I-a^2*M+b/3*J ≤ 30000*σ^2) :
    d ≤ a^2*(effective b c*(1-2*b*a/3)+10^9*σ^2) := by
  have hd := projected_refinement b c (g^2) d M I X Y Z R σ a g
    ((abs_of_nonneg hb).trans_le hb') hc ha.le ha' rfl hx hy hz hr ht
  have hpeak := peak_normalize I J M a b _ σ hb hm rfl hj hp
  exact detuning_correction I _ M a b d (effective b c) σ ha ha' hb hb' hl hl' hm hi rfl hpeak hd

/-! R7. Quantitative absorption, with separate endpoint and supremum tests. -/

theorem radial_absorb (A I K S E L : ℝ)
    (hK : 0 ≤ K) (hI : 0 ≤ I) (hL : 1/8 ≤ L)
    (hS : S ≤ K+A/4) (hE : E ≤ (A+I)/64)
    (hsup : A ≤ 1 + S + E) (hend : |2*L*I - S| ≤ E) :
    A + I ≤ 8*(1+K) := by
  have ht := le_abs_self (2*L*I-S)
  have hi : I/4 ≤ S + E := by nlinarith
  linarith

/-! Normalized differences. In the limit a cosine perturbation and a sine
perturbation see different potentials. -/

theorem linearized_modes (b c p q : ℝ) :
    2*b^2*((1/2-1/12)*p + 2*(1/2-1/12)*p) + 3*c*(3*p/4) =
      3*effective b c*p ∧
    2*b^2*((1/2+1/12)*q - 2*q/12) + 3*c*(q/4) = effective b c*q := by
  unfold effective
  constructor <;> ring

/-- R11 for the quartics, including the center correction. -/
theorem divided_source (b c W U V L D v ε z j : ℝ) (hd : D ≠ 0)
    (hl : L = b*(W+U)+c*(W^2+W*U+U^2)) (hw : W-U = D*(v+ε*z+j)) :
    ((b*W^2+c*W^3)-(b*U^2+c*U^3)-(2*b*V+3*c*V^2)*D*j)/D =
      L*(v+ε*z) + (L-(2*b*V+3*c*V^2))*j := by
  rw [hl]
  field_simp
  linear_combination (b*(W+U)+c*(W^2+W*U+U^2))*hw

/-- Backward Gronwall after the tail contribution is included in η. -/
theorem backward_core (z : ℝ → ℝ) (R C η : ℝ) (hz : Continuous z) (hc : 0 ≤ C)
    (h : ∀ x ∈ Set.Icc (0:ℝ) R, z x ≤ η + C*(∫ t in x..R, z t)) :
    ∀ x ∈ Set.Icc (0:ℝ) R, z x ≤ η*Real.exp (C*(R-x)) := by
  let w (x : ℝ) := η + C * ∫ t in x..R, z t
  have hw (x : ℝ) : HasDerivAt w (C*(-z x)) x := by
    exact ((intervalIntegral.integral_hasDerivAt_left
      (hz.intervalIntegrable x R) (hz.stronglyMeasurableAtFilter _ _) hz.continuousAt).const_mul C).const_add η
  let F (x : ℝ) := Real.exp (C*x)*w x
  have hF (x : ℝ) : HasDerivAt F (Real.exp (C*x)*C*w x + Real.exp (C*x)*(C*(-z x))) x := by
    simpa only [mul_one] using! (((hasDerivAt_id' x).const_mul C).exp.mul (hw x))
  have hm : MonotoneOn F (Set.Icc (0:ℝ) R) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc _ _)
      (fun x _ => (hF x).continuousAt.continuousWithinAt)
      (fun x _ => (hF x).hasDerivWithinAt)
    intro x hx
    have hu : z x ≤ w x := h x (interior_subset hx)
    nlinarith only [mul_le_mul_of_nonneg_left hu (mul_nonneg (Real.exp_pos (C*x)).le hc)]
  intro x hx
  have h₁ := hm hx (Set.right_mem_Icc.mpr (hx.1.trans hx.2)) hx.2
  have he : F R = Real.exp (C*R)*η := by simp [F, w]
  rw [he] at h₁
  apply (h x hx).trans
  rw [mul_sub, Real.exp_sub, ← mul_div_assoc, le_div_iff₀ (Real.exp_pos _)]
  change w x * Real.exp (C*x) ≤ η*Real.exp (C*R)
  rw [mul_comm, mul_comm η]
  exact h₁

theorem tail_integral (x : ℝ) (hx : 0 ≤ x) :
    IntegrableOn (fun t : ℝ => 1/(1+t)^2) (Set.Ioi x) ∧
    (∫ t in Set.Ioi x, 1/(1+t)^2) = 1/(1+x) := by
  have hd : ∀ t ∈ Set.Ici x, HasDerivAt (fun y : ℝ => -(1+y)⁻¹) (1/(1+t)^2) t := by
    intro t ht
    have hp : 0 < 1+t := by linarith [show x ≤ t from ht]
    simpa only [neg_div, neg_neg] using! (((hasDerivAt_id' t).const_add 1).inv hp.ne').neg
  have ht : Tendsto (fun y : ℝ => -(1+y)⁻¹) atTop (𝓝 0) := by
    have ht' : Tendsto (fun y : ℝ => 1+y) atTop atTop :=
      tendsto_atTop_mono (fun y => show id y ≤ 1+y by simp) tendsto_id
    simpa using (tendsto_inv_atTop_zero.comp ht').neg
  have hpos : ∀ t ∈ Set.Ioi x, (0:ℝ) ≤ 1/(1+t)^2 := by intros; positivity
  exact ⟨integrableOn_Ioi_deriv_of_nonneg' hd hpos ht,
    by simpa using integral_Ioi_of_hasDerivAt_of_nonneg' hd hpos ht⟩

/-- R14. The LUB hypothesis expresses finiteness of the initial weighted norm.
No smallness is assumed of this norm. -/
theorem tail_absorb (z : ℝ → ℝ) (R η M : ℝ) (hr : 0 ≤ R) (hz : Continuous z)
    (hz₀ : ∀ t ≥ R, 0 ≤ z t)
    (hs : IsLUB ((fun t => (1+t)*z t) '' Set.Ici R) M)
    (h : ∀ x ≥ R, z x ≤ η/(1+x) + (1/2)*(∫ t in Set.Ioi x, z t/(1+t))) :
    M ≤ 2*η := by
  have hu : M ≤ η + M/2 := by
    apply hs.2
    rintro _ ⟨x,hx,rfl⟩
    have hx' : 0 ≤ x := hr.trans hx
    have hp : 0 < 1+x := by positivity
    obtain ⟨hint,hval⟩ := tail_integral x hx'
    have hmaj : ∀ᵐ t ∂volume.restrict (Set.Ioi x), ‖z t/(1+t)‖ ≤ M*(1/(1+t)^2) := by
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
      have ht' : R ≤ t := le_trans hx (Set.mem_Ioi.mp ht).le
      have ht₀ := hz₀ t ht'
      have ht₁ : 0 < 1+t := by linarith
      have ht₂ : (1+t)*z t ≤ M := hs.1 (Set.mem_image_of_mem _ ht')
      rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
      field_simp
      linarith
    have hi := hint.integrable.const_mul M
    have hj : IntegrableOn (fun t => z t/(1+t)) (Set.Ioi x) :=
      hi.mono' (hz.measurable.div (by fun_prop)).aestronglyMeasurable hmaj
    have hle := integral_mono_ae hj hi (hmaj.mono fun t ht => (le_abs_self _).trans ht)
    rw [MeasureTheory.integral_const_mul, hval] at hle
    have h₂ : z x ≤ (η+M/2)/(1+x) := by
      apply (h x hx).trans
      rw [add_div, show M/2/(1+x)=1/2*(M*(1/(1+x))) by ring]
      linarith
    rw [le_div_iff₀ hp] at h₂
    simpa only [mul_comm (1+x)] using h₂
  linarith

/-! Q2, Q3, Q7. First positive pole. -/

theorem fast_divisor (j : ℕ) (hj : 2 ≤ j) :
    1/2 ≤ 1 - 6/(((j:ℝ)+1)*(j+2)) := by
  have hh : 2 ≤ (j:ℝ) := by exact_mod_cast hj
  have h : 6/(((j:ℝ)+1)*(j+2)) ≤ 1/2 :=
    (div_le_iff₀ (by positivity)).mpr (by nlinarith)
  linarith

theorem quartic_feedback (b c A δ : ℝ) (ha : effective b c * A^2 = 2) :
    5*b^2*A^2*δ/6 + 2*(5*b^2*A^2*δ/6) + 9*c*A^2*δ/4 = 6*δ := by
  unfold effective at ha
  linear_combination 3*δ*ha

/-- B₀ = (2bA C₁) Π₂ /(2k). Multiplying C₂ by C₁ leaves rows 1 and 3. -/
def singularPart (b A k : ℂ) (u : ℕ → ℂ) (n : ℕ) : ℂ :=
  if n = 1 ∨ n = 3 then b*A*u 2/(2*k) else 0

theorem nilpotent_part (b A k : ℂ) (u : ℕ → ℂ) :
    singularPart b A k u 2 = 0 ∧ singularPart b A k (singularPart b A k u) = 0 := by
  constructor
  · simp [singularPart]
  · funext n
    simp [singularPart]

def poleFlow (b A k : ℂ) (s : ℝ) (u : ℕ → ℂ) (n : ℕ) : ℂ :=
  u n + s*singularPart b A k u n

theorem pole_flow (b A k : ℂ) (s t : ℝ) (u : ℕ → ℂ) :
    poleFlow b A k s (poleFlow b A k t u) = poleFlow b A k (s+t) u := by
  funext n
  by_cases hn : n=1 ∨ n=3
  · simp [poleFlow, singularPart, hn]
    ring
  · simp [poleFlow, singularPart, hn]

theorem ray_bootstrap (X : ℝ → ℝ) (a T h B D : ℝ) (hat : a ≤ T)
    (hc : ContinuousOn X (Set.Icc a T)) (ha : X a ≤ h) (hh : 0 < h)
    (hsmall : 4*B*h + 8*D*h^2 < 1)
    (he : ∀ t ∈ Set.Icc a T, X t ≤ h + B*(X t)^2 + D*(X t)^3) :
    X T < 2*h := by
  by_contra! hge
  obtain ⟨t,ht,ht'⟩ := intermediate_value_Icc hat hc
    (show 2*h ∈ Set.Icc (X a) (X T) from ⟨by linarith, hge⟩)
  have he' := he t ht
  rw [ht'] at he'
  nlinarith only [he', mul_lt_mul_of_pos_right hsmall hh]

/-! Logarithmic bank remainder, including the endpoint at zero. -/

def logPrimitive (x : ℝ) : ℝ := x*((log x)^2-2*log x+3)

theorem log_cost (b : ℝ) (hb : 0 ≤ b) :
    IntervalIntegrable (fun t => 1+(log t)^2) volume 0 b ∧
    (∫ t in (0:ℝ)..b, 1+(log t)^2) = logPrimitive b := by
  have hc : ContinuousOn logPrimitive (Set.Icc 0 b) := by
    have hg : Continuous (fun x : ℝ => 4*(√x*log √x)^2-2*(x*log x)+3*x) :=
      ((continuous_const.mul ((Real.continuous_mul_log.comp Real.continuous_sqrt).pow 2)).sub
        (continuous_const.mul Real.continuous_mul_log)).add (continuous_const.mul continuous_id')
    apply hg.continuousOn.congr
    intro x hx
    dsimp [logPrimitive]
    rw [Real.log_sqrt hx.1, mul_pow (√x), Real.sq_sqrt hx.1]
    ring
  have hd : ∀ x ∈ Set.Ioo 0 b, HasDerivAt logPrimitive (1+(log x)^2) x := by
    intro x hx
    have hp := hx.1.ne'
    have h := Real.hasDerivAt_log hp
    convert! (hasDerivAt_id' x).mul (((h.pow 2).sub (h.const_mul 2)).add_const 3) using 1
    norm_num
    field_simp
    ring
  have hi : IntervalIntegrable (fun t => 1+(log t)^2) volume 0 b := by
    apply intervalIntegral.intervalIntegrable_deriv_of_nonneg (g := logPrimitive)
    · rwa [Set.uIcc_of_le hb]
    · rwa [min_eq_left hb, max_eq_right hb]
    · intros
      positivity
  exact ⟨hi, by
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le hb hc hd hi]
    simp [logPrimitive]⟩

theorem exp_cost (v a b : ℝ) (hv : 0 < v) (ha : 0 ≤ a) :
    (∫ t in a..b, Real.exp (-v*t)) ≤ 1/v := by
  have hd : ∀ t ∈ Set.uIcc a b, HasDerivAt (fun x => -Real.exp (-v*x)/v)
      (Real.exp (-v*t)) t := by
    intro t _
    convert! (((hasDerivAt_id' t).const_mul (-v)).exp.neg.div_const v) using 1
    field_simp
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd
    (by apply Continuous.intervalIntegrable; fun_prop)]
  rw [← sub_div]
  exact div_le_div_of_nonneg_right (by
    linarith [Real.exp_pos (-v*b), Real.exp_le_one_iff.mpr (show -v*a ≤ 0 by nlinarith)]) hv.le

theorem bank_estimate (v η : ℝ) (hv : 0 < v) (hη : 1/v ≤ η) (hη' : η ≤ 1) :
    (∫ t in (0:ℝ)..η, Real.exp (-v*t)*(1+(log t)^2)) ≤ (5+3*(log v)^2)/v := by
  have ha : 0 ≤ 1/v := by positivity
  have hη₀ : 0 ≤ η := ha.trans hη
  have hi (x : ℝ) (hx : 0 ≤ x) :
      IntervalIntegrable (fun t => Real.exp (-v*t)*(1+(log t)^2)) volume 0 x :=
    (log_cost x hx).1.continuousOn_mul (by fun_prop)
  have hj := (hi _ ha).symm.trans (hi _ hη₀)
  have hlow : (∫ t in (0:ℝ)..1/v, Real.exp (-v*t)*(1+(log t)^2)) ≤ logPrimitive (1/v) := by
    rw [← (log_cost _ ha).2]
    apply intervalIntegral.integral_mono_on ha (hi _ ha) (log_cost _ ha).1
    intro t ht
    have he := Real.exp_le_one_iff.mpr (show -v*t ≤ 0 by nlinarith [ht.1])
    exact mul_le_of_le_one_left (by positivity) he
  have hhigh : (∫ t in 1/v..η, Real.exp (-v*t)*(1+(log t)^2)) ≤
      (1+(log v)^2)*(1/v) := by
    apply le_trans _ (mul_le_mul_of_nonneg_left (exp_cost v (1/v) η hv ha)
      (by positivity : 0 ≤ 1+(log v)^2))
    rw [← intervalIntegral.integral_const_mul]
    apply intervalIntegral.integral_mono_on hη hj (by apply Continuous.intervalIntegrable; fun_prop)
    intro t ht
    have h₁ := Real.log_le_log (show 0 < 1/v by positivity) ht.1
    rw [one_div, Real.log_inv] at h₁
    have h₂ := Real.log_nonpos (ha.trans ht.1) (ht.2.trans hη')
    rw [mul_comm (1+_)]
    exact mul_le_mul_of_nonneg_left (by nlinarith) (Real.exp_pos _).le
  rw [← intervalIntegral.integral_add_adjacent_intervals (hi _ ha) hj]
  apply le_trans (add_le_add hlow hhigh)
  unfold logPrimitive
  rw [one_div, Real.log_inv]
  field_simp
  nlinarith [sq_nonneg (log v-1)]

/-- A bank difference after factoring out exp(-k v), valued in any real
Banach space (including a complex Banach space by restriction of scalars). -/
theorem bank_remainder {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (r : ℝ → E) (v η C : ℝ) (hv : 0 < v) (hη : 1/v ≤ η) (hη' : η ≤ 1) (hc : 0 ≤ C)
    (hi : IntervalIntegrable (fun t => Real.exp (-v*t) • r t) volume 0 η)
    (hr : ∀ t ∈ Set.Icc (0:ℝ) η, ‖r t‖ ≤ C*(1+(log t)^2)) :
    ‖∫ t in (0:ℝ)..η, Real.exp (-v*t) • r t‖ ≤ C*((5+3*(log v)^2)/v) := by
  have hη₀ : 0 ≤ η := (show 0 ≤ 1/v by positivity).trans hη
  apply le_trans (intervalIntegral.norm_integral_le_integral_norm hη₀)
  apply le_trans _ (mul_le_mul_of_nonneg_left (bank_estimate _ _ hv hη hη') hc)
  rw [← intervalIntegral.integral_const_mul]
  have hj : IntervalIntegrable (fun t => Real.exp (-v*t)*(1+(log t)^2)) volume 0 η :=
    (log_cost _ hη₀).1.continuousOn_mul (by fun_prop)
  apply intervalIntegral.integral_mono_on hη₀ hi.norm (hj.const_mul C)
  intro t ht
  rw [norm_smul, Real.norm_eq_abs, abs_of_pos (Real.exp_pos _), mul_left_comm C]
  exact mul_le_mul_of_nonneg_left (hr t ht) (Real.exp_pos _).le

/-- Scalar consequences of the independent, descending moment enclosure.
Endpoints N₋,N₊ are for 10^40 times the projected Borel numerator. -/
theorem numerator_ball (N A B L U : ℝ) (hL : 0 ≤ L) (hU : 0 < U)
    (ha : 0 < A) (hb : 0 < B) (hn : A ≤ 10^40*N ∧ 10^40*N ≤ B)
    (hl : 3*(10^7*L)^2 < A^2) (hu : B^2 < 3*(10^7*U)^2) :
    L < 10^33*(N/√3) ∧ 10^33*(N/√3) < U := by
  have hk : 0 < √3 := by positivity
  have hs : (√3)^2 = 3 := Real.sq_sqrt (by norm_num)
  have hlo : (10^7*L)*√3 < A := by
    apply (sq_lt_sq₀ (by positivity) ha.le).mp
    rw [mul_pow, hs, mul_comm]
    exact hl
  have hhi : B < (10^7*U)*√3 := by
    apply (sq_lt_sq₀ hb.le (by positivity)).mp
    rw [mul_pow, hs, mul_comm]
    exact hu
  rw [← mul_div_assoc, lt_div_iff₀ hk, div_lt_iff₀ hk]
  constructor <;> linarith only [hn.1, hn.2, hlo, hhi]

theorem displayed_numerator (N : ℝ)
    (hn : 3888271790339754478801592806495683918197 ≤ 10^40*N ∧
        10^40*N ≤ 3888271790339754478801592806495683918198) :
    224489476483508536059258700738557 < 10^33*(N/√3) ∧
        10^33*(N/√3) < 224489476483508536059258700738558 := by
  exact numerator_ball _ _ _ _ _ (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) hn (by norm_num) (by norm_num)

theorem shifted_numerator (N : ℝ)
    (hn : 92498101135107504781829217190587760364 ≤ 10^40*N ∧
        10^40*N ≤ 92498101135107504781829217190587760365) :
    5340380358988354637309720806511 < 10^33*(N/√3) ∧
        10^33*(N/√3) < 5340380358988354637309720806513 := by
  exact numerator_ball _ _ _ _ _ (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) hn (by norm_num) (by norm_num)

/-! S3, Q7 and O8. Keep the two limiting processes distinct. -/

theorem bank_tendsto_zero (r : ℝ → ℝ) (η C : ℝ)
    (hη : 0 < η) (hη' : η ≤ 1) (hc : 0 ≤ C)
    (hi : IntervalIntegrable r volume 0 η)
    (hr : ∀ t ∈ Set.Icc (0:ℝ) η, ‖r t‖ ≤ C*(1+(log t)^2)) :
    Tendsto (fun v => ∫ t in (0:ℝ)..η, Real.exp (-v*t)*r t) atTop (𝓝 0) := by
  have ht : Tendsto (fun x : ℝ => C*((5+3*(log x)^2)/x)) atTop (𝓝 0) := by
    have hu := Real.tendsto_pow_log_div_mul_add_atTop 1 0 2 one_ne_zero
    have h := ((tendsto_inv_atTop_zero.const_mul (5:ℝ)).add (hu.const_mul 3)).const_mul C
    simpa [add_mul, mul_assoc, div_eq_mul_inv] using h
  apply tendsto_zero_iff_norm_tendsto_zero.mpr
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds ht
    (Eventually.of_forall fun _ => norm_nonneg _)
  filter_upwards [eventually_gt_atTop 0, tendsto_inv_atTop_zero.eventually_lt_const hη]
    with v hv h
  have ha : 1/v ≤ η := by rw [one_div]; exact h.le
  exact bank_remainder r v η C hv ha hη' hc (hi.continuousOn_mul (by fun_prop)) hr

/-- A fixed matching distance v is selected before the small parameter ε.
No uniform joint convergence in the two parameters is needed. -/
theorem successive_limits (Y F : ℝ → ℝ) (K C : ℝ)
    (hF : Tendsto F atTop (𝓝 K))
    (hM : ∀ᶠ v in atTop, ∀ᶠ ε in 𝓝[>] (0:ℝ), |Y ε - F v| ≤ C/v) :
    Tendsto Y (𝓝[>] (0:ℝ)) (𝓝 K) := by
  apply Metric.tendsto_nhds.mpr
  intro δ hδ
  have hδ' : 0 < δ/2 := by positivity
  have ht : Tendsto (fun v : ℝ => C/v) atTop (𝓝 0) := by
    simpa only [div_eq_mul_inv, mul_zero] using tendsto_inv_atTop_zero.const_mul C
  obtain ⟨v,hv,hv',hm⟩ := ((Metric.tendsto_nhds.mp hF _ hδ').and
    ((ht.eventually_lt_const hδ').and hM)).exists
  filter_upwards [hm] with ε hε
  rw [Real.dist_eq] at hv ⊢
  exact (abs_sub_le (Y ε) (F v) K).trans_lt (by linarith)

/-- Remainder r is the difference of the regular bank values.
D collects the other contour pieces after removal of exp(-k v).
The relation hM is the matching estimate after choosing v, including the
error in the first limit, allowed to be at most one extra multiple of 1/v. -/
theorem matched_obstruction (r D F B scale : ℝ → ℝ) (K η C M : ℝ)
    (hK : K ≠ 0) (hη : 0 < η) (hη' : η ≤ 1) (hc : 0 ≤ C)
    (hi : IntervalIntegrable r volume 0 η)
    (hr : ∀ t ∈ Set.Icc (0:ℝ) η, ‖r t‖ ≤ C*(1+(log t)^2))
    (hd : Tendsto D atTop (𝓝 0))
    (hcut : ∀ᶠ v in atTop, F v = π*K + (∫ t in (0:ℝ)..η, Real.exp (-v*t)*r t) + D v)
    (hM : ∀ᶠ v in atTop, ∀ᶠ ε in 𝓝[>] (0:ℝ), |scale ε * B ε - F v| ≤ M/v) :
    Tendsto (fun ε => scale ε * B ε) (𝓝[>] (0:ℝ)) (𝓝 (π*K)) ∧
      ∀ᶠ ε in 𝓝[>] (0:ℝ), B ε ≠ 0 := by
  have h := bank_tendsto_zero r η C hη hη' hc hi hr
  have hf : Tendsto F atTop (𝓝 (π*K)) := by
    have hsum := ((tendsto_const_nhds (x := π*K)).add h).add hd
    rw [add_zero, add_zero] at hsum
    exact hsum.congr' (hcut.mono fun _ he => he.symm)
  have hy := successive_limits (fun ε => scale ε * B ε) F _ M hf hM
  refine ⟨hy, ?_⟩
  filter_upwards [hy.eventually_ne (mul_ne_zero Real.pi_ne_zero hK)] with ε hε
  exact right_ne_zero_of_mul hε

/-! S4. Evaluate the residue mean directly, without Bessel recurrences. -/

def average (f : ℝ → ℝ) : ℝ := (∫ t in (0:ℝ)..2*π, f t) / (2*π)

def moment (j : ℕ) : ℝ := ((2*j).factorial : ℝ) / (4^j * (j.factorial:ℝ)^2)

theorem moment_step (j : ℕ) :
    moment (j+1) = (2*(j:ℝ)+1)/(2*j+2) * moment j := by
  have hp := Nat.factorial_pos j
  unfold moment
  rw [show 2*(j+1)=2*j+1+1 by omega, Nat.factorial_succ (2*j+1),
    Nat.factorial_succ (2*j), Nat.factorial_succ j, pow_succ]
  push_cast
  field_simp
  ring

theorem cosine_moment (j : ℕ) :
    average (fun t => cos t ^ (2*j)) = moment j := by
  induction j with
  | zero =>
    have hp := Real.pi_pos
    simp [average, moment, Nat.factorial, show 2*π ≠ 0 by positivity]
  | succ j ih =>
    rw [moment_step, ← ih]
    unfold average
    rw [show 2*(j+1)=2*j+2 by omega, integral_cos_pow]
    simp only [sin_two_pi, sin_zero, mul_zero, sub_zero, zero_div, zero_add]
    push_cast
    ring

/-- B_c/a with the removable singularity filled in. -/
def weight (a : ℝ) : ℝ := -2*a^4 + 3*a^2 - 3/4

def weightRatio (j : ℕ) : ℝ := (j:ℝ)*(j+5)/(4*(j+1)*(j+2))

theorem weighted_moment (j : ℕ) :
    average (fun t => weight (cos t) * cos t ^ (2*j)) =
      weightRatio j * moment j := by
  calc
    _ = -2*average (fun t => cos t ^ (2*(j+1+1))) +
        3*average (fun t => cos t ^ (2*(j+1))) -
        3/4*average (fun t => cos t ^ (2*j)) := by
      unfold average
      have ht (t : ℝ) :
          weight (cos t) * cos t ^ (2*j) =
            -2*cos t ^ (2*(j+1+1)) + 3*cos t ^ (2*(j+1)) - 3/4*cos t ^ (2*j) := by
        unfold weight
        rw [show 2*(j+1+1)=2*j+4 by omega, show 2*(j+1)=2*j+2 by omega,
          pow_add, pow_add]
        ring
      simp only [ht]
      rw [intervalIntegral.integral_sub, intervalIntegral.integral_add,
        intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
        intervalIntegral.integral_const_mul]
      · ring
      all_goals apply Continuous.intervalIntegrable; fun_prop
    _ = _ := by
      rw [cosine_moment, cosine_moment, cosine_moment, moment_step (j+1), moment_step j]
      unfold weightRatio
      push_cast
      field_simp
      ring

theorem sinc_hasSum (z : ℝ) :
    HasSum (fun j : ℕ => (-1:ℝ)^j*z^(2*j)/((2*j+1).factorial:ℝ)) (sinc z) := by
  by_cases hz : z = 0
  · subst z
    have h := hasSum_single (f := fun j : ℕ => (-1:ℝ)^j*0^(2*j)/((2*j+1).factorial:ℝ)) 0
      (by intro j hj; simp [zero_pow (show 2*j ≠ 0 by omega)])
    simpa [Nat.factorial] using h
  · rw [sinc_of_ne_zero hz]
    apply ((Real.hasSum_sin z).div_const z).congr_fun
    intro j
    rw [pow_succ]
    field_simp

def residueTerm (j : ℕ) : ℝ := 16*(j:ℝ)*(-8)^j / ((2*j+1).factorial:ℝ)

def residueWave (j : ℕ) (t : ℝ) : ℝ := residueTerm j * (weight (cos t)*cos t^(2*j))

def residueIntegrand (t : ℝ) : ℝ :=
  -8 * weight (cos t) * (sinc (√8*cos t) - cos (√8*cos t))

def residueMean : ℝ := average residueIntegrand

theorem residue_expansion (t : ℝ) :
    HasSum (fun j : ℕ => residueWave j t) (residueIntegrand t) := by
  apply (((sinc_hasSum (√8*cos t)).sub (Real.hasSum_cos _)).mul_left
    (-8*weight (cos t))).congr_fun
  intro j
  unfold residueWave residueTerm
  have hp := Nat.factorial_pos (2*j)
  rw [Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one, Nat.cast_mul, Nat.cast_ofNat,
    mul_pow (√8), pow_mul (√8), Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 8),
    show (-8:ℝ)= -1*8 by norm_num, mul_pow]
  field_simp
  ring

theorem residue_summable : Summable (fun j => |residueTerm j|) := by
  have hc := (Real.hasSum_cos (√8)).summable
  have hs := (sinc_hasSum (√8)).summable
  apply Summable.abs
  apply ((hs.sub hc).mul_left (-8)).congr
  intro j
  simp only [residueTerm]
  have hp := Nat.factorial_pos (2*j)
  rw [Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one, Nat.cast_mul, Nat.cast_ofNat,
    pow_mul (√8), Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 8),
    show (-8:ℝ)= -1*8 by norm_num, mul_pow]
  field_simp
  ring

theorem residue_domination (j : ℕ) (t : ℝ) :
    ‖residueWave j t‖ ≤ 10*|residueTerm j| := by
  have h := abs_cos_le_one t
  have h₂ : cos t ^ 2 ≤ 1 := by nlinarith [sq_abs (cos t), abs_nonneg (cos t)]
  have hw : |weight (cos t)| ≤ 10 := by
    unfold weight
    rw [abs_le]
    constructor <;> nlinarith [sq_nonneg ((cos t)^2)]
  rw [residueWave, Real.norm_eq_abs, abs_mul, abs_mul, abs_pow, mul_comm 10]
  exact mul_le_mul_of_nonneg_left (by
    simpa using mul_le_mul hw (pow_le_one₀ (abs_nonneg _) h : |cos t|^(2*j) ≤ 1)
      (by positivity) (by norm_num)) (abs_nonneg _)

theorem residue_integral_series :
    HasSum (fun j => residueTerm j * (weightRatio j * moment j)) residueMean := by
  have hi : HasSum (fun j => ∫ t in (0:ℝ)..2*π, residueWave j t)
      (∫ t in (0:ℝ)..2*π, residueIntegrand t) := by
    apply intervalIntegral.hasSum_integral_of_dominated_convergence
      (fun j _ => 10*|residueTerm j|)
    · intro j
      apply Continuous.aestronglyMeasurable
      unfold residueWave weight
      fun_prop
    · exact fun j => ae_of_all _ fun t _ => residue_domination j t
    · exact ae_of_all _ fun _ _ => residue_summable.mul_left _
    · exact intervalIntegrable_const
    · exact ae_of_all _ fun t _ => residue_expansion t
  apply (hi.div_const (2*π)).congr_fun
  intro j
  rw [← weighted_moment, average]
  simp only [residueWave, intervalIntegral.integral_const_mul]
  ring

/-- Difference between the direct residue and the collected series telescopes. -/
def correction (j : ℕ) : ℝ := ((-2:ℝ)^j/(j.factorial:ℝ)^2) * (8*j/(j+1))

theorem residue_collect (j : ℕ) :
    residueTerm j * (weightRatio j * moment j) - (-1)^j*mag j =
      correction (j+1) - correction j := by
  have hp := Nat.factorial_pos j
  have hp' := Nat.factorial_pos (2*j)
  unfold residueTerm weightRatio moment mag bracket correction
  rw [Nat.factorial_succ (2*j), Nat.factorial_succ j, pow_succ (-2:ℝ),
    show (-8:ℝ)=(-2)*4 by norm_num, mul_pow, show (-2:ℝ) = -1*2 by norm_num,
    mul_pow]
  push_cast
  field_simp
  ring

theorem correction_zero : Tendsto correction atTop (𝓝 0) := by
  apply Summable.tendsto_atTop_zero
  apply (summable_nat_add_iff 2).mp
  apply summable_norm_iff.mp
  apply Summable.of_nonneg_of_le (fun _ => norm_nonneg _) _ (sg_summable.mul_left 2)
  intro j
  have hb : 8*((j+2:ℕ):ℝ) / (((j+2:ℕ):ℝ)+1) ≤ 2*bracket (j+2) := by
    have hu : 8*((j+2:ℕ):ℝ) / (((j+2:ℕ):ℝ)+1) ≤ 8 :=
      (div_le_iff₀ (by positivity)).mpr (by linarith)
    linarith [(bracket_range (j+2) (by omega)).1]
  rw [Real.norm_eq_abs, correction, abs_mul, abs_div, abs_pow, abs_neg,
    abs_of_pos (by norm_num : (0:ℝ) < 2), abs_of_nonneg (sq_nonneg _),
    abs_of_nonneg (by positivity : 0 ≤ 8*((j+2:ℕ):ℝ) / (((j+2:ℕ):ℝ)+1)), mag]
  exact (mul_le_mul_of_nonneg_left hb (by positivity)).trans_eq (by ring)

theorem collected_series : HasSum (fun j : ℕ => (-1:ℝ)^j*mag j) sgJump := by
  apply (hasSum_nat_add_iff' 2).mp
  have h : (sgJump - ∑ i ∈ Finset.range 2, (-1:ℝ)^i * mag i) =
      ∑' n : ℕ, (-1:ℝ)^n * mag (n+2) := by
    unfold sgJump
    norm_num [Finset.sum_range_succ, show mag 0 = 8 by norm_num [mag, bracket, Nat.factorial],
      show mag 1 = 16 by norm_num [mag, bracket, Nat.factorial]]
  rw [h]
  apply sg_summable.alternating.hasSum.congr_fun
  intro j
  rw [pow_add]
  ring

theorem residue_mean_eq_series : residueMean = sgJump := by
  have h := (residue_integral_series.sub collected_series).tendsto_sum_nat
  simp only [residue_collect, Finset.sum_range_sub,
    show correction 0 = 0 by norm_num [correction], sub_zero] at h
  exact sub_eq_zero.mp (tendsto_nhds_unique h correction_zero)

/- Exact rational enclosure of the angular residue with the printed 100 decimals. -/
set_option maxRecDepth 4096 in
set_option maxHeartbeats 2600000 in
theorem residue_ball :
    -12024356221110640704347244289211301879930726659358246796886426435792556717185781813508574936924315319 <
      10^100*residueMean ∧
    10^100*residueMean <
      -12024356221110640704347244289211301879930726659358246796886426435792556717185781813508574936924315318 := by
  rw [residue_mean_eq_series, sgJump]
  have hm : Antitone (fun n : ℕ => mag (n+2)) := by
    apply antitone_nat_of_succ_le
    intro n
    exact (mag_step (n+2) (by omega)).trans (by linarith [mag_pos (n+2) (by omega)])
  have hu := hm.tendsto_le_alternating_series sg_summable.tendsto_alternating_series_tsum 24
  have hl := hm.alternating_series_le_tendsto sg_summable.tendsto_alternating_series_tsum 25
  norm_num [Finset.sum_range_succ, mag, bracket, Nat.factorial] at hu hl ⊢
  constructor <;> linarith only [hu, hl]

end Breathers
