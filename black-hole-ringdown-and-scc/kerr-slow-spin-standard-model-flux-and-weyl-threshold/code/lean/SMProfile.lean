import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic

/-!
Small-spin profile F_SM(xi) = F_2 + F_1 + N F_{1/2} of the reduced Kerr inner-horizon problem.
Lean checks algebra, thermal signs, the thresholds and the cover. The Arb rows, the six-run enclosures of the
off-equator constants, the matching error and the ODE analysis enter as hypotheses.
The cover argument (chain, tile, seam, inverse weight) adapts the earlier two-chart proof.
-/
namespace SMProfile
open Real

/-! ### Bose and Fermi kernels -/

/-- Photon flux law `A(1-r)=t` turns the mode number into one value of the radial function. -/
theorem photon_number (A r t : ℝ) (hr : 1 - r ≠ 0) (h : A * (1 - r) = t) : t * (r / (1 - r)) = A - t := by
  field_simp; linear_combination (-1) * h

/-- Weyl flux law `A(1+r)=1`. The occupation is `1-A`. -/
theorem weyl_number (A r : ℝ) (hr : 1 + r ≠ 0) (h : A * (1 + r) = 1) : r / (1 + r) = 1 - A := by
  field_simp; linear_combination h

theorem bose_shift (q : ℝ) (hq : 1 - q ≠ 0) : 1 / (1 - q) = 1 + q / (1 - q) := by field_simp; ring
theorem fermi_shift (q : ℝ) (hq : 1 + q ≠ 0) : 1 / (1 + q) = 1 - q / (1 + q) := by field_simp; ring

/-- D_1 = |S_1(0)|^2 - t/(1-e^{-2 pi t}). -/
theorem photon_kernel (A r t q : ℝ) (hr : 1 - r ≠ 0) (hq : 1 - q ≠ 0) (h : A * (1 - r) = t) :
    t * (r / (1 - r) - q / (1 - q)) = A - t / (1 - q) := by
  have h1 := photon_number A r t hr h
  have h2 := bose_shift q hq
  have h3 : t / (1 - q) = t + t * (q / (1 - q)) := by rw [div_eq_mul_one_div, h2]; ring
  rw [h3, mul_sub, h1]; ring

/-- D_{1/2} = t/(1+e^{-2 pi t}) - t |S_{1/2}(0)|^2. -/
theorem weyl_kernel (A r t q : ℝ) (hr : 1 + r ≠ 0) (hq : 1 + q ≠ 0) (h : A * (1 + r) = 1) :
    t * (r / (1 + r) - q / (1 + q)) = t / (1 + q) - t * A := by
  have h1 := weyl_number A r hr h
  have h2 := fermi_shift q hq
  have h3 : t / (1 + q) = t - t * (q / (1 + q)) := by rw [div_eq_mul_one_div, h2]; ring
  rw [h3, h1]; ring

/-- Photon loss never exceeds the Planck charge (positive frequency). -/
theorem photon_floor (r t q : ℝ) (ht : 0 ≤ t) (h0 : 0 ≤ r) (h1 : r < 1) :
    -(t * (q / (1 - q))) ≤ t * (r / (1 - r) - q / (1 - q)) := by
  have : 0 ≤ t * (r / (1 - r)) := mul_nonneg ht (div_nonneg h0 (by linarith))
  linarith [mul_sub t (r / (1 - r)) (q / (1 - q))]

/-- Photon loss for t = -v < 0: only `|S(0)|^2 ≥ 0` is used. Here `x = e^{2 pi v} > 1`. -/
theorem photon_floor_neg (A v x : ℝ) (hA : 0 ≤ A) :
    -(v / (x - 1)) ≤ A - (-v) / (1 - x) := by
  have : (-v) / (1 - x) = v / (x - 1) := by rw [← neg_sub x 1, neg_div_neg_eq]
  rw [this]; linarith

/-- Weyl loss never exceeds the Fermi charge, for t ≥ 0. -/
theorem weyl_floor_pos (A t q : ℝ) (ht : 0 ≤ t) (hq : 0 < 1 + q) (hA : A ≤ 1) :
    -(t * (q / (1 + q))) ≤ t / (1 + q) - t * A := by
  have h2 := fermi_shift q hq.ne'
  have h3 : t / (1 + q) = t - t * (q / (1 + q)) := by rw [div_eq_mul_one_div, h2]; ring
  nlinarith [mul_nonneg ht (sub_nonneg.mpr hA)]

/-- The same for t = -v ≤ 0, where only A ≥ 0 is used. Here `x = e^{2 pi v}`. -/
theorem weyl_floor_neg (A v x : ℝ) (hv : 0 ≤ v) (hA : 0 ≤ A) :
    -(v / (1 + x)) ≤ (-v) / (1 + x) - (-v) * A := by
  have := mul_nonneg hv hA
  rw [neg_div]; linarith

/-- Fermi from Bose: 1/(x+1) = 1/(x-1) - 2/(x^2-1). -/
theorem fermi_from_bose (x : ℝ) (h1 : x - 1 ≠ 0) (h2 : x + 1 ≠ 0) :
    1 / (x + 1) = 1 / (x - 1) - 2 / (x ^ 2 - 1) := by
  have h3 : x ^ 2 - 1 ≠ 0 := by
    have : x ^ 2 - 1 = (x - 1) * (x + 1) := by ring
    rw [this]; exact mul_ne_zero h1 h2
  field_simp; ring

/-- With weight t^2 dt the subtraction gives the factor 3/4 per reflectionless level. -/
theorem three_quarters (z : ℝ) : z - 2 * (z * (1 / 2) ^ 3) = 3 / 4 * z := by ring

/-- The Fermi charge is below the Bose charge at every t > 0. -/
theorem fermi_lt_bose (t : ℝ) (ht : 0 < t) :
    t / (exp (2 * π * t) + 1) < t / (exp (2 * π * t) - 1) := by
  have : 1 < exp (2 * π * t) := by
    rw [Real.one_lt_exp_iff]; positivity
  exact div_lt_div_of_pos_left ht (by linarith) (by linarith)

/-- On the ridge t = 0 the Fermi charge vanishes. The Bose charge tends to 1/(2 pi). -/
theorem fermi_ridge : (0 : ℝ) / (exp (2 * π * 0) + 1) = 0 := by simp

/-! ### Positivity of the Teukolsky–Starobinsky factor by supersymmetric factorization -/

/-- Weyl: (d+V)(-d+V) = -d^2+V^2+2u when V=u^2-a and [d,u]=1. Hence the angular energy is nonnegative. -/
theorem susy_weyl {R : Type*} [Ring R] (d u a : R) (h : d * u = u * d + 1) (ha : ∀ x : R, x * a = a * x) :
    (d + (u * u - a)) * (-d + (u * u - a)) = -(d * d) + (u * u - a) * (u * u - a) + 2 * u := by
  have h' : ∀ x : R, d * (u * x) = u * (d * x) + x := fun x => by
    rw [← mul_assoc, h, add_mul, one_mul, mul_assoc]
  have hd := ha d
  simp only [mul_add, add_mul, mul_sub, sub_mul, mul_neg, mul_assoc, h, h', hd, mul_one, two_mul]
  abel

/-- Photon: (C*)^2 C^2 = H^2 - 4a with C = -d+V, C* = d+V, H = -d^2+V^2+4u. Hence the determinant is nonnegative. -/
theorem susy_photon {R : Type*} [Ring R] (d u a : R) (h : d * u = u * d + 1) (ha : ∀ x : R, x * a = a * x) :
    (d + (u * u - a)) * ((d + (u * u - a)) * ((-d + (u * u - a)) * (-d + (u * u - a)))) =
      (-(d * d) + (u * u - a) * (u * u - a) + 4 * u) * (-(d * d) + (u * u - a) * (u * u - a) + 4 * u) - 4 * a := by
  have h' : ∀ x : R, d * (u * x) = u * (d * x) + x := fun x => by
    rw [← mul_assoc, h, add_mul, one_mul, mul_assoc]
  have hd := ha d
  have hu := ha u
  have hd' : ∀ x : R, d * (a * x) = a * (d * x) := fun x => by rw [← mul_assoc, hd, mul_assoc]
  have hu' : ∀ x : R, u * (a * x) = a * (u * x) := fun x => by rw [← mul_assoc, hu, mul_assoc]
  have e4 : (4 : R) = 1 + 1 + 1 + 1 := by norm_num
  rw [e4]
  simp only [mul_add, add_mul, mul_sub, sub_mul, mul_neg, neg_mul, mul_assoc, h, h', hd, hu, hd', hu', mul_one, one_mul,
    neg_neg, neg_add_rev, neg_sub]
  abel

/-- Photon determinant in scaled variables: beta^2+p^2/4-t = y^2(e^2-4 alpha)/4. -/
theorem photon_det (y e α : ℝ) :
    (y * e / 2) ^ 2 + (y ^ 3) ^ 2 / 4 - (α * y ^ 2 + y ^ 6 / 4) = y ^ 2 * (e ^ 2 - 4 * α) / 4 := by ring

/-- Potential floor used for every spin J=2s: V=(w^2-k)^2/p+2Jw ≥ -J^2/(2l)-2lk-l^2p. -/
theorem tilt_floor (w k p l J : ℝ) (hp : 0 < p) (hl : 0 < l) :
    -(J ^ 2 / (2 * l)) - 2 * l * k - l ^ 2 * p ≤ (w ^ 2 - k) ^ 2 / p + 2 * J * w := by
  have h1 : 0 ≤ (w ^ 2 - k - l * p) ^ 2 / p := by positivity
  have h2 : 0 ≤ (2 * l * w + J) ^ 2 / (2 * l) := by positivity
  have e1 : (w ^ 2 - k - l * p) ^ 2 / p = (w ^ 2 - k) ^ 2 / p - 2 * l * (w ^ 2 - k) + l ^ 2 * p := by field_simp; ring
  have e2 : (2 * l * w + J) ^ 2 / (2 * l) = 2 * l * w ^ 2 + 2 * J * w + J ^ 2 / (2 * l) := by field_simp; ring
  rw [e1] at h1; rw [e2] at h2; nlinarith

/-! ### Off-equator constants and the exact critical flavour number -/

/-- Outward Arb enclosures (inputs). c0 real scalar, ch Weyl, c1 photon, c2 graviton. -/
structure Limits (c0 ch c1 c2 : ℝ) : Prop where
  s0 : -0.00010852375305222578088889544 ≤ c0 ∧ c0 ≤ -0.00010852375305222578088889542
  sh : -0.00033793183274745469404101005 ≤ ch ∧ ch ≤ -0.00033793183274745469404101003
  s1 : -0.00081491886439067737561705522 ≤ c1 ∧ c1 ≤ -0.00081491886439067737561705520
  s2 : 0.19535373016151625226690549667 ≤ c2 ∧ c2 ≤ 0.19535373016151625226690549669

variable {c0 ch c1 c2 : ℝ}

theorem crit_bounds (h : Limits c0 ch c1 c2) : 575 < (c2 + c1) / (-ch) ∧ (c2 + c1) / (-ch) < 576 := by
  obtain ⟨_, ⟨a, b⟩, ⟨c, d⟩, ⟨e, f⟩⟩ := h
  have hp : 0 < -ch := by linarith
  constructor
  · rw [lt_div_iff₀ hp]; linarith
  · rw [div_lt_iff₀ hp]; linarith

/-- Sharp integer threshold off the equator: positive exactly for N ≤ 575 Weyl species. -/
theorem flavour_threshold (h : Limits c0 ch c1 c2) (N : ℕ) : 0 < c2 + c1 + N * ch ↔ N ≤ 575 := by
  obtain ⟨_, ⟨a, b⟩, ⟨c, d⟩, ⟨e, f⟩⟩ := h
  constructor
  · intro hN
    by_contra hc
    have h1 : (576 : ℝ) ≤ N := by exact_mod_cast (not_le.mp hc)
    nlinarith
  · intro hN
    have h1 : (N : ℝ) ≤ 575 := by exact_mod_cast hN
    have h0 : (0 : ℝ) ≤ N := Nat.cast_nonneg N
    nlinarith

theorem photon_threshold (h : Limits c0 ch c1 c2) (n : ℕ) : 0 < c2 + n * c1 ↔ n ≤ 239 := by
  obtain ⟨_, _, ⟨c, d⟩, ⟨e, f⟩⟩ := h
  constructor
  · intro hN
    by_contra hc
    have h1 : (240 : ℝ) ≤ n := by exact_mod_cast (not_le.mp hc)
    nlinarith
  · intro hN
    have h1 : (n : ℝ) ≤ 239 := by exact_mod_cast hN
    have h0 : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    nlinarith

theorem scalar_threshold (h : Limits c0 ch c1 c2) (n : ℕ) : 0 < c2 + n * c0 ↔ n ≤ 1800 := by
  obtain ⟨⟨a, b⟩, _, _, ⟨e, f⟩⟩ := h
  constructor
  · intro hN
    by_contra hc
    have h1 : (1801 : ℝ) ≤ n := by exact_mod_cast (not_le.mp hc)
    nlinarith
  · intro hN
    have h1 : (n : ℝ) ≤ 1800 := by exact_mod_cast hN
    have h0 : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    nlinarith

/-- Unbroken Standard Model content: 12 gauge bosons, 45 Weyl fermions, 4 real scalars. -/
theorem unbroken_sm (h : Limits c0 ch c1 c2) : 0.1699 < c2 + 12 * c1 + 45 * ch + 4 * c0 := by
  obtain ⟨⟨a, b⟩, ⟨a', b'⟩, ⟨c, d⟩, ⟨e, f⟩⟩ := h
  linarith

/-- The matter share off the equator for N = 3 lies between 0.93 and 0.94 percent. -/
theorem share_three (h : Limits c0 ch c1 c2) :
    0.0093 * c2 < -(c1 + 3 * ch) ∧ -(c1 + 3 * ch) < 0.0094 * c2 := by
  obtain ⟨_, ⟨a, b⟩, ⟨c, d⟩, ⟨e, f⟩⟩ := h
  constructor <;> linarith

/-- With the archived matching error, 576 species make the total negative at the large latitudes in question,
and 575 keep it positive. `Fh, F1, F2` are the three weighted profiles xi^3 F_s at one such xi. -/
theorem flip_at_large_xi (h : Limits c0 ch c1 c2) (Fh F1 F2 : ℝ) (hh : |Fh - ch| ≤ 3.641e-11)
    (h1 : |F1 - c1| ≤ 3.641e-11) (h2 : |F2 - c2| ≤ 3.641e-11) :
    F2 + F1 + 576 * Fh < 0 ∧ 0 < F2 + F1 + 575 * Fh := by
  obtain ⟨_, ⟨a, b⟩, ⟨c, d⟩, ⟨e, f⟩⟩ := h
  rw [abs_le] at hh h1 h2
  constructor <;> linarith [hh.1, hh.2, h1.1, h1.2, h2.1, h2.2]

/-! ### The cover of the half line -/

/-- (left, right, floor of F_2, floor of F_1, floor of F_{1/2}), ends in thousandths, floors in units 10^-6 and net of
all exterior charges. -/
abbrev Cell := ℕ × ℕ × ℤ × ℤ × ℤ
/-- Row weights in millionths: `1+3l^2/2 ≤ (1+x^2)^{3/2}` on direct rows, 1 on translated rows. -/
def wD (l : ℕ) : ℤ := 1000000 + (l : ℤ) ^ 2 + (l : ℤ) ^ 2 / 2
def wT (_ : ℕ) : ℤ := 1000000
/-- The weighted floor `c` holds for N = 0 and N = M species, hence for all N between. -/
def valid (wt : ℕ → ℤ) (c M : ℤ) (r : Cell) : Bool :=
  let (l, u, g, p, w) := r
  decide (l < u ∧ c * 1000000 ≤ (g + p) * wt l ∧ c * 1000000 ≤ (g + p + M * w) * wt l)
def chain (wt : ℕ → ℤ) (c M : ℤ) : ℕ → ℕ → List Cell → Bool
  | l, u, [] => decide (l = u)
  | l, u, r :: rs => decide (r.1 = l) && valid wt c M r && chain wt c M r.2.1 u rs

def direct : List Cell := [
  (0, 20, 16712, -3236, -2546),
  (20, 40, 17351, -3190, -2523),
  (40, 60, 17765, -3197, -2515),
  (60, 80, 18385, -3209, -2508),
  (80, 100, 19217, -3228, -2501),
  (100, 120, 20248, -3256, -2490),
  (120, 140, 21466, -3293, -2478),
  (140, 160, 22859, -3335, -2462),
  (160, 180, 24399, -3379, -2444),
  (180, 200, 26091, -3425, -2422),
  (200, 250, 21256, -4585, -2932),
  (250, 300, 25241, -4645, -2814),
  (300, 350, 29625, -4695, -2685),
  (350, 400, 33939, -4723, -2538),
  (400, 450, 37987, -4701, -2374),
  (450, 500, 41464, -4633, -2184),
  (500, 550, 44449, -4493, -1972),
  (550, 600, 46634, -4296, -1747),
  (600, 650, 48132, -4052, -1526),
  (650, 700, 48738, -3792, -1328),
  (700, 750, 48756, -3530, -1154),
  (750, 800, 48133, -3282, -1012),
  (800, 850, 46880, -3053, -899),
  (850, 900, 45286, -2836, -804),
  (900, 950, 43374, -2634, -726),
  (950, 1000, 41152, -2446, -660),
  (1000, 1100, 35454, -2827, -820),
  (1100, 1200, 30946, -2425, -699),
  (1200, 1300, 26941, -2087, -607),
  (1300, 1400, 22838, -1778, -530),
  (1400, 1500, 19489, -1531, -468),
  (1500, 1600, 16490, -1317, -415),
  (1600, 1700, 14032, -1134, -367),
  (1700, 1800, 11887, -982, -325),
  (1800, 1900, 10087, -848, -287),
  (1900, 2000, 8604, -739, -255),
  (2000, 2100, 7423, -647, -228),
  (2100, 2200, 6385, -571, -206),
  (2200, 2300, 5456, -505, -185),
  (2300, 2400, 4745, -446, -170),
  (2400, 2500, 4102, -400, -156),
  (2500, 2600, 3581, -359, -143),
  (2600, 2700, 3114, -326, -132),
  (2700, 2800, 2728, -295, -123),
  (2800, 2900, 2407, -269, -114),
  (2900, 3000, 2108, -246, -107),
  (3000, 3100, 1866, -226, -100),
  (3100, 3200, 1632, -209, -95),
  (3200, 3300, 1442, -194, -89),
  (3300, 3400, 1292, -180, -85),
  (3400, 3500, 1140, -168, -80),
  (3500, 3600, 1004, -155, -76)]

def translated : List Cell := [
  (0, 10, 54132, -4971, -2146),
  (10, 20, 53217, -3343, -1906),
  (20, 30, 51767, -3414, -1922),
  (30, 40, 50632, -3511, -1943),
  (40, 50, 49099, -3623, -1967),
  (50, 60, 48038, -3747, -1993),
  (60, 70, 46431, -3890, -2023),
  (70, 80, 45184, -4054, -2055),
  (80, 90, 43342, -4228, -2088),
  (90, 100, 42171, -4413, -2125),
  (100, 120, 20614, -5873, -2671),
  (120, 140, 22848, -5864, -2638),
  (140, 160, 23715, -5869, -2633),
  (160, 180, 24582, -5836, -2645),
  (180, 200, 26770, -5791, -2665),
  (200, 220, 26918, -5687, -2685),
  (220, 240, 27275, -5523, -2706),
  (240, 260, 28511, -5310, -2719),
  (260, 280, 29157, -5075, -2725),
  (280, 300, 30141, -4867, -2726),
  (300, 320, 31668, -4661, -2715),
  (320, 340, 33561, -4508, -2692),
  (340, 360, 35616, -4378, -2650),
  (360, 380, 37974, -4280, -2594),
  (380, 400, 39983, -4210, -2518),
  (400, 420, 42534, -4147, -2426),
  (420, 440, 45208, -4104, -2326),
  (440, 460, 47590, -4070, -2217),
  (460, 480, 50174, -4041, -2106),
  (480, 500, 52309, -4016, -1998),
  (500, 520, 54643, -3996, -1896),
  (520, 530, 67773, -3744, -1709)]

def cOne : ℤ := 10900
def cThree : ℤ := 5800
def Mmax : ℤ := 5
def cMax : ℤ := 740

/-- The three rational comparisons: one, three and `Mmax` massless Weyl species. -/
theorem direct_one : chain wD cOne 1 0 3600 direct = true := by decide
theorem translated_one : chain wT cOne 1 0 530 translated = true := by decide
theorem direct_three : chain wD cThree 3 0 3600 direct = true := by decide
theorem translated_three : chain wT cThree 3 0 530 translated = true := by decide
theorem direct_max : chain wD cMax Mmax 0 3600 direct = true := by decide
theorem translated_max : chain wT cMax Mmax 0 530 translated = true := by decide
theorem counts : direct.length = 52 ∧ translated.length = 32 := by decide

/-- A row certified at N = 0 and N = M is certified for every real N in between. -/
theorem row_total (wt : ℕ → ℤ) (c M : ℤ) (r : Cell) (hw : 0 < wt r.1) (h : valid wt c M r = true) (F2 F1 Fh N : ℝ)
    (h0 : 0 ≤ N) (hN : N ≤ M)
    (e2 : (r.2.2.1 : ℝ) / 10 ^ 6 ≤ F2) (e1 : (r.2.2.2.1 : ℝ) / 10 ^ 6 ≤ F1) (eh : (r.2.2.2.2 : ℝ) / 10 ^ 6 ≤ Fh) :
    (c : ℝ) / 10 ^ 6 ≤ (wt r.1 : ℝ) / 10 ^ 6 * (F2 + F1 + N * Fh) := by
  rcases r with ⟨l, u, g, p, w⟩
  simp only [valid, decide_eq_true_eq] at h
  simp only at e2 e1 eh hw
  have W0 : (0 : ℝ) < wt l := by exact_mod_cast hw
  have a : (c : ℝ) * 1000000 ≤ (g + p) * wt l := by exact_mod_cast h.2.1
  have b : (c : ℝ) * 1000000 ≤ (g + p + M * w) * wt l := by exact_mod_cast h.2.2
  have key : (c : ℝ) * 1000000 ≤ (g + p + N * w) * wt l := by
    rcases le_total 0 (w : ℝ) with hv | hv
    · nlinarith [mul_nonneg (mul_nonneg h0 hv) W0.le]
    · nlinarith [mul_nonneg (mul_nonneg (sub_nonneg.mpr hN) (neg_nonneg.mpr hv)) W0.le]
  have hm := mul_le_mul_of_nonneg_left eh h0
  have tot : ((g : ℝ) + p + N * w) / 10 ^ 6 ≤ F2 + F1 + N * Fh := by
    have e : ((g : ℝ) + p + N * w) / 10 ^ 6 = g / 10 ^ 6 + p / 10 ^ 6 + N * (w / 10 ^ 6) := by ring
    linarith
  calc (c : ℝ) / 10 ^ 6 ≤ (wt l : ℝ) / 10 ^ 6 * (((g : ℝ) + p + N * w) / 10 ^ 6) := by
        rw [div_mul_div_comm, div_le_div_iff₀ (by norm_num) (by norm_num)]
        nlinarith
    _ ≤ _ := by gcongr

/-- From a row floor to the weighted statement, for any weight between the row weight and infinity. -/
theorem lift (c w W T : ℝ) (hc : 0 < c) (hw : 0 < w) (hW : w ≤ W) (h : c ≤ w * T) : c ≤ W * T := by
  have : 0 < T := by by_contra hn; nlinarith [mul_nonneg hw.le (neg_nonneg.mpr (not_lt.mp hn))]
  nlinarith

theorem tile (wt : ℕ → ℤ) (c M : ℤ) (u : ℕ) (x : ℝ) (hu : x ≤ (u : ℝ) / 1000) (rs : List Cell) (l : ℕ) (hl : (l : ℝ) / 1000 ≤ x)
    (hne : rs ≠ []) (hs : chain wt c M l u rs = true) :
    ∃ r ∈ rs, (r.1 : ℝ) / 1000 ≤ x ∧ x ≤ (r.2.1 : ℝ) / 1000 ∧ valid wt c M r = true := by
  induction rs generalizing l with
  | nil => contradiction
  | cons r rs ih =>
    rcases r with ⟨a, b, v⟩
    simp only [chain, Bool.and_eq_true, decide_eq_true_eq] at hs
    obtain ⟨⟨rfl, hv⟩, ht⟩ := hs
    by_cases h : x ≤ (b : ℝ) / 1000
    · exact ⟨(a, b, v), by simp, hl, h, hv⟩
    · have hn : rs ≠ [] := by
        intro he; subst rs
        simp only [chain, decide_eq_true_eq] at ht
        rw [ht] at h; contradiction
      obtain ⟨r, hr, hm⟩ := ih b (le_of_not_ge h) hn ht
      exact ⟨r, List.mem_cons_of_mem _ hr, hm⟩

noncomputable def W (p : ℕ) (x : ℝ) := (Real.sqrt (1 + x ^ p)) ^ 3
theorem weight_pos (x : ℝ) : 0 < W 2 x := by unfold W; positivity
theorem weight_one (p : ℕ) (x : ℝ) (h : 0 ≤ x) : 1 ≤ W p x := by
  have h1 : (1 : ℝ) ≤ 1 + x ^ p := by have : 0 ≤ x ^ p := by positivity
                                      linarith
  have h2 := Real.sqrt_le_sqrt h1
  rw [Real.sqrt_one] at h2
  exact one_le_pow₀ h2
theorem inverse_weight (x g : ℝ) (hx : 0 < x) (hg : g ^ 2 * x = 1) : W 4 g * x ^ 3 = W 2 x := by
  have ht : (Real.sqrt (1 + g ^ 4) * x) ^ 2 = (Real.sqrt (1 + x ^ 2)) ^ 2 := by
    rw [mul_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (by positivity)]
    nlinarith [congrArg (fun r : ℝ => r ^ 2) hg]
  have he : Real.sqrt (1 + g ^ 4) * x = Real.sqrt (1 + x ^ 2) := by
    have h1 : 0 ≤ Real.sqrt (1 + g ^ 4) * x := by positivity
    nlinarith [Real.sqrt_nonneg (1 + x ^ 2)]
  unfold W; rw [← mul_pow, he]
theorem seam (x : ℝ) (h : 3600 / 1000 < x) :
    0 < 1 / Real.sqrt x ∧ 1 / Real.sqrt x ≤ 530 / 1000 ∧ (1 / Real.sqrt x) ^ 2 * x = 1 := by
  have hx : 0 < x := by linarith
  have hsq := Real.sq_sqrt hx.le
  have ht := Real.sqrt_pos.mpr hx
  refine ⟨by positivity, ?_, ?_⟩
  · rw [div_le_iff₀ ht]; nlinarith
  · rw [div_pow, one_pow, hsq]; field_simp

/-- What the Arb runs and the written estimates supply on the direct rows. -/
def DirectEvidence (F2 F1 Fh : ℝ → ℝ) : Prop :=
  ∀ r ∈ direct, ∀ x : ℝ, (r.1 : ℝ) / 1000 ≤ x → x ≤ (r.2.1 : ℝ) / 1000 →
    (r.2.2.1 : ℝ) / 10 ^ 6 ≤ F2 x ∧ (r.2.2.2.1 : ℝ) / 10 ^ 6 ≤ F1 x ∧ (r.2.2.2.2 : ℝ) / 10 ^ 6 ≤ Fh x
/-- The same for xi^3 F_s on rows in gamma = xi^{-1/2}. -/
def TranslatedEvidence (F2 F1 Fh : ℝ → ℝ) : Prop :=
  ∀ r ∈ translated, ∀ x g : ℝ, 0 < x → g ^ 2 * x = 1 → (r.1 : ℝ) / 1000 ≤ g → g ≤ (r.2.1 : ℝ) / 1000 →
    (r.2.2.1 : ℝ) / 10 ^ 6 ≤ x ^ 3 * F2 x ∧ (r.2.2.2.1 : ℝ) / 10 ^ 6 ≤ x ^ 3 * F1 x ∧
      (r.2.2.2.2 : ℝ) / 10 ^ 6 ≤ x ^ 3 * Fh x

/-- F_SM with N massless Weyl species. -/
noncomputable def FSM (F2 F1 Fh : ℝ → ℝ) (N : ℝ) (x : ℝ) : ℝ := F2 x + F1 x + N * Fh x

/-- Bernoulli-type bound (1+x^2)^{3/2} ≥ 1+3x^2/2, from s^3-(3s^2-1)/2 = (s-1)^2(2s+1)/2. -/
theorem weight_lower (x : ℝ) : 1 + 3 / 2 * x ^ 2 ≤ W 2 x := by
  have h1 : (1 : ℝ) ≤ Real.sqrt (1 + x ^ 2) := by rw [Real.one_le_sqrt]; nlinarith [sq_nonneg x]
  have hs := Real.sq_sqrt (show (0 : ℝ) ≤ 1 + x ^ 2 by positivity)
  unfold W
  nlinarith [mul_nonneg (sq_nonneg (Real.sqrt (1 + x ^ 2) - 1)) (show (0 : ℝ) ≤ 2 * Real.sqrt (1 + x ^ 2) + 1 by linarith)]

theorem weight_row (l : ℕ) (x : ℝ) (h : (l : ℝ) / 1000 ≤ x) : ((wD l : ℤ) : ℝ) / 10 ^ 6 ≤ W 2 x := by
  obtain ⟨q, hq⟩ : ∃ q : ℤ, q = (l : ℤ) ^ 2 / 2 := ⟨_, rfl⟩
  have hi : 2 * q ≤ (l : ℤ) ^ 2 := by rw [hq]; exact Int.mul_ediv_self_le (by norm_num)
  have hd : (2 : ℝ) * (q : ℝ) ≤ (l : ℝ) ^ 2 := by exact_mod_cast hi
  have h2 : ((l : ℝ) / 1000) ^ 2 ≤ x ^ 2 := by gcongr
  refine le_trans ?_ (weight_lower x)
  have e : ((wD l : ℤ) : ℝ) = 1000000 + (l : ℝ) ^ 2 + (q : ℝ) := by unfold wD; rw [← hq]; push_cast; ring
  rw [e, div_le_iff₀ (by norm_num)]
  nlinarith

theorem weighted (c M : ℤ) (hc : 0 < c) (hd : chain wD c M 0 3600 direct = true) (ht : chain wT c M 0 530 translated = true)
    (F2 F1 Fh : ℝ → ℝ) (ed : DirectEvidence F2 F1 Fh) (et : TranslatedEvidence F2 F1 Fh)
    (N : ℝ) (h0 : 0 ≤ N) (hN : N ≤ M) (x : ℝ) (hx : 0 ≤ x) :
    (c : ℝ) / 10 ^ 6 ≤ W 2 x * FSM F2 F1 Fh N x := by
  have c0 : (0 : ℝ) < (c : ℝ) / 10 ^ 6 := by have : (0 : ℝ) < c := by exact_mod_cast hc
                                             positivity
  rcases le_or_gt x (3600 / 1000) with h | h
  · obtain ⟨r, hr, hl, hh, hv⟩ := tile wD c M 3600 x (by simpa using h) direct 0 (by simpa using hx) (by decide) hd
    obtain ⟨a, b, d⟩ := ed r hr x hl hh
    have w0 : 0 < wD r.1 := by unfold wD; positivity
    have key := row_total wD c M r w0 hv _ _ _ N h0 hN a b d
    have w0' : (0 : ℝ) < (wD r.1 : ℝ) / 10 ^ 6 := by have : (0 : ℝ) < wD r.1 := by exact_mod_cast w0
                                                     positivity
    exact lift _ _ _ _ c0 w0' (weight_row r.1 x hl) key
  · have hx0 : 0 < x := by linarith
    obtain ⟨hg, hu, he⟩ := seam x h
    obtain ⟨r, hr, hl, hh, hv⟩ := tile wT c M 530 (1 / Real.sqrt x) (by simpa using hu) translated 0
      (by simp) (by decide) ht
    obtain ⟨a, b, d⟩ := et r hr x _ hx0 he hl hh
    have key := row_total wT c M r (by unfold wT; norm_num) hv _ _ _ N h0 hN a b d
    have e : x ^ 3 * F2 x + x ^ 3 * F1 x + N * (x ^ 3 * Fh x) = x ^ 3 * FSM F2 F1 Fh N x := by unfold FSM; ring
    rw [e] at key
    rw [← inverse_weight x _ hx0 he, mul_assoc]
    have e1 : ((wT r.1 : ℤ) : ℝ) / 10 ^ 6 = 1 := by norm_num [wT]
    exact lift _ _ _ _ c0 (by rw [e1]; norm_num) (by rw [e1]; exact weight_one 4 _ hg.le) key

theorem profile (c M : ℤ) (hc : 0 < c) (hd : chain wD c M 0 3600 direct = true) (ht : chain wT c M 0 530 translated = true)
    (F2 F1 Fh : ℝ → ℝ) (ed : DirectEvidence F2 F1 Fh) (et : TranslatedEvidence F2 F1 Fh)
    (N : ℝ) (h0 : 0 ≤ N) (hN : N ≤ M) (x : ℝ) (hx : 0 ≤ x) :
    0 < ((c : ℝ) / 10 ^ 6) / (Real.sqrt (1 + x ^ 2)) ^ 3 ∧
      ((c : ℝ) / 10 ^ 6) / (Real.sqrt (1 + x ^ 2)) ^ 3 ≤ FSM F2 F1 Fh N x := by
  have : (0 : ℝ) < c := by exact_mod_cast hc
  refine ⟨by positivity, ?_⟩
  change _ / W 2 x ≤ _
  rw [div_le_iff₀ (weight_pos x), mul_comm]
  exact weighted c M hc hd ht F2 F1 Fh ed et N h0 hN x hx

/-- Real-universe content with one massless neutrino. -/
theorem sm_one (F2 F1 Fh : ℝ → ℝ) (ed : DirectEvidence F2 F1 Fh) (et : TranslatedEvidence F2 F1 Fh) (x : ℝ) (hx : 0 ≤ x) :
    ((cOne : ℝ) / 10 ^ 6) / (Real.sqrt (1 + x ^ 2)) ^ 3 ≤ FSM F2 F1 Fh 1 x :=
  (profile cOne 1 (by decide) direct_one translated_one F2 F1 Fh ed et 1 (by norm_num) (by norm_num) x hx).2
/-- Three massless neutrinos. -/
theorem sm_three (F2 F1 Fh : ℝ → ℝ) (ed : DirectEvidence F2 F1 Fh) (et : TranslatedEvidence F2 F1 Fh) (x : ℝ) (hx : 0 ≤ x) :
    ((cThree : ℝ) / 10 ^ 6) / (Real.sqrt (1 + x ^ 2)) ^ 3 ≤ FSM F2 F1 Fh 3 x :=
  (profile cThree 3 (by decide) direct_three translated_three F2 F1 Fh ed et 3 (by norm_num) (by norm_num) x hx).2
/-- Every species number up to `Mmax`, at every latitude. -/
theorem sm_uniform (F2 F1 Fh : ℝ → ℝ) (ed : DirectEvidence F2 F1 Fh) (et : TranslatedEvidence F2 F1 Fh)
    (N : ℝ) (h0 : 0 ≤ N) (hN : N ≤ Mmax) (x : ℝ) (hx : 0 ≤ x) : 0 < FSM F2 F1 Fh N x := by
  have h := profile cMax Mmax (by decide) direct_max translated_max F2 F1 Fh ed et N h0 (by exact_mod_cast hN) x hx
  exact lt_of_lt_of_le h.1 h.2
/-- Consequently no zero of the N = 1 or N = 3 profile exists at any latitude. -/
theorem no_sign_flip (F2 F1 Fh : ℝ → ℝ) (ed : DirectEvidence F2 F1 Fh) (et : TranslatedEvidence F2 F1 Fh) (x : ℝ) (hx : 0 ≤ x) :
    FSM F2 F1 Fh 1 x ≠ 0 ∧ FSM F2 F1 Fh 3 x ≠ 0 :=
  ⟨(sm_uniform F2 F1 Fh ed et 1 (by norm_num) (by norm_num [Mmax]) x hx).ne',
   (sm_uniform F2 F1 Fh ed et 3 (by norm_num) (by norm_num [Mmax]) x hx).ne'⟩

/-- Pure gravitons: the corrected graviton rows alone (this replaces the archived cover, whose site formula was wrong). -/
def cGrav : ℤ := 16700
theorem graviton_rows : (∀ r ∈ direct, cGrav * 1000000 ≤ r.2.2.1 * wD r.1) ∧
    (∀ r ∈ translated, cGrav * 1000000 ≤ r.2.2.1 * wT r.1) := by decide

theorem graviton_only (F2 F1 Fh : ℝ → ℝ) (ed : DirectEvidence F2 F1 Fh) (et : TranslatedEvidence F2 F1 Fh)
    (x : ℝ) (hx : 0 ≤ x) : (cGrav : ℝ) / 10 ^ 6 ≤ W 2 x * F2 x := by
  have c0 : (0 : ℝ) < (cGrav : ℝ) / 10 ^ 6 := by norm_num [cGrav]
  have base : ∀ (w g : ℤ) (T : ℝ), 0 < w → cGrav * 1000000 ≤ g * w → (g : ℝ) / 10 ^ 6 ≤ T →
      (cGrav : ℝ) / 10 ^ 6 ≤ (w : ℝ) / 10 ^ 6 * T := by
    intro w g T hw h hT
    have w0 : (0 : ℝ) < (w : ℝ) / 10 ^ 6 := by have : (0 : ℝ) < w := by exact_mod_cast hw
                                               positivity
    have h' : (cGrav : ℝ) * 1000000 ≤ g * w := by exact_mod_cast h
    have := mul_le_mul_of_nonneg_left hT w0.le
    have e : (w : ℝ) / 10 ^ 6 * ((g : ℝ) / 10 ^ 6) = (g * w) / 10 ^ 12 := by ring
    rw [e] at this
    refine le_trans ?_ this
    rw [div_le_div_iff₀ (by norm_num) (by norm_num)]; nlinarith
  rcases le_or_gt x (3600 / 1000) with h | h
  · obtain ⟨r, hr, hl, hh, _⟩ := tile wD cMax Mmax 3600 x (by simpa using h) direct 0 (by simpa using hx) (by decide) direct_max
    have w0 : 0 < wD r.1 := by unfold wD; positivity
    have w0' : (0 : ℝ) < (wD r.1 : ℝ) / 10 ^ 6 := by have : (0 : ℝ) < wD r.1 := by exact_mod_cast w0
                                                     positivity
    exact lift _ _ _ _ c0 w0' (weight_row r.1 x hl) (base _ _ _ w0 (graviton_rows.1 r hr) (ed r hr x hl hh).1)
  · have hx0 : 0 < x := by linarith
    obtain ⟨hg, hu, he⟩ := seam x h
    obtain ⟨r, hr, hl, hh, _⟩ := tile wT cMax Mmax 530 (1 / Real.sqrt x) (by simpa using hu) translated 0
      (by simp) (by decide) translated_max
    have key := base _ _ _ (by unfold wT; norm_num) (graviton_rows.2 r hr) (et r hr x _ hx0 he hl hh).1
    rw [← inverse_weight x _ hx0 he, mul_assoc]
    have e1 : ((wT r.1 : ℤ) : ℝ) / 10 ^ 6 = 1 := by norm_num [wT]
    exact lift _ _ _ _ c0 (by rw [e1]; norm_num) (by rw [e1]; exact weight_one 4 _ hg.le) key

end SMProfile

#print axioms SMProfile.photon_number
#print axioms SMProfile.weyl_number
#print axioms SMProfile.bose_shift
#print axioms SMProfile.fermi_shift
#print axioms SMProfile.photon_kernel
#print axioms SMProfile.weyl_kernel
#print axioms SMProfile.photon_floor
#print axioms SMProfile.photon_floor_neg
#print axioms SMProfile.weyl_floor_pos
#print axioms SMProfile.weyl_floor_neg
#print axioms SMProfile.fermi_from_bose
#print axioms SMProfile.three_quarters
#print axioms SMProfile.fermi_lt_bose
#print axioms SMProfile.fermi_ridge
#print axioms SMProfile.susy_weyl
#print axioms SMProfile.susy_photon
#print axioms SMProfile.photon_det
#print axioms SMProfile.tilt_floor
#print axioms SMProfile.crit_bounds
#print axioms SMProfile.flavour_threshold
#print axioms SMProfile.photon_threshold
#print axioms SMProfile.scalar_threshold
#print axioms SMProfile.unbroken_sm
#print axioms SMProfile.share_three
#print axioms SMProfile.flip_at_large_xi
#print axioms SMProfile.direct_one
#print axioms SMProfile.translated_one
#print axioms SMProfile.direct_three
#print axioms SMProfile.translated_three
#print axioms SMProfile.direct_max
#print axioms SMProfile.translated_max
#print axioms SMProfile.counts
#print axioms SMProfile.row_total
#print axioms SMProfile.lift
#print axioms SMProfile.tile
#print axioms SMProfile.weight_pos
#print axioms SMProfile.weight_one
#print axioms SMProfile.inverse_weight
#print axioms SMProfile.seam
#print axioms SMProfile.weight_lower
#print axioms SMProfile.weight_row
#print axioms SMProfile.weighted
#print axioms SMProfile.profile
#print axioms SMProfile.sm_one
#print axioms SMProfile.sm_three
#print axioms SMProfile.sm_uniform
#print axioms SMProfile.no_sign_flip
#print axioms SMProfile.graviton_rows
#print axioms SMProfile.graviton_only
