import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination
namespace KerrIsland
open Real

/-- Surface gravities `d/(4 M r)`: the clock ratio of the two horizons is `r₋/r₊`. -/
theorem kappa_ratio {M rp rm d : ℝ} (hM : 0 < M) (hp : 0 < rp) (hm : 0 < rm) (hd : 0 < d) :
    (d / (4 * M * rp)) / (d / (4 * M * rm)) = rm / rp := by
  field_simp

/-- A wall at `(p/κ₋) L` forms before `(1/κ₊) L` exactly when `p r₋ < r₊`. -/
theorem wall_before_scrambling {M rp rm d p L : ℝ} (hM : 0 < M)
    (hd : 0 < d) (hL : 0 < L) :
    p * (4 * M * rm / d) * L < (4 * M * rp / d) * L ↔ p * rm < rp := by
  have h : 0 < 4 * M / d * L := by positivity
  have e1 : p * (4 * M * rm / d) * L = (4 * M / d * L) * (p * rm) := by ring
  have e2 : (4 * M * rp / d) * L = (4 * M / d * L) * rp := by ring
  rw [e1, e2]
  exact mul_lt_mul_iff_right₀ h

/-- Spin at which the two clocks agree: `a²(p+1)² = 4 p M²`. -/
theorem clock_spin {M a rp rm p : ℝ} (h1 : rp + rm = 2 * M) (h2 : rp * rm = a ^ 2)
    (h3 : p * rm = rp) : a ^ 2 * (p + 1) ^ 2 = 4 * p * M ^ 2 := by
  have hM : M = (rp + rm) / 2 := by linarith
  rw [← h2, hM, ← h3]; ring

/-- `p = 2`: `9 a² = 8 M²`, i.e. `a/M = 2√2/3`. -/
theorem clock_spin_two {M a rp rm : ℝ} (h1 : rp + rm = 2 * M) (h2 : rp * rm = a ^ 2)
    (h3 : 2 * rm = rp) : 9 * a ^ 2 = 8 * M ^ 2 := by
  have := clock_spin h1 h2 h3
  linarith

/-- Superradiant occupation of the ingoing modes exceeds the thermal one. -/
theorem superradiant_occupation {n g : ℝ} (hn : 0 ≤ n) (hg : 0 < g) : n < n + g * (n + 1) := by
  have : 0 < g * (n + 1) := by positivity
  linarith

/-- Bosonic relative entropy of two thermal occupations is nonnegative, for ANY `n' > 0`
(so also for the superradiant case `n' = n + |Γ|(n+1) > n`). -/
theorem boson_relent_nonneg {n n' : ℝ} (hn : 0 < n) (hn' : 0 < n') :
    0 ≤ n' * log (n' / n) - (1 + n') * log ((1 + n') / (1 + n)) := by
  have hx : 0 < n * (1 + n') / ((1 + n) * n') := by positivity
  have hy : 0 < (1 + n') / (1 + n) := by positivity
  have h1 := Real.log_le_sub_one_of_pos hx
  have h2 := Real.log_le_sub_one_of_pos hy
  have e1 : log (n * (1 + n') / ((1 + n) * n')) = log ((1 + n') / (1 + n)) - log (n' / n) := by
    rw [← Real.log_div (by positivity) (by positivity)]
    congr 1; field_simp
  rw [e1] at h1
  have h3 := mul_le_mul_of_nonneg_left h1 hn'.le
  have e2 : n' * (n * (1 + n') / ((1 + n) * n') - 1) + ((1 + n') / (1 + n) - 1) = 0 := by
    field_simp; ring
  linarith

/-- Fermionic version, for any occupations strictly between 0 and 1. -/
theorem fermion_relent_nonneg {n n' : ℝ} (hn : 0 < n) (hn1 : n < 1) (hn' : 0 < n') (hn1' : n' < 1) :
    0 ≤ n' * log (n' / n) + (1 - n') * log ((1 - n') / (1 - n)) := by
  have ha : 0 < 1 - n := by linarith
  have hb : 0 < 1 - n' := by linarith
  have h1 := Real.log_le_sub_one_of_pos (show 0 < n / n' by positivity)
  have h2 := Real.log_le_sub_one_of_pos (show 0 < (1 - n) / (1 - n') by positivity)
  have e1 : log (n / n') = - log (n' / n) := by rw [← Real.log_inv, inv_div]
  have e2 : log ((1 - n) / (1 - n')) = - log ((1 - n') / (1 - n)) := by rw [← Real.log_inv, inv_div]
  rw [e1] at h1; rw [e2] at h2
  have h3 := mul_le_mul_of_nonneg_left h1 hn'.le
  have h4 := mul_le_mul_of_nonneg_left h2 hb.le
  have e3 : n' * (n / n' - 1) + (1 - n') * ((1 - n) / (1 - n') - 1) = 0 := by
    field_simp; ring
  linarith

/-- If matter pushes the cut outward (`A ≤ 0`), the area gap to the inner horizon is at least `4πM²s`. -/
theorem gap_superradiant {Sp Sm A q : ℝ} (hA : A ≤ 0) (hq : Sp - A = q) : Sp - Sm ≤ q - Sm := by
  linarith

/-- Near-extremal QES radius `y² = b² + c`, `c > 0`: strictly outside both roots `±b`, with a floor. -/
theorem near_extremal_floor {y b c : ℝ} (hy : 0 < y) (hb : 0 ≤ b) (hc : 0 < c)
    (h : y ^ 2 = b ^ 2 + c) : b < y ∧ -b < y ∧ c ≤ y ^ 2 := by
  refine ⟨?_, by linarith, by nlinarith [sq_nonneg b]⟩
  by_contra hle
  have hle : y ≤ b := not_lt.mp hle
  nlinarith

/-- AM–GM floor of the quasi-static near-extremal gap `4πM²s + 2H/s`. -/
theorem gap_amgm {P H s : ℝ} (hs : 0 < s) : 8 * P * H ≤ (P * s + 2 * H / s) ^ 2 := by
  have e : (P * s + 2 * H / s) ^ 2 = (P * s - 2 * H / s) ^ 2 + 8 * P * H := by
    field_simp; ring
  rw [e]; linarith [sq_nonneg (P * s - 2 * H / s)]

/-- One superradiant quantum (`2Mω ≤ m`) emitted from extremality `J = M²` leaves
`M'² - J' ≥ ω²`, so the hole is strictly subextremal. -/
theorem one_quantum_kick {M w m : ℝ} (hsr : 2 * M * w ≤ m) :
    w ^ 2 ≤ (M - w) ^ 2 - (M ^ 2 - m) := by
  nlinarith

/-- Riccati–Airy linearisation: if `ψ'' = s²/(16M²) ψ` and `y ψ = -4M² ψ'`, then `y` obeys the
near-extremal horizon equation `y' = (y² - M² s²)/(4M²)`. -/
theorem riccati_linear {psi dpsi y : ℝ → ℝ} {v M s2 y' : ℝ} (hM : M ≠ 0) (h0 : psi v ≠ 0)
    (h1 : HasDerivAt psi (dpsi v) v) (h2 : HasDerivAt dpsi (s2 / (16 * M ^ 2) * psi v) v)
    (hy : HasDerivAt y y' v) (hrel : ∀ x, y x * psi x = -4 * M ^ 2 * dpsi x) :
    y' = (y v ^ 2 - M ^ 2 * s2) / (4 * M ^ 2) := by
  have h3 := hy.mul h1
  have h4 := h2.const_mul (-4 * M ^ 2)
  have e : (y * psi) = fun x => -4 * M ^ 2 * dpsi x := funext hrel
  rw [e] at h3
  have h5 := h3.unique h4
  have h6 := hrel v
  have h7 : dpsi v = -(y v * psi v) / (4 * M ^ 2) := by field_simp; linarith
  rw [h7] at h5
  have h8 : psi v * (y' - (y v ^ 2 - M ^ 2 * s2) / (4 * M ^ 2)) = 0 := by
    field_simp at h5 ⊢
    linear_combination (psi v / 16) * h5
  rcases mul_eq_zero.mp h8 with h | h
  · exact absurd h h0
  · linarith

/-- Logarithm against cubic: the wall clock is shorter than the Page clock for every `M > 0`. -/
theorem wall_before_page {M k c : ℝ} (hM0 : 0 < M) (hk : 0 < k) (hc : 2 / k ≤ c) :
    (2 / k) * log (M ^ 2) * M < c * M ^ 3 := by
  have h := Real.log_le_sub_one_of_pos (show 0 < M ^ 2 by positivity)
  have hk' : 0 < 2 / k := by positivity
  have h1 : (2 / k) * log (M ^ 2) * M ≤ (2 / k) * (M ^ 2 - 1) * M := by gcongr
  have h2 : (2 / k) * (M ^ 2 - 1) * M < (2 / k) * M ^ 3 := by nlinarith [mul_pos hk' hM0]
  have h3 : (2 / k) * M ^ 3 ≤ c * M ^ 3 := by gcongr
  linarith

/-- The formal flux wall reaches the outer horizon only below the gap temperature.
Used with `p = π`; `s² = 16 p t e²` is the formal collision, `s = 2 p e` is `T = E_gap`. -/
theorem formal_collision_below_gap {p t e s : ℝ} (hp : 0 < p) (he : 0 < e)
    (ht : 4 * t < p) (hc : s ^ 2 = 16 * p * t * e ^ 2) : s < 2 * p * e := by
  have h : s ^ 2 < (2 * p * e) ^ 2 := by
    have : 0 < p * e ^ 2 := by positivity
    rw [hc]; nlinarith
  exact lt_of_pow_lt_pow_left₀ 2 (by positivity) h
end KerrIsland
#print axioms KerrIsland.kappa_ratio
#print axioms KerrIsland.wall_before_scrambling
#print axioms KerrIsland.clock_spin_two
#print axioms KerrIsland.boson_relent_nonneg
#print axioms KerrIsland.fermion_relent_nonneg
#print axioms KerrIsland.near_extremal_floor
#print axioms KerrIsland.gap_amgm
#print axioms KerrIsland.one_quantum_kick
#print axioms KerrIsland.riccati_linear
#print axioms KerrIsland.wall_before_page
#print axioms KerrIsland.formal_collision_below_gap
