import Mathlib

namespace Mmpworm

/-! Algebraic core of the Standard Model wormhole window. The physics input (which
formula describes which quantity) is stated in the report; only the algebra is proved here. -/

/-- One generation of left-handed Weyl fields as (multiplicity, hypercharge). -/
def gen : List (ℚ × ℚ) := [(6, 1/6), (2, -1/2), (3, -2/3), (3, 1/3), (1, 1)]

theorem gravitational_anomaly : (gen.map fun p => p.1 * p.2).sum = 0 := by
  norm_num [gen]

theorem cubic_anomaly : (gen.map fun p => p.1 * p.2 ^ 3).sum = 0 := by
  norm_num [gen]

/-- Three generations give `c = 9 Q` with pure hypercharge flux. -/
theorem central_charge (Q : ℚ) :
    3 * ((gen.map fun p => p.1 * |p.2|).sum / 2) * Q = 9 * Q := by
  have h : (gen.map fun p => p.1 * |p.2|).sum = 6 := by
    norm_num [gen, abs_of_pos, abs_of_neg]
  rw [h]; ring

/-- The quark sector alone carries a nonzero cubic hypercharge anomaly. -/
theorem quark_cubic : (6 : ℚ) * (1/6) ^ 3 + 3 * (-2/3) ^ 3 + 3 * (1/3) ^ 3 = -3/4 := by
  norm_num

/-- Weak-field Euler-Heisenberg (`eB = Q/(2r²) ≤ ε m²`) and an unsuppressed
massive channel (`m r ≤ 1`) are incompatible once `Q > 2 ε`. -/
theorem weak_field_excludes_light {Q ε m r : ℝ} (hε : 0 ≤ ε) (hr : 0 < r)
    (hB : Q / (2 * r ^ 2) ≤ ε * m ^ 2) (hm : (m * r) ^ 2 ≤ 1) : Q ≤ 2 * ε := by
  have h2 : 0 < 2 * r ^ 2 := by positivity
  rw [div_le_iff₀ h2] at hB
  nlinarith [mul_le_mul_of_nonneg_left hm hε]

/-- Higgs stability of the symmetric throat at the AdS₂ (BF) bound. -/
theorem higgs_bf (Q m r : ℝ) :
    -(1/4 : ℝ) ≤ Q / 4 - m ^ 2 * r ^ 2 / 2 ↔ 2 * (m ^ 2 * r ^ 2) ≤ Q + 1 := by
  constructor <;> intro h <;> linarith

/-- Static positivity `|b| ≤ 4a` does not fix the sign of the throat response `4a - 3b`. -/
theorem response_range {a b : ℝ} (h : |b| ≤ 4 * a) :
    -(8 * a) ≤ 4 * a - 3 * b ∧ 4 * a - 3 * b ≤ 16 * a := by
  obtain ⟨h1, h2⟩ := abs_le.mp h
  constructor <;> linarith

theorem response_both_signs :
    (∃ a b : ℝ, |b| ≤ 4 * a ∧ 4 * a - 3 * b < 0) ∧
    (∃ a b : ℝ, |b| ≤ 4 * a ∧ 0 < 4 * a - 3 * b) := by
  refine ⟨⟨1, 4, ?_, ?_⟩, ⟨1, 0, ?_, ?_⟩⟩ <;> norm_num

/-- A one-sided dispersive bound on the mass combination transfers to the throat. -/
theorem response_transfer {a b K₁ K₂ : ℝ} (h1 : -K₁ ≤ 4 * a + b) (h2 : |b| ≤ K₂) :
    -(K₁ + 4 * K₂) ≤ 4 * a - 3 * b := by
  have := (abs_le.mp h2).2
  linarith

/-- Throat energy `C y² - A y`, `y = 1/ℓ`: minimum value and location. -/
theorem throat_min {C A : ℝ} (hC : 0 < C) (y : ℝ) :
    -(A ^ 2 / (4 * C)) ≤ C * y ^ 2 - A * y := by
  have h : C * y ^ 2 - A * y + A ^ 2 / (4 * C) = C * (y - A / (2 * C)) ^ 2 := by
    field_simp; ring
  nlinarith [mul_nonneg hC.le (sq_nonneg (y - A / (2 * C)))]

theorem throat_min_attained {C A : ℝ} (hC : 0 < C) :
    C * (A / (2 * C)) ^ 2 - A * (A / (2 * C)) = -(A ^ 2 / (4 * C)) := by
  field_simp; ring

/-- Sudden loading by `h` at the unloaded clock rate keeps the energy negative iff `h < A/2`. -/
theorem sudden_loading {C A h : ℝ} (hC : 0 < C) (hA : 0 < A) :
    -(A ^ 2 / (4 * C)) + h * (A / (2 * C)) < 0 ↔ h < A / 2 := by
  have e : -(A ^ 2 / (4 * C)) + h * (A / (2 * C)) = A / (2 * C) * (h - A / 2) := by
    field_simp; ring
  have p : 0 < A / (2 * C) := by positivity
  rw [e]
  constructor
  · intro H
    by_contra hn
    exact absurd H (not_lt.mpr (mul_nonneg p.le (by linarith)))
  · intro H
    exact mul_neg_of_pos_of_neg p (by linarith)

/-- Slow loading: a static throat exists (positive minimiser) iff `h < A`. -/
theorem slow_loading {C A h : ℝ} (hC : 0 < C) : 0 < (A - h) / (2 * C) ↔ h < A := by
  rw [div_pos_iff_of_pos_right (by positivity)]
  constructor <;> intro H <;> linarith

/-- Casimir weight of a channel with transmission amplitude `t`. -/
noncomputable def weight (t : ℝ) : ℝ := 1 - (2 * Real.arccos t / Real.pi) ^ 2

theorem weight_one : weight 1 = 1 := by simp [weight]

theorem weight_zero : weight 0 = 0 := by
  have : Real.pi ≠ 0 := Real.pi_ne_zero
  simp [weight, Real.arccos_zero]
  field_simp
  norm_num

/-- A nearly opaque channel contributes at most `2t` of the full Casimir energy. -/
theorem weight_le {t : ℝ} (h0 : 0 ≤ t) (h1 : t ≤ 1) : weight t ≤ 2 * t := by
  have hpi := Real.pi_pos
  have ha0 : 0 ≤ Real.arcsin t := Real.arcsin_nonneg.mpr h0
  have ha1 : Real.arcsin t ≤ Real.pi / 2 := Real.arcsin_le_pi_div_two t
  have j := Real.mul_le_sin ha0 ha1
  rw [Real.sin_arcsin (by linarith) h1] at j
  have hx : 1 - t ≤ 2 * Real.arccos t / Real.pi := by
    have e : 2 * Real.arccos t / Real.pi = 1 - 2 / Real.pi * Real.arcsin t := by
      rw [Real.arccos_eq_pi_div_two_sub_arcsin]; field_simp
    rw [e]; linarith
  unfold weight
  nlinarith [mul_self_le_mul_self (by linarith : 0 ≤ 1 - t) hx]

/-- Weighted AM-GM fixing the optimal separation: `u⁹(1-u)⁴ ≤ (9/13)⁹(4/13)⁴`. -/
theorem separation_optimum {u : ℝ} (h0 : 0 ≤ u) (h1 : u ≤ 1) :
    u ^ 9 * (1 - u) ^ 4 ≤ (9/13) ^ 9 * (4/13) ^ 4 := by
  have a1 : 13 * u / 9 ≤ Real.exp (13 * u / 9 - 1) := by
    have := Real.add_one_le_exp (13 * u / 9 - 1); linarith
  have a2 : 13 * (1 - u) / 4 ≤ Real.exp (13 * (1 - u) / 4 - 1) := by
    have := Real.add_one_le_exp (13 * (1 - u) / 4 - 1); linarith
  have p1 : 0 ≤ 13 * u / 9 := by positivity
  have p2 : 0 ≤ 13 * (1 - u) / 4 := by
    have : 0 ≤ 1 - u := by linarith
    positivity
  have b1 := pow_le_pow_left₀ p1 a1 9
  have b2 := pow_le_pow_left₀ p2 a2 4
  have e : Real.exp (13 * u / 9 - 1) ^ 9 * Real.exp (13 * (1 - u) / 4 - 1) ^ 4 = 1 := by
    rw [← Real.exp_natCast_mul, ← Real.exp_natCast_mul, ← Real.exp_add, Real.exp_eq_one_iff]
    push_cast; ring
  have key : (13 * u / 9) ^ 9 * (13 * (1 - u) / 4) ^ 4 ≤ 1 :=
    (mul_le_mul b1 b2 (by positivity) (by positivity)).trans_eq e
  have s : u ^ 9 * (1 - u) ^ 4
      = ((9/13) ^ 9 * (4/13) ^ 4) * ((13 * u / 9) ^ 9 * (13 * (1 - u) / 4) ^ 4) := by ring
  rw [s]
  have : (0 : ℝ) ≤ (9/13) ^ 9 * (4/13) ^ 4 := by positivity
  nlinarith

/-- Dipole inspiral `T = d³/(32 χ ρ r²)` with `Ω² = 4 χ r/d³`, `Ω ℓ = κ`. -/
theorem lifetime {d r χ ρ κ l : ℝ} (hd : 0 < d) (hr : 0 < r) (hχ : 0 < χ) (hρ : 0 < ρ)
    (hκ : 0 < κ) (h : 4 * χ * r / d ^ 3 * l ^ 2 = κ ^ 2) :
    d ^ 3 / (32 * χ * ρ * r ^ 2) = l ^ 2 / (8 * κ ^ 2 * ρ * r) := by
  have e : κ ^ 2 * d ^ 3 = 4 * χ * r * l ^ 2 := by
    rw [← h]; field_simp
  rw [div_eq_div_iff (by positivity) (by positivity)]
  linear_combination 8 * ρ * r * e

end Mmpworm

#print axioms Mmpworm.gravitational_anomaly
#print axioms Mmpworm.cubic_anomaly
#print axioms Mmpworm.central_charge
#print axioms Mmpworm.quark_cubic
#print axioms Mmpworm.weak_field_excludes_light
#print axioms Mmpworm.higgs_bf
#print axioms Mmpworm.response_range
#print axioms Mmpworm.response_both_signs
#print axioms Mmpworm.response_transfer
#print axioms Mmpworm.throat_min
#print axioms Mmpworm.throat_min_attained
#print axioms Mmpworm.sudden_loading
#print axioms Mmpworm.slow_loading
#print axioms Mmpworm.weight_one
#print axioms Mmpworm.weight_zero
#print axioms Mmpworm.weight_le
#print axioms Mmpworm.separation_optimum
#print axioms Mmpworm.lifetime
