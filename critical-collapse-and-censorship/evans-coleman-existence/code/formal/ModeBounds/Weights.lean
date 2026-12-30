module
public import ModeBounds.Ratios
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-! Positive exact profiles and ordered product-rule multiplicities. -/
@[expose] public section
namespace ModeBounds

noncomputable def weight (p : ℝ → ℝ) (z : ℝ) : ℝ :=
  Real.exp (-2 * ∫ t in (0:ℝ)..z, p t)

theorem weight_pos (p : ℝ → ℝ) (z : ℝ) : 0 < weight p z := Real.exp_pos _

theorem weight_deriv {p : ℝ → ℝ} (h : Continuous p) (z : ℝ) :
    HasDerivWithinAt (weight p) (-2 * p z * weight p z) (Set.Ici z) z := by
  have hi := intervalIntegral.integral_hasDerivAt_right (h.intervalIntegrable 0 z)
    (h.stronglyMeasurableAtFilter _ _) h.continuousAt
  rw [mul_comm (-2 * p z)]
  exact ((hi.const_mul (-2)).exp).hasDerivWithinAt

theorem original_slots (k j : ℕ) :
    ∑ a ∈ Finset.range k, Nat.choose a j = Nat.choose k (j+1) := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Finset.sum_range_succ, ih, Nat.choose_succ_succ, add_comm]

theorem old_slots (k j : ℕ) :
    ∑ a ∈ Finset.range k, (k-1-a)*Nat.choose a j = Nat.choose k (j+2) := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Finset.sum_range_succ, Nat.add_sub_cancel, Nat.sub_self, zero_mul, add_zero]
    have he : ∀ a ∈ Finset.range k,
        (k-a)*Nat.choose a j = Nat.choose a j + (k-1-a)*Nat.choose a j := by
      intro a ha
      have hl := Finset.mem_range.mp ha
      rw [show k-a = 1+(k-1-a) by omega, add_mul, one_mul]
    rw [Finset.sum_congr rfl he, Finset.sum_add_distrib, original_slots, ih]
    exact (Nat.choose_succ_succ k (j+1)).symm

theorem swap_slots (m j : ℕ) :
    ∑ a ∈ Finset.range m, (3+(m-1-a))*Nat.choose a j =
      3*Nat.choose m (j+1) + Nat.choose m (j+2) := by
  simp_rw [add_mul]
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, original_slots, old_slots]

end ModeBounds
