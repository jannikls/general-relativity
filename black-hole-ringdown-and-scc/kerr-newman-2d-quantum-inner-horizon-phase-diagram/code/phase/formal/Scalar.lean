import Mathlib
namespace Scalar
/- A = outer horizon form, D = inner regular form, U = inner outgoing form.
   J includes the infinity normalization. -/
theorem wronskian_rewrite (p q w D J A U n : ℝ)
    (current : p*(D-U)=q*A) :
    (p^2*D-p*q*(1+n)*A)/(w*J)=(p^2*U-p*q*n*A)/(w*J) := by
  congr 1
  linear_combination p * current
theorem thermal_floor (p q w D J A U n : ℝ)
    (hw : 0 < w) (hJ : 0 < J) (hu : 0 ≤ U) (current : p*(D-U)=q*A) :
    -(p*n)*(q*A/(w*J)) ≤ (p^2*D-p*q*(1+n)*A)/(w*J) := by
  rw [wronskian_rewrite p q w D J A U n current, ← mul_div_assoc]
  apply div_le_div_of_nonneg_right _ (mul_pos hw hJ).le
  nlinarith [mul_nonneg (sq_nonneg p) hu]
theorem normal_floor (p q w D J A U n : ℝ)
    (hp : 0 < p) (hn : 0 ≤ n) (hw : 0 < w) (hJ : 0 < J) (hu : 0 ≤ U)
    (current : p*(D-U)=q*A) (bound : q*A/(w*J) ≤ 1) :
    -(p*n) ≤ (p^2*D-p*q*(1+n)*A)/(w*J) := by
  apply le_trans _ (thermal_floor p q w D J A U n hw hJ hu current)
  nlinarith [mul_le_mul_of_nonneg_left bound (mul_nonneg hp.le hn)]
theorem super_floor (p q w D J A U v : ℝ)
    (hp : p < 0) (hq : q < 0) (hv : 0 ≤ v) (hw : 0 < w) (hJ : 0 < J)
    (ha : 0 < A) (hu : 0 ≤ U) (current : p*(D-U)=q*A) :
    0 < p*q*A/(w*J) ∧ p*q*A/(w*J) ≤ (p^2*D-p*q*(1+(-1-v))*A)/(w*J) := by
  have pq := mul_pos_of_neg_of_neg hp hq
  constructor
  · exact div_pos (mul_pos pq ha) (mul_pos hw hJ)
  · apply le_trans _ (thermal_floor p q w D J A U (-1-v) hw hJ hu current)
    rw [← mul_div_assoc]
    apply div_le_div_of_nonneg_right _ (mul_pos hw hJ).le
    nlinarith [mul_nonneg (mul_pos pq ha).le hv]
theorem between_necessary (p q w D J A v : ℝ)
    (hp : p < 0) (hq : 0 < q) (hv : 0 < v) (hw : 0 < w) (hJ : 0 < J)
    (ha : 0 < A) (hd : 0 ≤ D) :
    0 < (p^2*D-p*q*(1+(-1-v))*A)/(w*J) → 0 < D := by
  intro h
  have z := (div_pos_iff_of_pos_right (mul_pos hw hJ)).mp h
  rcases hd.eq_or_lt with he|he
  · rw [← he] at z
    have t := mul_pos (mul_pos (mul_pos (neg_pos.mpr hp) hq) hv) ha
    nlinarith
  · exact he
end Scalar
#print axioms Scalar.wronskian_rewrite
#print axioms Scalar.thermal_floor
#print axioms Scalar.normal_floor
#print axioms Scalar.super_floor
#print axioms Scalar.between_necessary
