import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset

open Finset
namespace Audit
/-- Bonnet recurrence, with k = n+1. -/
def Leg (x : ℝ) (P : ℕ → ℝ) : Prop :=
  P 0 = 1 ∧ P 1 = x ∧ ∀ n : ℕ,
    P (n+2) = x * P (n+1) + (((n : ℝ)+1)/(n+2)) * (x * P (n+1) - P n)

def E (x a b : ℝ) := (1-x^2)*a^2 + (b-x*a)^2

theorem descent (x a b r : ℝ) (hr : 0 ≤ r) (ht : r ≤ 1) :
    E x (x*a+r*(x*a-b)) a ≤ E x a b := by
  have h : 0 ≤ (1-r)*(1+r)*(x*a-b)^2 := by
    have := sub_nonneg.mpr ht
    positivity
  unfold E
  linarith only [h]

theorem leg_energy (x : ℝ) (P : ℕ → ℝ) (h : Leg x P) (n : ℕ) :
    E x (P (n+1)) (P n) ≤ 1-x^2 := by
  induction n with
  | zero =>
    rw [h.1, h.2.1]
    unfold E
    exact le_of_eq (by ring)
  | succ n ih =>
    rw [h.2.2 n]
    exact (descent x (P (n+1)) (P n) _ (by positivity)
      (by rw [div_le_iff₀ (by positivity)]; linarith)).trans ih

theorem leg_bound (x : ℝ) (P : ℕ → ℝ) (hx : x^2 < 1) (h : Leg x P) (n : ℕ) :
    P n ≤ 1 := by
  cases n with
  | zero => exact le_of_eq h.1
  | succ n =>
    have e := leg_energy x P h n
    unfold E at e
    by_contra! hbad
    have hp : (1-x^2)*1 < (1-x^2)*(P (n+1))^2 :=
      mul_lt_mul_of_pos_left (by nlinarith) (by linarith)
    linarith [sq_nonneg (P n - x * P (n+1))]

noncomputable def variance (A : ℝ) (P w : ℕ → ℝ) (B : Finset ℕ) :=
  2*A * ∑ l ∈ B, w l * ((1-P l)/((l : ℝ)+1))

theorem cutoff_positive {x A : ℝ} {P w : ℕ → ℝ} (hx : x^2 < 1)
    (h : Leg x P) (ha : 0 ≤ A) (hw : ∀ l, 0 ≤ w l) (B : Finset ℕ) :
    0 ≤ variance A P w B := by
  unfold variance
  refine mul_nonneg (by positivity) (sum_nonneg ?_)
  intro l _
  exact mul_nonneg (hw l) (div_nonneg (sub_nonneg.mpr (leg_bound x P hx h l)) (by positivity))

theorem no_zeta {x A θ : ℝ} {P w : ℕ → ℝ} (hx : x^2 < 1)
    (h : Leg x P) (ha : 0 < A) (ht : θ ≠ 0) (hw : ∀ l, 0 ≤ w l) (B : Finset ℕ) :
    variance A P w B ≠ -(A*θ^2/24) := by
  have hn := cutoff_positive hx h ha.le hw B
  have hp : 0 < A*θ^2/24 := by positivity
  linarith

theorem band {x A : ℝ} {P w : ℕ → ℝ} (hx : x^2 < 1)
    (h : Leg x P) (ha : 0 ≤ A) (hw : ∀ l, 0 ≤ w l) {B T : Finset ℕ} (hs : B ⊆ T) :
    variance A P w B ≤ variance A P w T := by
  unfold variance
  refine mul_le_mul_of_nonneg_left (sum_le_sum_of_subset_of_nonneg hs ?_) (by positivity)
  intro l _ _
  exact mul_nonneg (hw l) (div_nonneg (sub_nonneg.mpr (leg_bound x P hx h l)) (by positivity))

theorem quadratic_sum (N : ℕ) :
    (∑ l ∈ range (N+1), (l : ℝ)*((l : ℝ)+1)/4/((l : ℝ)+1)) =
      (N : ℝ)*(N+1)/8 := by
  induction N with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih]
    push_cast
    field_simp
    ring

theorem covariance_identity (A : ℝ) (P : ℕ → ℝ) (B : Finset ℕ) :
    2*(A*(∑ l ∈ B, 1/((l : ℝ)+1)) - A*(∑ l ∈ B, P l/((l : ℝ)+1))) =
      variance A P (fun _ => 1) B := by
  unfold variance
  rw [← mul_sub, ← sum_sub_distrib, ← mul_assoc]
  congr 1
  apply sum_congr rfl
  intro l _
  rw [one_mul,sub_div]

theorem adm_trace (v : ℝ) :
    3*(-v/2)^2 - (3*(-v/2))^2 = -(3/2)*v^2 := by ring

theorem action (v d : ℝ) :
    3*v^2-d = -2*(-(3/2)*v^2 + d/2) := by ring

theorem relative_sign (v t : ℝ) (hv : v ≠ 0) (ht : t ≠ 0) :
    (-(3/2)*v^2)*(t^2/2) < 0 := by
  have h1 : 0 < (3/2 : ℝ)*v^2 := by positivity
  exact mul_neg_of_neg_of_pos (by linarith) (by positivity)

theorem boundary (p v tt lap d : ℝ) :
    3/2*p*tt + p*lap + 3/2*d =
      -(3/2)*v^2 + d/2 + 3/2*(v^2 + p*tt) + (d + p*lap) := by ring

theorem constraint (k p : ℝ) (hk : k ≠ 0) (h : -(k^2)*p = 0) : p = 0 :=
  (mul_eq_zero.mp h).resolve_left (neg_ne_zero.mpr (pow_ne_zero 2 hk))

theorem weyl_null (Ω t r : ℝ) (h : t^2 = r) : Ω^2*(-t^2+r) = 0 := by
  rw [h]; ring

theorem ir (x : ℝ) : x^2/(1+x^2) ≤ x^2 := by
  rw [div_le_iff₀ (by positivity)]
  linarith [sq_nonneg (x^2)]

theorem s5_sufficient :
    (1.56e-49 : ℝ) < Real.sqrt 3 / 4 * (1 / 10) * 8.1e-35 * 460 ^ 2 * (4000 * 2000) / 299792458 ^ 3 := by
  have hs : (1.7 : ℝ) < Real.sqrt 3 := by
    rw [Real.lt_sqrt (by norm_num)]
    norm_num
  rw [lt_div_iff₀ (by norm_num)]
  linarith


theorem green_weight (l : ℝ) (hl : 1 ≤ l) :
    2 ≤ ((2*l+1)*(l+1))/(l*(l+1)+1) ∧
    ((2*l+1)*(l+1))/(l*(l+1)+1) ≤ 54/25 := by
  have hp : 0 < l := by linarith
  constructor
  · rw [le_div_iff₀ (by positivity)]
    linarith
  · rw [div_le_iff₀ (by positivity)]
    nlinarith [sq_nonneg (8*l-21)]

theorem s5_inverse (lp f a b c S α : ℝ) (hp : 0 < lp) (hf : 0 < f)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (h : Real.sqrt 3 / 4 * α * lp * f^2 * (a*b) / c^3 ≤ S) :
    α ≤ 4*c^3*S/(Real.sqrt 3*lp*f^2*a*b) := by
  rw [div_le_iff₀ (by positivity)] at h
  rw [le_div_iff₀ (by positivity)]
  linarith

theorem scalar_normalization (κ z : ℝ) (hk : κ ≠ 0) (hz : z^2 = κ/3) :
    3*z^2/(2*κ) = 1/2 := by rw [hz]; field_simp

theorem trace_only (tt lap : ℝ) (trace : 3*tt-lap=0) (ham : lap=0) :
    tt=0 := by linarith

theorem conservative_limit (hat se z : ℝ) :
    hat+z*se ≤ max hat 0 + z*se := by linarith [le_max_left hat (0 : ℝ)]

end Audit
#print axioms Audit.descent
#print axioms Audit.leg_energy
#print axioms Audit.leg_bound
#print axioms Audit.cutoff_positive
#print axioms Audit.no_zeta
#print axioms Audit.band
#print axioms Audit.quadratic_sum
#print axioms Audit.covariance_identity
#print axioms Audit.adm_trace
#print axioms Audit.action
#print axioms Audit.relative_sign
#print axioms Audit.boundary
#print axioms Audit.constraint
#print axioms Audit.weyl_null
#print axioms Audit.ir
#print axioms Audit.s5_sufficient
#print axioms Audit.green_weight
#print axioms Audit.s5_inverse
#print axioms Audit.scalar_normalization
#print axioms Audit.trace_only
#print axioms Audit.conservative_limit
