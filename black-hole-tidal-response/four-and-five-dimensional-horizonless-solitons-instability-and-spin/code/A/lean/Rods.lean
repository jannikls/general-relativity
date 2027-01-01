import Vacuum
open Finset
noncomputable section
namespace Neutral
variable {k : ℕ}

def share (x : Fin k → ℝ) := ∑ i, x i ^ 2
def rods (M : ℝ) (x : Fin k → ℝ) : Data k :=
  fun i j => if i = j then -4*M*x i else 0
def quad (s : ℝ) := (2/3)*(1-s)
def moment (M sigma K : ℝ) := M*(sigma^2-K)/3

theorem share_pos (x : Fin k → ℝ) : 0 ≤ share x :=
  sum_nonneg fun _ _ => sq_nonneg _

theorem rod_trace (M : ℝ) (x : Fin k → ℝ) (h : ∑ i, x i = 1) :
    tr (rods M x) = -4*M := by simp [tr,rods,← mul_sum,h]

theorem rod_norm (M : ℝ) (x : Fin k → ℝ) :
    norm2 (rods M x) = 16*M^2*share x := by
  simp [norm2,rods,share,ite_pow,mul_pow,← mul_sum]
  norm_num

theorem rod_alpha {M : ℝ} (hm : M ≠ 0) (x : Fin k → ℝ) (h : ∑ i, x i = 1) :
    alpha M (rods M x) = 1 + 2*share x := by
  unfold alpha
  rw [rod_norm,rod_trace M x h]
  field_simp
  ring

theorem share_min (hk : 0 < k) (x : Fin k → ℝ) (h : ∑ i, x i = 1) :
    1/(k:ℝ) ≤ share x := by
  have H := scalar_floor hk (one_ne_zero : (1:ℝ) ≠ 0) _ (rod_trace 1 x h)
  rw [rod_alpha one_ne_zero x h] at H
  unfold floorK at H
  rw [show (2:ℝ)/k = 2*(1/k) by ring] at H
  linarith

theorem rod_le (x : Fin k → ℝ) (h : ∑ i, x i = 1) (hp : ∀ i, 0 ≤ x i)
    (j : Fin k) : x j ≤ 1 := by
  rw [← h]
  exact single_le_sum (f := x) (fun i _ => hp i) (mem_univ j)

theorem share_max (x : Fin k → ℝ) (h : ∑ i, x i = 1) (hp : ∀ i, 0 ≤ x i) :
    share x ≤ 1 := by
  rw [← h]
  apply sum_le_sum
  intro i _
  nlinarith [hp i,rod_le x h hp i]

theorem gap_sum (x : Fin k → ℝ) (h : ∑ i, x i = 1) :
    ∑ i, x i * (1-x i) = 1-share x := by
  simp_rw [mul_sub,mul_one,← sq]
  rw [sum_sub_distrib,h,share]

theorem silent_iff (x : Fin k → ℝ) (h : ∑ i, x i = 1) (hp : ∀ i, 0 ≤ x i) :
    quad (share x) = 0 ↔ ∀ i, x i = 0 ∨ x i = 1 := by
  have E : quad (share x) = 0 ↔ ∑ i, x i*(1-x i) = 0 := by
    rw [gap_sum x h]; unfold quad; constructor <;> intro H <;> linarith
  rw [E, sum_eq_zero_iff_of_nonneg (fun i _ =>
    mul_nonneg (hp i) (sub_nonneg.mpr (rod_le x h hp i)))]
  simp only [mem_univ,forall_const,mul_eq_zero,sub_eq_zero,show ∀ z : ℝ, 1 = z ↔ z = 1 from fun _ => eq_comm]

theorem k_leading (M S : ℝ) :
    (M^2 + M^2*(1+2*S)) = 2*M^2*(1+S) := by ring

theorem radial_shift (M K u : ℝ) :
    -M*K*(1-u^2)/2 = -M*K/3 + M*K/3*((3*u^2-1)/2) := by ring

theorem acmc_coeff (M sigma K : ℝ) :
    2*M*sigma^2/3 - 2*M*K/3 = 2*moment M sigma K := by unfold moment; ring

theorem acmc_base (K u : ℝ) :
    (K-K*u^2) - K*(1-u^2) = 0 ∧ -K*u^2 - K*(1-u^2) = -K := by
  constructor <;> ring

theorem rod_moment (M s : ℝ) :
    moment M (2*M) (2*M^2*(1+s)) = M^3*quad s := by unfold moment quad; ring

theorem sum_rule {M : ℝ} (hm : M ≠ 0) (a : ℝ) :
    3*moment M (2*M) (M^2*(1+a))/M^3 + a = 3 := by
  unfold moment
  field_simp
  ring

theorem full_chain {M : ℝ} (hm : M ≠ 0) (x : Fin k → ℝ) (h : ∑ i, x i = 1) :
    3*quad (share x) + alpha M (rods M x) = 3 := by
  rw [rod_alpha hm x h]; unfold quad; ring

theorem range_chain (hk : 0 < k) (x : Fin k → ℝ) (h : ∑ i, x i = 1) (hp : ∀ i, 0 ≤ x i) :
    0 ≤ quad (share x) ∧ quad (share x) ≤ 2/3*(1-1/(k:ℝ)) := by
  unfold quad
  constructor
  · linarith [share_max x h hp]
  · linarith [share_min hk x h]

theorem no_oblate (s j : ℝ) (hs : s ≤ 1) (hj : j ≠ 0) :
    -(j^2) < quad s := by unfold quad; linarith [sq_pos_of_ne_zero hj]

theorem binary_quad (x : ℝ) : quad (x^2 + (1-x)^2) = 4*x*(1-x)/3 := by
  unfold quad; ring

theorem binary_max (x : ℝ) : quad (x^2 + (1-x)^2) ≤ 1/3 := by
  rw [binary_quad]; nlinarith [sq_nonneg (2*x-1)]

theorem binary_extremum (x : ℝ) : quad (x^2 + (1-x)^2) = 1/3 ↔ x = 1/2 := by
  rw [binary_quad]
  constructor
  · intro h
    have H : (2*x-1)^2 = 0 := by linarith
    linarith [sq_eq_zero_iff.mp H]
  · intro h; rw [h]; norm_num

theorem flux_comparator (M : ℝ) :
    moment M (2*M/3) (M^2*(1+1/3)) = -8*M^3/27 := by unfold moment; ring

theorem gap_product (a b c d : ℝ) :
    (c-a)*(d-b)-(c-b)*(d-a) = (b-a)*(d-c) := by ring

theorem strut_factor (a b c d : ℝ) (hab : a < b) (hbc : b < c) (hcd : c < d) :
    1 < ((c-a)*(d-b))/((c-b)*(d-a)) := by
  rw [lt_div_iff₀ (mul_pos (sub_pos.mpr hbc) (sub_pos.mpr (hab.trans (hbc.trans hcd))))]
  linarith [gap_product a b c d, mul_pos (sub_pos.mpr hab) (sub_pos.mpr hcd)]

-- p is the nonnegative winding. S and Q denote squared canonical norms.
def spin (p : ℕ) (c e : ℝ) := (p:ℝ)*((p:ℝ)^2-1)*c^2*e/4
def balance (M S Q c : ℝ) (p : ℕ) :=
  M^2 + S - Q = (1 - (p:ℝ)^2)*c^2

theorem base_to_balance (M S Q c a : ℝ) (p : ℕ)
    (ha : a = p*c) (hk : M^2+S-Q = c^2-a^2) : balance M S Q c p := by
  unfold balance; rw [hk,ha]; ring

theorem gap_formula {M S Q c : ℝ} {p : ℕ} (h : balance M S Q c p) :
    Q - (M^2+S+3*c^2) = ((p:ℝ)^2-4)*c^2 := by
  unfold balance at h; linarith

theorem winding_floor {M S Q c : ℝ} {p : ℕ} (h : balance M S Q c p)
    (hp : 2 ≤ p) : M^2+S+3*c^2 ≤ Q := by
  have h2 : (2:ℝ) ≤ p := by exact_mod_cast hp
  have h3 : 0 ≤ (p:ℝ)^2-4 := by nlinarith
  linarith [gap_formula h,mul_nonneg h3 (sq_nonneg c)]

theorem threshold_eq {M S Q c : ℝ} (h : balance M S Q c 2) :
    Q = M^2+S+3*c^2 := by
  have e := gap_formula h
  norm_num at e
  linarith

theorem unit_winding {M S Q c : ℝ} (h : balance M S Q c 1) : Q = M^2+S := by
  unfold balance at h; norm_num at h; linarith

theorem neutral_winding {M S c : ℝ} {p : ℕ} (hm : 0 < M) (hs : 0 ≤ S)
    (h : balance M S 0 c p) : p = 0 := by
  by_contra hn
  have hp : (1:ℝ) ≤ p := by exact_mod_cast Nat.one_le_iff_ne_zero.mpr hn
  have H : 1 - (p:ℝ)^2 ≤ 0 := by nlinarith
  unfold balance at h
  linarith [sq_pos_of_ne_zero hm.ne', mul_nonpos_of_nonpos_of_nonneg H (sq_nonneg c)]

theorem spin_implies_two {p : ℕ} {c e : ℝ} (h : spin p c e ≠ 0) : 2 ≤ p := by
  by_contra! hlt
  interval_cases p <;> simp [spin] at h

theorem charged_spin {M S Q c e : ℝ} {p : ℕ}
    (h : balance M S Q c p) (hj : spin p c e ≠ 0) : M^2+S+3*c^2 ≤ Q :=
  winding_floor h (spin_implies_two hj)

theorem neutral_static {M S c : ℝ} {p : ℕ} (hm : 0 < M) (hs : 0 ≤ S)
    (h : balance M S 0 c p) (e : ℝ) : spin p c e = 0 := by
  simp [neutral_winding hm hs h,spin]

theorem static_scalar {M S c : ℝ} (h : balance M S 0 c 0) (hm : 2*M = c) :
    S = 3*M^2 := by
  unfold balance at h; rw [← hm] at h; norm_num at h; linarith

theorem flux_dipole {M S Q c : ℝ} (hm : 0 < M) (hs : 0 ≤ S)
    (h : M^2+S+3*c^2 ≤ Q) : 5/48 ≤ 5*(2*Q+S)/(96*M^2) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg c]

theorem p1_countercheck : balance 1 0 1 1 1 ∧ ¬ ((1:ℝ)^2+0+3*1^2 ≤ 1) := by
  norm_num [balance]

theorem star_family (s b : ℝ) :
    balance ((2*s+b)/4) (3*b^2/16) (3*s*b/4) ((b-s)/2) 0 := by
  unfold balance; push_cast; ring

theorem charged_witness : balance 25 1152 1780 1 2 := by norm_num [balance]

end Neutral
