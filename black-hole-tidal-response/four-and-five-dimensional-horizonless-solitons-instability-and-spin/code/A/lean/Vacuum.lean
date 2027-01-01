import Mathlib
open Finset
noncomputable section
namespace Neutral

-- The integral identity and surface normalizations enter as hypotheses.
theorem one_end (outer inner source : ℝ) (balance : outer - inner = source)
    (smooth : inner = 0) (vac : source = 0) : outer = 0 := by linarith

theorem surface_charge {a q : ℝ} (ha : a ≠ 0) (h : a*q = 0) : q = 0 :=
  (mul_eq_zero.mp h).resolve_left ha

theorem spin_vanishes {J V I S : ℝ} (hV : 0 < V)
    (h : 16*Real.pi*V*J - I = S) (hi : I = 0) (hs : S = 0) : J = 0 :=
  surface_charge (by positivity) (one_end _ _ _ h hi hs)

theorem momentum_vanishes {k : ℕ} (p z : Fin k → ℝ)
    (hz : ∀ i, 0 < z i) (h : ∀ i, z i * p i = 0) : p = 0 := by
  funext i
  exact surface_charge (hz i).ne' (h i)

theorem vacuum_trace {ct M t V : ℝ} (hv : V ≠ 0) (h : V*ct = 0)
    (mass : 2*M = ct - t/2) : t = -4*M := by linarith [surface_charge hv h]

theorem spin_ratio (M J : ℝ) (h : J = 0) : |J|/M^2 = 0 := by simp [h]

theorem no_spin_match {J a : ℝ} (h : J = 0) (ha : a ≠ 0) : J ≠ a := by
  exact h ▸ Ne.symm ha

theorem komar_axial_weight (J s : ℝ) :
    2*J*s^2 - (-2*J)*2*s^2 = 6*J*s^2 := by ring

theorem komar_angular_integral (J : ℝ) :
    2*Real.pi*(6*J)*(2-2/3) = 16*Real.pi*J := by ring

theorem sourced_exception (a q : ℝ) (ha : a ≠ 0) (hq : q ≠ 0) : a*q ≠ 0 :=
  mul_ne_zero ha hq

variable {k : ℕ}
abbrev Data (k : ℕ) := Fin k → Fin k → ℝ
def tr (C : Data k) := ∑ i, C i i
def norm2 (C : Data k) := ∑ i, ∑ j, (C i j)^2
def iso (k : ℕ) (d : ℝ) : Data k := fun i j => if i = j then d else 0
def alpha (M : ℝ) (C : Data k) := (2*norm2 C + (tr C)^2)/(16*M^2)
def floorK (k : ℕ) : ℝ := 1+2/(k:ℝ)

theorem norm_pos (C : Data k) : 0 ≤ norm2 C :=
  sum_nonneg fun _ _ => sum_nonneg fun _ _ => sq_nonneg _

theorem norm_zero (C : Data k) : norm2 C = 0 ↔ C = 0 := by
  constructor
  · intro h
    funext i j
    have hi := (sum_eq_zero_iff_of_nonneg (fun a _ => show 0 ≤ ∑ b, C a b ^ 2 from
      sum_nonneg fun _ _ => sq_nonneg _)).mp h i (mem_univ i)
    exact sq_eq_zero_iff.mp ((sum_eq_zero_iff_of_nonneg
      (fun b _ => sq_nonneg (C i b))).mp hi j (mem_univ j))
  · rintro rfl
    simp [norm2]

theorem trace_iso (k : ℕ) (d : ℝ) : tr (iso k d) = k*d := by simp [tr,iso]

theorem norm_iso (k : ℕ) (d : ℝ) : norm2 (iso k d) = k*d^2 := by
  simp [norm2,iso,ite_pow]

theorem row_center (C : Data k) (d : ℝ) (i : Fin k) :
    ∑ j, ((C - iso k d) i j)^2 = (∑ j, (C i j)^2) - 2*d*C i i + d^2 := by
  have E : ∀ j, ((C - iso k d) i j)^2 =
      (C i j)^2 + (if i = j then d^2 - 2*d*C i i else 0) := by
    intro j
    by_cases h : i = j
    · subst j
      simp [iso]
      ring
    · simp [iso,h]
  simp_rw [E]
  rw [sum_add_distrib]
  simp
  ring

theorem centered_norm (C : Data k) (d : ℝ) :
    norm2 (C - iso k d) = norm2 C - 2*d*tr C + k*d^2 := by
  unfold norm2 tr
  simp_rw [row_center]
  rw [sum_add_distrib,sum_sub_distrib,← mul_sum]
  simp

theorem alpha_split (hk : 0 < k) {M : ℝ} (hm : M ≠ 0)
    (C : Data k) (ht : tr C = -4*M) :
    alpha M C = floorK k + norm2 (C - iso k (-4*M/k))/(8*M^2) := by
  have kn : (k : ℝ) ≠ 0 := by positivity
  unfold alpha floorK
  rw [centered_norm,ht]
  field_simp
  ring

theorem scalar_floor (hk : 0 < k) {M : ℝ} (hm : M ≠ 0)
    (C : Data k) (ht : tr C = -4*M) : floorK k ≤ alpha M C := by
  rw [alpha_split hk hm C ht]
  exact le_add_of_nonneg_right (div_nonneg (norm_pos _) (by positivity))

theorem rigidity (hk : 0 < k) {M : ℝ} (hm : M ≠ 0)
    (C : Data k) (ht : tr C = -4*M) :
    alpha M C = floorK k ↔ C = iso k (-4*M/k) := by
  rw [alpha_split hk hm C ht, add_eq_left, div_eq_zero_iff]
  have h : (8:ℝ)*M^2 ≠ 0 := by positivity
  simp [h,norm_zero,sub_eq_zero]

theorem sharp_data (hk : 0 < k) {M : ℝ} (hm : M ≠ 0) :
    alpha M (iso k (-4*M/k)) = floorK k := by
  have ht : tr (iso k (-4*M/k)) = -4*M := by
    rw [trace_iso]
    have hn : (k : ℝ) ≠ 0 := by positivity
    field_simp
  exact (rigidity hk hm _ ht).mpr rfl

theorem finite_gap (hk : 0 < k) : (1:ℝ) < floorK k :=
  lt_add_of_pos_right _ (by positivity)

theorem never_silent (hk : 0 < k) {M : ℝ} (hm : M ≠ 0)
    (C : Data k) (ht : tr C = -4*M) : 1 < alpha M C :=
  (finite_gap hk).trans_le (scalar_floor hk hm C ht)

theorem circle_only {M : ℝ} (hm : M ≠ 0) (C : Data 1) (ht : tr C = -4*M) :
    alpha M C = 3 := by
  have hc : C 0 0 = -4*M := by simpa [tr] using ht
  simp [alpha,norm2,tr,hc]
  field_simp
  ring

theorem two_circle_floor : floorK 2 = 2 := by norm_num [floorK]

theorem scalar_norm_conversion (F T : ℝ) :
    (F/4+T^2/8)/2 = (2*F+T^2)/16 := by ring

def dip (a : ℝ) := 5*a/96
def ph (a : ℝ) := 4*dip a/7
def gw : ℝ := 8/100000
theorem phase_coeff (a : ℝ) : ph a = 5*a/168 := by unfold ph dip; ring

theorem phase_integration (B : ℝ) :
    ((1/7-1/10)*B)/(1/5-1/8) = 4*B/7 := by ring

theorem dip_pos {a : ℝ} (ha : 1 < a) : 5/96 < dip a := by unfold dip; linarith

theorem dip_circle : dip 3 = 5/32 := by norm_num [dip]

theorem dip_equal (a : ℝ) : dip ((a-a)^2) = 0 := by simp [dip]

theorem dip_large {v : ℝ} (hv : 0 < v) (h : v ≤ 395/1000) :
    1 < dip 3/v^2 := by
  rw [dip_circle, lt_div_iff₀ (by positivity)]
  nlinarith

theorem gw_ratio (a : ℝ) : ph a/gw = (15625/42)*a := by
  rw [phase_coeff]; unfold gw; ring

theorem gw_excess {a : ℝ} (ha : 1 < a) : 372 < ph a/gw := by rw [gw_ratio]; linarith

theorem gw_one : ph 3/gw = 15625/14 := by rw [gw_ratio]; norm_num
theorem gw_two : ph 2/gw = 15625/21 := by rw [gw_ratio]; norm_num

theorem gw_strict_1 (hk : 0 < k) {M : ℝ} (hm : M ≠ 0)
    (C : Data k) (ht : tr C = -4*M) : 372 < ph (alpha M C)/gw :=
  gw_excess (never_silent hk hm C ht)

theorem first_order_error {x : ℝ} (h : 0 ≤ x) :
    1/(1+x) - (1-x) = x^2/(1+x) := by
  have h' : (1:ℝ)+x ≠ 0 := by positivity
  field_simp
  ring
end Neutral
