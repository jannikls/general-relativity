import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

set_option autoImplicit false
namespace Squeeze

-- SI throughout. t is a fixed frequency divided by c in the cutoff recast.
def budget (n : ℕ) (P t R : ℝ) : ℝ := P * (1 + (t*R)^2) * R^n

theorem monotone_budget {P Q t u R r : ℝ} (n : ℕ)
    (hP : 0 ≤ P) (hQ : P ≤ Q) (ht : 0 ≤ t) (hu : t ≤ u)
    (hR : 0 ≤ R) (hr : R ≤ r) : budget n P t R ≤ budget n Q u r := by
  have pq := hP.trans hQ
  have ut := ht.trans hu
  have a := mul_le_mul hu hr hR ut
  have b := pow_le_pow_left₀ (mul_nonneg ht hR) a 2
  exact mul_le_mul (mul_le_mul hQ (add_le_add_right b 1) (by positivity) pq)
    (pow_le_pow_left₀ hR hr n) (by positivity) (by positivity)

theorem limit {K L P Q t u R r : ℝ} {n : ℕ} (hL : L ≤ K)
    (hP : 0 ≤ P) (hQ : P ≤ Q) (ht : 0 ≤ t) (hu : t ≤ u)
    (hR : 0 ≤ R) (h : K ≤ budget n P t R) (hcut : budget n Q u r < L) : r < R := by
  by_contra! hle
  exact (not_lt_of_ge ((hL.trans h).trans (monotone_budget n hP hQ ht hu hR hle))) hcut

theorem window {K P t b : ℝ} {n : ℕ} (hp : 0 ≤ P) (ht : 0 ≤ t) (hb : 0 ≤ b) :
    (∃ R : ℝ, 0 ≤ R ∧ R ≤ b ∧ K ≤ budget n P t R) ↔ K ≤ budget n P t b := by
  constructor
  · rintro ⟨R,hR,hr,h⟩
    exact h.trans (monotone_budget n hp le_rfl ht le_rfl hR hr)
  · exact fun h => ⟨b,hb,le_rfl,h⟩

theorem lpf_floor {x y : ℝ} (hy : 0 < y) (cap : y ≤ 9.91783e-13)
    (trade : 1/4 ≤ x*y) : 2.5205e11 ≤ x := by
  by_contra! h
  have a := mul_lt_mul_of_pos_right h hy
  have b : 2.5205e11*y ≤ (2.5205e11:ℝ)*9.91783e-13 :=
    mul_le_mul_of_nonneg_left cap (by norm_num)
  exact (not_lt_of_ge trade) ((a.trans_le b).trans (by norm_num))

theorem scalar_floor {α β : ℝ} (full : β ≤ α/4) :
    3*α/8 ≤ (α-β)/2 := by linarith

theorem eliminate_colour {K P R t : ℝ} {n : ℕ}
    (h : K/(1+(t*R)^2) ≤ P*R^n) : K ≤ budget n P t R := by
  rw [div_le_iff₀ (by positivity : 0 < 1+(t*R)^2)] at h
  unfold budget
  exact h.trans_eq (by ring)

theorem dp_white {D P R : ℝ} (d : 9.9276e-46 ≤ D) (p : 0 ≤ P)
    (q : P ≤ 3.824e-21) (r : 0 ≤ R) (h : D ≤ budget 3 P 0 R) : 6.379e-9 < R := by
  apply limit d p q (le_refl 0) (le_refl 0) r h
  norm_num [budget]

theorem ultra_white {A x P R : ℝ} (a : 1.8724e-70 ≤ A) (b : 2.5205e11 ≤ x)
    (p : 0 ≤ P) (q : P ≤ 3.824e-21) (r : 0 ≤ R) (h : A*x ≤ budget 5 P 0 R) :
    2.619e-8 < R := by
  apply limit (mul_le_mul a b (by norm_num) (le_trans (by norm_num) a)) p q (le_refl 0) (le_refl 0) r h
  norm_num [budget]

theorem cov_white {A x P R : ℝ} (a : 1.8724e-70 ≤ A) (b : 5.9335e22 ≤ x)
    (p : 0 ≤ P) (q : P ≤ 3.824e-21) (r : 0 ≤ R) (h : A*x ≤ budget 5 P 0 R) :
    4.927e-6 < R := by
  apply limit (mul_le_mul a b (by norm_num) (le_trans (by norm_num) a)) p q (le_refl 0) (le_refl 0) r h
  norm_num [budget]

theorem dp_cut {D P t R : ℝ} (d : 9.9276e-46 ≤ D) (p : 0 ≤ P) (q : P ≤ 1.11923e-17)
    (s : 0 ≤ t) (u : t ≤ 7.095e11) (r : 0 ≤ R) (h : D ≤ budget 3 P t R) :
    4.457e-11 < R := by
  apply limit d p q s u r h
  norm_num [budget]

theorem ultra_cut {A x P t R : ℝ} (a : 1.8724e-70 ≤ A) (b : 2.5205e11 ≤ x)
    (p : 0 ≤ P) (q : P ≤ 1.11923e-17) (s : 0 ≤ t) (u : t ≤ 7.095e11)
    (r : 0 ≤ R) (h : A*x ≤ budget 5 P t R) : 5.05e-10 < R := by
  apply limit (mul_le_mul a b (by norm_num) (le_trans (by norm_num) a)) p q s u r h
  norm_num [budget]

theorem cov_cut {A x P t R : ℝ} (a : 1.8724e-70 ≤ A) (b : 5.9335e22 ≤ x)
    (p : 0 ≤ P) (q : P ≤ 1e-11) (s : 0 ≤ t) (u : t ≤ 3.34e5)
    (r : 0 ≤ R) (h : A*x ≤ budget 5 P t R) : 6.443e-8 < R := by
  apply limit (mul_le_mul a b (by norm_num) (le_trans (by norm_num) a)) p q s u r h
  norm_num [budget]

theorem witness :
    1.8725e-70 * 5.9336e22 ≤ budget 5 3.813e-21 0 1e-5 ∧ (1e-5:ℝ) < 37.06e-6 := by
  norm_num [budget]

theorem width {a b : ℝ} (h : 4.927e-6 < a) (k : b ≤ 37.07e-6) : b/a < 7.53 := by
  rw [div_lt_iff₀ (by linarith : 0 < a)]
  linarith

theorem contrast {base lo hi : ℝ} (b : 275.11015 ≤ base) (B : base ≤ 275.11016)
    (l : lo ≤ 278.94813) (u : 278.95073 ≤ hi) :
    lo-base < 3.84 ∧ 3.84 < hi-base := by constructor <;> linarith

theorem digitized :
    (3+13+18+12+22+211+12+9+1+3+6+4+3+9+14+14+22 : ℕ) = 376 ∧
    (1+376 : ℕ) = 377 := by norm_num

end Squeeze
#print axioms Squeeze.monotone_budget
#print axioms Squeeze.limit
#print axioms Squeeze.window
#print axioms Squeeze.lpf_floor
#print axioms Squeeze.scalar_floor
#print axioms Squeeze.eliminate_colour
#print axioms Squeeze.dp_white
#print axioms Squeeze.ultra_white
#print axioms Squeeze.cov_white
#print axioms Squeeze.dp_cut
#print axioms Squeeze.ultra_cut
#print axioms Squeeze.cov_cut
#print axioms Squeeze.witness
#print axioms Squeeze.width
#print axioms Squeeze.contrast
#print axioms Squeeze.digitized
