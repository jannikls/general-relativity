import Mathlib

/- Finite measures witnessing lack of compactness for one signed packet.
  n is the negative spin contribution per unit of the high equal-helicity atom. -/
namespace Escape
noncomputable section

def weight (B X n : ℝ) : ℝ := (B-X)/(2*(1+n))
def four (B X n : ℝ) : ℝ := X+n*weight B X n
def scalar (B X : ℝ) : ℝ := (B-X)/2

theorem positive_weight {B X n : ℝ} (h : X < B) (hn : 0 ≤ n) :
    0 < weight B X n := by unfold weight; exact div_pos (by linarith) (by linarith)
theorem positive_four {B X n : ℝ} (h : X < B) (hx : 0 ≤ X) (hn : 0 ≤ n) :
    0 ≤ four B X n := add_nonneg hx (mul_nonneg hn (positive_weight h hn).le)
theorem positive_scalar {B X : ℝ} (h : X < B) : 0 < scalar B X := by
  unfold scalar
  linarith
theorem total {B X n : ℝ} (hn : 0 ≤ n) :
    scalar B X + four B X n + weight B X n = B := by
  unfold scalar four weight
  have hd : 0 < 1+n := by linarith
  field_simp
  ring
theorem moment (B X n : ℝ) : four B X n - n*weight B X n = X := by
  unfold four
  ring
theorem quantitative_weight {B X n N : ℝ} (h : X < B) (hn : 0 ≤ n) (hu : n ≤ N) :
    (B-X)/(2*(1+N)) ≤ weight B X n := by
  unfold weight
  exact div_le_div_of_nonneg_left (by linarith) (by linarith) (by linarith)

theorem negative_target {B X n N K T cost : ℝ} (h : X < B) (hn : 0 ≤ n)
    (hu : n ≤ N) (hk : 0 ≤ K) (hr : cost < 0)
    (hs : B*K + (B-X)/(2*(1+N))*cost < T) :
    (scalar B X + four B X n)*K + weight B X n * cost < T := by
  have hw := positive_weight h hn
  have hal := mul_le_mul_of_nonneg_right
    (show scalar B X + four B X n ≤ B by linarith [total (B:=B) (X:=X) hn]) hk
  have hneg := mul_le_mul_of_nonpos_right (quantitative_weight h hn hu) hr.le
  linarith

theorem interpolation {lo hi t : ℝ} (hl : lo < t) (hh : t < hi) :
    ∃ r : ℝ, 0 < r ∧ r < 1 ∧ (1-r)*lo + r*hi = t := by
  have hp : 0 < hi-lo := by linarith
  refine ⟨(t-lo)/(hi-lo), div_pos (by linarith) hp, ?_, ?_⟩
  · rw [div_lt_iff₀ hp]; linarith
  · field_simp
    ring

theorem face_rigidity {a b k : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hk : 0 < k)
    (he : a+k*b = 0) : a = 0 ∧ b = 0 := by
  have h : k*b = 0 := by linarith [mul_nonneg hk.le hb]
  exact ⟨by linarith, (mul_eq_zero.mp h).resolve_left hk.ne'⟩

theorem increasing_scalar {a b y z : ℝ} (ha : b < a) (hp : 0 < a) (hy : 1 ≤ y)
    (hz : y < z) : y^2*a-y*b/2 < z^2*a-z*b/2 := by
  have h : 0 < (z-y)*((z+y)*a-b/2) := mul_pos (by linarith)
    (by nlinarith [mul_pos (show 0 < z+y-2 by linarith) hp])
  nlinarith

theorem packet_only_gap {g X c y : ℝ} (hg : 0 < g) (hx : 0 < X) (hc : 0 < c)
    (hy : 0 < y) (h : X*c ≤ 4/(g*y^2)) : y^2 ≤ 4/(g*X*c) := by
  rw [le_div_iff₀ (by positivity)]
  have z := (le_div_iff₀ (by positivity : 0 < g*y^2)).mp h
  convert z using 1
  ring

end
end Escape
