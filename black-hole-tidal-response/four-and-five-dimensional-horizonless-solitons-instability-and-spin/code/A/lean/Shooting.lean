import Spectrum
noncomputable section
namespace Shoot
open Bubble Set
def lo : ℝ := 0.2190401005084600412788997540353285474651406372
def hi : ℝ := 0.2190401005084600412788997540353285474651406373
def rounded : ℝ := 0.2190401005084600412788997540353285474651

theorem bracket_size : hi-lo = 1/10^46 := by norm_num [hi,lo]
theorem bracket_order : lo ≤ hi := by norm_num [hi,lo]
theorem bracket_round {x : ℝ} (h : x ∈ Icc lo hi) :
    |x-rounded| < 5/10^41 := by
  rcases h with ⟨hl,hh⟩
  unfold lo at hl
  unfold hi at hh
  unfold rounded
  rw [abs_lt]
  constructor <;> linarith

theorem bracket_scale {x : ℝ} (h : x ∈ Icc lo hi) :
    76/100 < 16*x^2 ∧ 16*x^2 < 78/100 := by
  rcases h with ⟨hl,hh⟩
  unfold lo at hl
  unfold hi at hh
  have E : 219/1000 < x := by linarith
  have F : x < 220/1000 := by linarith
  constructor <;> nlinarith

def drag (r : ℝ) := (2*r-1)/(r*(r-1))
def pot (r u : ℝ) := (u*r^2-6/(4*r-3)^2)/(r*(r-1))

theorem drag_range {r : ℝ} (hr : 81 ≤ r) : 0 ≤ drag r ∧ drag r ≤ 1/20 := by
  have hr' : 1 < r := by linarith
  have hp : 0 < r*(r-1) := by apply mul_pos <;> linarith
  unfold drag
  constructor
  · exact div_nonneg (by linarith) hp.le
  · rw [div_le_iff₀ hp]; nlinarith

theorem pot_range {r u : ℝ} (hr : 81 ≤ r) (ha : 76/100 < u) (hb : u < 78/100) :
    3/4 < pot r u ∧ pot r u < 1 := by
  have hp : 0 < r*(r-1) := by apply mul_pos <;> linarith
  have hd : 0 < (4*r-3)^2 := sq_pos_of_ne_zero (by linarith)
  have he : 6/(4*r-3)^2 < 1 := by rw [div_lt_iff₀ hd]; nlinarith
  have hf : 0 ≤ 6/(4*r-3)^2 := by positivity
  unfold pot
  rw [lt_div_iff₀ hp,div_lt_iff₀ hp]
  constructor
  · nlinarith [mul_le_mul_of_nonneg_right ha.le (sq_nonneg r)]
  · nlinarith [mul_le_mul_of_nonneg_right hb.le (sq_nonneg r)]

theorem barriers {x r : ℝ} (h : x ∈ Icc lo hi) (hr : 81 ≤ r) :
    (1/2:ℝ)^2-drag r*(1/2)-pot r (16*x^2) < 0 ∧
    (2:ℝ)^2-drag r*2-pot r (16*x^2) > 0 := by
  have D := drag_range hr
  have S := bracket_scale h
  have P := pot_range hr S.1 S.2
  exact ⟨barrier_lo D.1 P.1,barrier_hi D.2 P.2⟩

-- W is the cross-multiplied discrepancy at the match point.
def wr (y d Y D : ℝ) := d*Y-y*D
theorem wr_sign {y d Y D : ℝ} (hy : 0 < y) (hY : 0 < Y) :
    0 < d/y-D/Y ↔ 0 < wr y d Y D := by
  rw [sub_pos,div_lt_div_iff₀ hY hy,wr,sub_pos,mul_comm D]

theorem wr_affine (y d A B C D t : ℝ) :
    wr y d ((1-t)*A+t*C) ((1-t)*B+t*D) =
    (1-t)*wr y d A B + t*wr y d C D := by unfold wr; ring

theorem bracket_root (F : ℝ → ℝ) (hc : ContinuousOn F (Icc lo hi))
    (a b c d t u : ℝ) (ha : a < 0) (hb : b < 0) (hc' : 0 < c) (hd : 0 < d)
    (ht : t ∈ Icc (0:ℝ) 1) (hu : u ∈ Icc (0:ℝ) 1)
    (hl : F lo = (1-t)*a+t*b) (hh : F hi = (1-u)*c+u*d) :
    ∃ x ∈ Icc lo hi, F x = 0 ∧ |x-rounded| < 5/10^41 := by
  have H1 := affine_sign (neg_pos.mpr ha) (neg_pos.mpr hb) ht.1 ht.2
  have H2 := affine_sign hc' hd hu.1 hu.2
  have h : (0:ℝ) ∈ Icc (F lo) (F hi) := by constructor <;> linarith
  obtain ⟨x,hx,he⟩ := intermediate_value_Icc bracket_order hc h
  exact ⟨x,hx,he,bracket_round hx⟩

end Shoot
