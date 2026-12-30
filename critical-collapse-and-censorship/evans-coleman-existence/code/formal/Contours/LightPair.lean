module
public import Contours.Bernstein

/-! At the light boundary the first two weights agree and the two
summands have opposite signs. -/
@[expose] public section
namespace Contours

theorem pair_light {h y Z : ℝ} (hh : 0.732 ≤ -h) (hh' : -h ≤ 0.733)
    (hy : 2.732 ≤ 1+y) (hz : 0 ≤ Z) (hZ : Z ≤ 0.8) :
    let q := Z/((1+y)*h^2)
    0 ≤ q ∧ q < 0.56 ∧ |(-1)*h+(-1)*q| < 0.74 := by
  have hm := mul_le_mul hy (pow_le_pow_left₀ (by norm_num) hh 2)
    (by positivity) (by linarith)
  rw [neg_sq] at hm
  have hd : 0 < (1+y)*h^2 := lt_of_lt_of_le (by norm_num) hm
  have hq := div_nonneg hz hd.le
  have hu : Z/((1+y)*h^2) < 0.56 := (div_lt_iff₀ hd).mpr (by linarith)
  exact ⟨hq, hu, abs_lt.mpr ⟨by linarith, by linarith⟩⟩

theorem signed_parameters {l : ℕ} (hl : 56 ≤ l)
    {α η : ℝ} (ha : 0 ≤ α) (he : 0 ≤ η) (hb : η ≤ 5/9)
    (hc : α^2 * (l:ℝ) * (l+1) = 1) :
    α * η ≤ 1/100 ∧ α * η * α ≤ 1/5600 := by
  have hl' : (56:ℝ) ≤ l := by exact_mod_cast hl
  have h : α^2 ≤ 1/3192 := by
    have hu : (3192:ℝ) ≤ (l:ℝ)*(l+1) := by nlinarith
    nlinarith only [hc, mul_le_mul_of_nonneg_left hu (sq_nonneg α)]
  have hu : α ≤ 1/56 := by nlinarith
  constructor
  · exact (mul_le_mul hu hb he (by norm_num)).trans (by norm_num)
  rw [mul_right_comm, ← sq]
  exact (mul_le_mul h hb he (by norm_num)).trans (by norm_num)

theorem signed_rows {η ε εα u v w : ℝ}
    (hη : η ≤ 5/9) (hε : ε ≤ 1/100) (hεα : εα ≤ 1/5600)
    (hu : u ≤ η * 74/60 + εα * 26000/(73*60))
    (hv : v ≤ 4/7 * ε * (45/100 + 55/16 * (7/100))/(47/1000))
    (hw : w ≤ 16/7 * εα / (73*65/10000)) :
    u+v < 800/1000 ∧ u+w < 800/1000 ∧ v+w < 800/1000 := by
  constructor
  · linarith
  constructor <;> linarith

theorem extended_parameters {l : ℕ} (hl : 49 ≤ l)
    {α η : ℝ} (ha : 0 ≤ α) (he : 0 ≤ η) (hb : η ≤ 2/3)
    (hc : α^2 * (l:ℝ) * (l+1) = 1) :
    α * η ≤ 1/73 ∧ α * η * α ≤ 1/3600 := by
  have hl' : (49:ℝ) ≤ l := by exact_mod_cast hl
  have h : α^2 ≤ 1/2450 := by
    have hu : (2450:ℝ) ≤ (l:ℝ)*(l+1) := by nlinarith
    nlinarith only [hc, mul_le_mul_of_nonneg_left hu (sq_nonneg α)]
  have hu : α ≤ 1/49 := by nlinarith
  constructor
  · exact (mul_le_mul hu hb he (by norm_num)).trans (by norm_num)
  rw [mul_right_comm, ← sq]
  exact (mul_le_mul h hb he (by norm_num)).trans (by norm_num)

theorem extended_rows {η ε εα u v w : ℝ}
    (hη : η ≤ 2/3) (hε : ε ≤ 1/73) (hεα : εα ≤ 1/3600)
    (hu : u ≤ η * 74/60 + εα * 26000/(73*60))
    (hv : v ≤ 4/7 * ε * (45/100 + 55/16 * (7/100))/(47/1000))
    (hw : w ≤ 16/7 * εα / (73*65/10000)) :
    u+v ≤ 969/1000 ∧ u+w ≤ 969/1000 ∧ v+w ≤ 969/1000 := by
  constructor
  · linarith
  constructor <;> linarith

end Contours
