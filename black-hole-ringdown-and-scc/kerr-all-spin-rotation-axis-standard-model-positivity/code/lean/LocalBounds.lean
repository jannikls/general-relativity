import Joined
import Endpoint

namespace Subdivision
open FiniteSpin Set

theorem chart_left : spin 9600000 = 240/601 := by norm_num [spin]
theorem chart_right : spin 8560000 = 2675/6037 := by norm_num [spin]

theorem below_two_fifths : (2/5 : ℝ) - 240/601 = 2/3005 := by norm_num
theorem fraction_covered : (1:ℝ) - 240/601 = 361/601 := by norm_num

/-- On the omitted side of the clipped frequency band X is nonpositive. -/
theorem threshold (m z t : ℝ) (hm : 0 ≤ m) (hz : 107/25 ≤ z)
    (ht : t ≤ -(47/100)*m) : z*(2*m+z*t) ≤ 0 := by
  have p : 0 < z := by linarith
  apply mul_nonpos_of_nonneg_of_nonpos p.le
  nlinarith [mul_le_mul_of_nonneg_left ht p.le, mul_le_mul_of_nonneg_right hz hm]

theorem lowBands (m : ℝ) (hm : 0 ≤ m) :
    Icc (-(47/100)*m) (-(37/100)*m) ∪ Icc (-(37/100)*m) (0:ℝ) =
    Icc (-(47/100)*m) 0 :=
  adjacent (by linarith) (by linarith)

/-- A ratio bound for the angular factor on direct sectorals. -/
theorem sectoral {u C D I g : ℝ}
    (hu : 0 ≤ u) (ub : u ≤ 1/260) (hc : 0 ≤ C) (cb : C ≤ 987/1000)
    (hi : 0 ≤ I)
    (kinetic : D ≤ u + 4*u^2 + 4*(1+C)/(1-C)*u^2)
    (potential : (1-2*u)^2*I ≤ 1+u+4*u^2+C^2+4*u*C)
    (sobolev : g^2 ≤ 4*D*I) : g ≤ 1/3 := by
  have r : 4*(1+C)/(1-C) ≤ 612 := by
    rw [div_le_iff₀ (by linarith : 0 < 1-C)]
    linarith
  have d2 : u^2 ≤ (1/260:ℝ)^2 := pow_le_pow_left₀ hu ub 2
  have d : D ≤ 13/1000 := by
    linarith [mul_le_mul_of_nonneg_right r (sq_nonneg u)]
  have fac : (129/130:ℝ)^2 ≤ (1-2*u)^2 :=
    pow_le_pow_left₀ (by norm_num) (by linarith) 2
  have i : I ≤ 21/10 := by
    have ch : C ≤ 1 := by linarith
    linarith [mul_le_mul_of_nonneg_right fac hi, pow_le_pow_left₀ hc ch 2,
      mul_le_mul_of_nonneg_left ch hu]
  have w := mul_le_mul d i hi (by norm_num : (0:ℝ) ≤ 13/1000)
  nlinarith

theorem chromatic {u z t : ℝ} (hu : 0 ≤ u) (ub : u ≤ 1/260)
    (hz : 107/25 ≤ z) (hb : z ≤ 24/5) (ht : t ≤ 16/5) :
    1-1/(1+z^2)+z*(1/2-1/(1+z^2))*u*t ≤ 987/1000 := by
  have pos : 0 < 1+z^2 := by positivity
  have lo : (25/601:ℝ) ≤ 1/(1+z^2) := by
    rw [le_div_iff₀ pos]
    nlinarith
  have hi : 1/(1+z^2) ≤ 1/2 := by
    rw [div_le_iff₀ pos]
    nlinarith
  have z0 : 0 ≤ z := by linarith
  have d : 0 ≤ 1/2-1/(1+z^2) := by linarith
  have e := mul_le_mul hb (show 1/2-1/(1+z^2) ≤ (1/2-25/601:ℝ) by linarith)
    d (by norm_num : (0:ℝ) ≤ 24/5)
  have f := mul_le_mul e ub hu (by norm_num)
  linarith [mul_le_mul_of_nonneg_left ht (mul_nonneg (mul_nonneg z0 d) hu)]

theorem discount {m g G w : ℝ} (hm : 0 < m) (hg : g/m ≤ 1/3)
    (hG : m ≤ G) (hw : 0 ≤ w) : g*w ≤ G*w/3 := by
  rw [div_le_iff₀ hm] at hg
  linarith [mul_le_mul_of_nonneg_right (show g ≤ G/3 by linarith) hw]

/-- Independently lower-bound the amplitude or its negative along a chord. -/
theorem squareFloor (a b e x t : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1)
    (he : |x - ((1-t)*a+t*b)| ≤ e) :
    max 0 (max (min a b) (min (-a) (-b)) - e) ^ 2 ≤ x^2 := by
  rw [← sq_abs x]
  apply pow_le_pow_left₀ (le_max_left _ _)
  apply max_le (abs_nonneg x)
  rw [sub_le_iff_le_add, max_le_iff]
  obtain ⟨hl,hu⟩ := abs_le.mp he
  constructor
  · linarith [le_abs_self x, mul_le_mul_of_nonneg_left (min_le_left a b) (sub_nonneg.mpr ht'),
      mul_le_mul_of_nonneg_left (min_le_right a b) ht]
  · linarith [neg_le_abs x, mul_le_mul_of_nonneg_left (min_le_left (-a) (-b)) (sub_nonneg.mpr ht'),
      mul_le_mul_of_nonneg_left (min_le_right (-a) (-b)) ht]

end Subdivision
#print axioms Subdivision.chart_left
#print axioms Subdivision.chart_right
#print axioms Subdivision.below_two_fifths
#print axioms Subdivision.fraction_covered
#print axioms Subdivision.threshold
#print axioms Subdivision.lowBands
#print axioms Subdivision.sectoral
#print axioms Subdivision.chromatic
#print axioms Subdivision.discount
#print axioms Subdivision.squareFloor
