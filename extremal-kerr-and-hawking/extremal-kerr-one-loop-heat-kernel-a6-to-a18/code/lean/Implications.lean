import Laws

namespace KerrHeat
-- The input intervals here are hypotheses, in units of 10⁻³.
theorem matter_value : (-14.15:ℚ)+3*(-2.034) = -20.252 := by norm_num

theorem matter_box (p d : ℝ) (hp : |p + 14.15| ≤ 0.05) (hd : |d + 2.034| ≤ 0.005) :
    |p + 3*d + 20.252| ≤ 0.065 := by
  rw [abs_le] at *
  constructor <;> linarith

theorem photon_offset : (-34.9:ℚ) - (-14.15) = -20.75 := by norm_num

theorem photon_offset_residual : (-20.75:ℚ) + 1000/48 = 1/12 := by norm_num

theorem photon_within (p : ℝ) (hp : -14.18 ≤ p ∧ p ≤ -14.13) :
    |p+14.15| ≤ 0.05 := by rw [abs_le]; constructor <;> linarith

theorem photon_early_out : |(-14.28:ℚ)+14.15| > 0.05 := by norm_num

theorem photon_full_rows_out : |(-14.033:ℚ)+14.15| > 0.05 := by norm_num

theorem neutrino_early_out : |(-2.052:ℚ)+2.034| > 0.005 := by norm_num

theorem scalar_early_out : |(-0.5661:ℚ)+0.5643| > 0.001 := by norm_num

theorem photon_midmass : (8:ℚ) < 100*(0.13763/0.12691 - 1) ∧
    100*((0.13763:ℚ)/0.12691 - 1) < 9 := by norm_num

theorem massless_free_not_flat : |(-0.13763:ℚ)+0.12691| > 0.003*0.12691 := by norm_num

def mis (s : ℚ) := (12*s^4-7*s^2)/384
def hid (s : ℚ) := s^2*(4*s^2-1)/384
def offset (s : ℚ) := -s^2*(2*s^2-1)/48

theorem offset_combine (s : ℚ) : -(mis s + hid s) = offset s := by unfold mis hid offset; ring
theorem offset_scalar : offset 0 = 0 := by norm_num [offset]
theorem offset_weyl : offset (1/2) = 1/384 := by norm_num [offset]
theorem offset_photon : offset 1 = -1/48 := by norm_num [offset]
theorem offset_grav : offset 2 = -7/12 := by norm_num [offset]
theorem mis_weyl : mis (1/2) = -1/384 := by norm_num [mis]
theorem mis_photon : mis 1 = 5/384 := by norm_num [mis]
theorem mis_grav : mis 2 = 41/96 := by norm_num [mis]
theorem lever (a b : ℝ) (f : ℝ → ℝ) (h : ∀ s, f s = a*s^2 + b*s^4) :
    f 2 = 20 * f 1 - 64 * f (1/2) := by simp only [h]; ring

-- A sixth-order term evades all three matter checks.
noncomputable def invisible (s : ℝ) := s^2 * (s^2 - 1/4) * (s^2 - 1)
theorem unseen_by_matter : invisible 0 = 0 ∧ invisible (1/2) = 0 ∧ invisible 1 = 0 := by
  norm_num [invisible]
theorem changes_grav (c : ℝ) : c * invisible 2 = 45*c := by unfold invisible; ring

theorem grav_split : (-1.0075:ℚ) - offset 2 = -509/1200 := by norm_num [offset]
theorem grav_alternate : (-0.864:ℚ) + mis 2 = -5243/12000 := by norm_num [mis]
theorem regulator_gap : |(-509/1200:ℚ)+5243/12000| = 51/4000 := by norm_num

end KerrHeat
