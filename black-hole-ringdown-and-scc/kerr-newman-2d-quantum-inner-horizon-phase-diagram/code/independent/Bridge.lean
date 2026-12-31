import Cone
import Bounds

namespace Reconciliation
open Corner KNCone Audit

theorem same_mean (y : ℝ) : Corner.P y = Phi 0 y := by
  unfold Corner.P Phi F0 F2
  ring

theorem same_slope (x : ℝ) (hx : 0 ≤ x) : Corner.R x = Audit.slope (x^2) := by
  unfold Corner.R Audit.slope
  rw [Real.sqrt_div (sq_nonneg _), Real.sqrt_sq hx]

theorem same_roots (x : ℝ) (hx : 0 < x) :
    Corner.F x = 0 ↔ Root 0 (x^2) := by
  rw [Corner.F, same_mean, Root, and_iff_right (sq_pos_of_pos hx)]

theorem phase_lambda55 (x : ℝ) (hx : 0 < x) (h : Corner.F x = 0) :
    6884853618073002999486365536655762065911275701248491180/10^55 < Corner.R x ∧
    Corner.R x < 6884853618073002999486365536655762065911275701248491181/10^55 := by
  rw [same_slope x hx.le]
  exact avg_lambda55 ((same_roots x hx).mp h)

#print axioms same_mean
#print axioms same_slope
#print axioms same_roots
#print axioms phase_lambda55
theorem reject_coeff_average : ¬ ((List.range 11).map (coeffF 0) = [-58/5544,0,-223/3240,0,-1457/11340,0,1/135,0,671/3780,0,52/567]) := by
  rw [coeff_average]
  norm_num
#print axioms reject_coeff_average
theorem reject_coeff_pole : ¬ ((List.range 11).map (coeffF 1) = [-59/5544,0,-2238/22680,0,-1271/5670,0,1/90,0,328/945,0,59/324]) := by
  rw [coeff_pole]
  norm_num
#print axioms reject_coeff_pole
theorem reject_coeff_equator : ¬ ((List.range 11).map (coeffF (-1/2)) = [-59/5544,0,-611/11340,0,-1829/22680,0,1/180,0,702/7560,0,211/4536]) := by
  rw [coeff_equator]
  norm_num
#print axioms reject_coeff_equator
theorem reject_coeff_neutrino : ¬ ((List.range 8).map coeffN = [-456/80640,0,-17/3840,0,1/768,0,1/3840,0]) := by
  rw [coeff_neutrino]
  norm_num
#print axioms reject_coeff_neutrino
end Reconciliation
