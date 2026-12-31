import Mathlib
namespace Audit
set_option maxHeartbeats 6000000

theorem determinant (b s l : ℝ) :
  Matrix.det !![12*(-b+l*s+2*s), 3*s*(l+1)*(b*l-2*b+3*s), -6*s*(b*l-b+2*s), -2*s*(l+1)^2;
                12*b, 3*b*(b+2*s)*(l+1), 6*b*s, 2*(2*b+s)*(l+1);
                -12*l, -3*l*s*(l+1), 6*l*s, 2*l*(l+1);
                -12*l*(b+s), -3*l*s*(3*b+s)*(l+1), 0, -4*l*s*(l+1)] =
  432*l^2*s*(s-b)^4*(l-1)*(l+1)^2 := by
  rw [Matrix.det_succ_row_zero]
  simp [Fin.sum_univ_succ, Matrix.det_fin_three, Matrix.submatrix, Fin.succAbove]
  ring

open Filter Topology
theorem no_pole (l : ℕ) (d C : ℝ)
    (h : ∀ᶠ r : ℝ in 𝓝[>] 0, |d| ≤ C*r^(l+1)) : d=0 := by
  have ht : Tendsto (fun r : ℝ => C*r^(l+1)) (𝓝[>] 0) (𝓝 (C*(0:ℝ)^(l+1))) :=
    (continuous_const.mul (continuous_id.pow (l+1))).continuousWithinAt
  have hh := ge_of_tendsto ht h
  simpa using hh

theorem all_centres {N : ℕ} (a : Fin N → ℕ → ℝ) (C : Fin N → ℕ → ℝ)
    (h : ∀ i l, ∀ᶠ r : ℝ in 𝓝[>] 0, |a i l| ≤ C i l*r^(l+1)) : a=0 := by
  funext i l
  exact no_pole l (a i l) (C i l) (h i l)

#print axioms determinant
#print axioms no_pole
#print axioms all_centres
end Audit
