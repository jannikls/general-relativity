import KdsAll.Coefficients

namespace KdsAll.Left
noncomputable section
set_option maxHeartbeats 100000000
set_option maxRecDepth 8192

theorem expansion (x s c u e : ℝ) : remainder x s c u e = evaluate x s c u e coeffs := by
  simp only [remainder, reduced, coeffs, evaluate, horner, Nat.cast_ofNat, Nat.cast_zero]
  ring

end
end KdsAll.Left
