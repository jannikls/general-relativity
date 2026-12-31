import PoleUnion
import PoleAnalysis

namespace Covariance
noncomputable section

/-- Smaller eigenvalue of the thermal covariance block. -/
theorem smallEigenvalue {X : ℝ} (hx : 0 < X) :
    (Real.exp X ^ 2 + 1)/(Real.exp X ^ 2 - 1) -
      2 * Real.exp X / (Real.exp X ^ 2 - 1) = Real.tanh (X / 2) := by
  rw [Polar.thermalIdentity]
  have h : 1 < Real.exp X := Real.one_lt_exp_iff.mpr hx
  have hh : 0 < Real.exp X ^ 2 - 1 := by nlinarith
  field_simp
  ring

/-- A,B include |t|.  J is the half comparison power.
    The lower bound allows every split into reflection and transmission. -/
theorem covariance {A B R T C H z J D F X : ℝ}
    (ha : 0 ≤ A) (hb : 0 ≤ B) (hr : 0 ≤ R) (ht : 0 ≤ T) (tot : R + T = 1)
    (hs : 0 ≤ H) (eig : C - H = Real.tanh (X / 2))
    (cross : -H * Real.sqrt (R * A) * Real.sqrt B ≤ z)
    (power : A + B = 2 * (D + J))
    (flux : 2*F = C * (B + R*A) + T*A + 2*z - 2*J) :
    Real.tanh (X/2) * D - (1-Real.tanh (X/2))*J ≤ F := by
  have p := sq_nonneg (Real.sqrt (R*A) - Real.sqrt B)
  rw [sub_sq, Real.sq_sqrt (mul_nonneg hr ha), Real.sq_sqrt hb] at p
  have q := mul_nonneg hs p
  have h : 0 ≤ (1-(C-H)) * (T*A) := by
    rw [eig]
    exact mul_nonneg (sub_nonneg.mpr (Polar.finiteTemperature X).le) (mul_nonneg ht ha)
  rw [← eig]
  linarith only [flux,cross,q,h,congrArg (fun x : ℝ => (C-H)*x) power,
    congrArg (fun x : ℝ => (C-H)*A*x) tot]

theorem finiteGain {X D J F T : ℝ} (f : F = T*D) (t : 0 ≤ T) (d : 0 ≤ D)
    (cov : Real.tanh (X/2)*D-(1-Real.tanh (X/2))*J ≤ F) :
    max 0 (Real.tanh (X/2)*D-(1-Real.tanh (X/2))*J) ≤ F :=
  max_le (by rw [f]; exact mul_nonneg t d) cov

theorem penalty {v : ℝ} (hv : 0 < v) (lim : v < 3) :
    v/2 + v/(Real.exp (2*Real.pi*v) - 1) < 2 := by
  have hp := Real.pi_gt_three
  have h := Real.add_one_le_exp (2*Real.pi*v)
  have w : 0 < Real.exp (2*Real.pi*v)-1 := by nlinarith
  have k : v/(Real.exp (2*Real.pi*v)-1) < 1/2 := by
    rw [div_lt_iff₀ w]
    nlinarith
  linarith

end
end Covariance

#print axioms Covariance.smallEigenvalue
#print axioms Covariance.covariance
#print axioms Covariance.finiteGain
#print axioms Covariance.penalty
