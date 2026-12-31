import Covariance
open Set
namespace Covariance
noncomputable section

def halfReference (t : ℝ) : ℝ :=
  t / 2 + t / (Real.exp (2 * Real.pi * t) - 1)

theorem signedPower {A B t D : ℝ} (h : t ≠ 0) (p : A - B = t)
    (d : D = A - t / (1 - Real.exp (-(2 * Real.pi * t)))) :
    A+B = 2*(D + halfReference t) := by
  have ht : Real.exp (2 * Real.pi * t) ≠ 1 := by
    intro he
    have hh := Real.exp_injective (he.trans Real.exp_zero.symm)
    exact (mul_ne_zero (mul_ne_zero (by norm_num) Real.pi_ne_zero) h) hh
  have h1 := sub_ne_zero.mpr ht
  have h2 := Real.exp_pos (2 * Real.pi * t)
  have he : 1 - (Real.exp (2 * Real.pi * t))⁻¹ =
      (Real.exp (2 * Real.pi * t) - 1) / Real.exp (2 * Real.pi * t) := by
    rw [sub_div,div_self h2.ne',one_div]
  have hb : B = A - t := by linarith
  rw [d,Real.exp_neg,hb,he,div_div_eq_mul_div]
  unfold halfReference
  have hh : t * Real.exp (2 * Real.pi * t) / (Real.exp (2 * Real.pi * t) - 1) -
      t / (Real.exp (2 * Real.pi * t) - 1) = t := by
    rw [← sub_div, div_eq_iff h1]
    ring
  linarith only [hh]

theorem exactGain {X t A B R T z D F : ℝ}
    (hx : 0 < X) (h : t ≠ 0) (ha : 0 ≤ A) (hb : 0 ≤ B)
    (hr : 0 ≤ R) (ht : 0 ≤ T) (tot : R + T = 1)
    (p : A - B = t) (d : D = A - t / (1 - Real.exp (-(2*Real.pi*t))))
    (hd : 0 ≤ D) (current : F = T * D)
    (cross : -(2 * Real.exp X / (Real.exp X ^ 2 - 1)) * Real.sqrt (R * A) * Real.sqrt B ≤ z)
    (flux : 2*F = (Real.exp X ^ 2 + 1)/(Real.exp X ^ 2 - 1) * (B+R*A) +
      T*A + 2*z - 2*halfReference t) :
    max 0 (Real.tanh (X/2)*D - (1-Real.tanh (X/2))*halfReference t) ≤ F := by
  have e : 1 < Real.exp X := Real.one_lt_exp_iff.mpr hx
  have v : 0 < Real.exp X ^ 2 - 1 := by nlinarith
  exact finiteGain current ht hd
    (covariance ha hb hr ht tot (by positivity) (smallEigenvalue hx) cross
      (signedPower h p d) flux)

theorem capBound {O G P W : Polar.Field} {a z n : ℝ}
    (H : Polar.Above O G P W) (ha : a ∈ Ico (1300/1301:ℝ) 1)
    (hz : Polar.pole z) (hn : n ∈ Icc (0:ℝ) 5) :
    0.000002455 + 0.323210 * Endpoint.κ a ^ 2 ≤
      Endpoint.κ a ^ 2 * Polar.mix G P W n a z := by
  rw [Polar.reflectMix H.sg H.sp H.sw hz]
  have g := (Endpoint.cap O G H.cap.1 a ha 0 Polar.halfNorth).2.1
  have p := CapMatter.scaledPhoton O G P W H.cap a ha 0 Polar.halfNorth
  have w := Polar.weightedTerm (Polar.capW H ha) (by norm_num) hn.1 hn.2
  have h : 0.323210 ≤ G a 0 + n * W a 0 := by linarith
  unfold Polar.mix
  linarith only [p, mul_le_mul_of_nonneg_left h (sq_nonneg (Endpoint.κ a))]
end
end Covariance

#print axioms Covariance.signedPower
#print axioms Covariance.exactGain
#print axioms Covariance.capBound
