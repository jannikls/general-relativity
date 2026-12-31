import Trapping
import Gap.Cubic
namespace Bridge
-- Divide the primary transform coordinate by mass before evaluating H.
theorem units (M a Q A x : ℝ) (hM : 0 < M) (hx : 0 < x) :
    Trapping.phi M (M^2-(a^2+Q^2)) A x =
    Gap.Orbit.turn (x/M) A (a^2+Q^2) M := by
  unfold Trapping.phi Gap.Orbit.turn
  field_simp
  ring

theorem moving (C d L g : ℝ) :
    (L-d/2)^2-(C+d/2)^2-g = (L+C)*(L-(C+d))-g := by ring

theorem carter (m t v : ℝ) (hv : 0 < v) (hu : v ≤ 1) (h : 2*t^2 ≤ m*t) :
    (m-t)^2 ≤ (m-t*v)^2/v := by
  have hh : t^2 ≤ m^2 := by nlinarith [sq_nonneg (m-t)]
  apply (le_div_iff₀ hv).2
  have hp : 0 ≤ m^2-v*t^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sq_nonneg t)]
  nlinarith [mul_nonneg (sub_nonneg.mpr hu) hp]

theorem flux (r u v w : ℝ) :
    r*(w^2*u^2+w^2*v^2)+r*w^2*(u^2+v^2)=2*r*w^2*(u^2+v^2) := by ring

theorem gapShift (d h b l : ℝ) :
    b - l*d = d*(2+h)/4 ↔ 4*b=d*(2+h+4*l) := by constructor <;> intro H <;> linarith

theorem threshold (w a m D : ℝ) (hw : w ≠ 0) (hd : 0 < D) :
    (D-a*m/w)*w^2/D=w*(w-m*(a/D)) := by field_simp
end Bridge
