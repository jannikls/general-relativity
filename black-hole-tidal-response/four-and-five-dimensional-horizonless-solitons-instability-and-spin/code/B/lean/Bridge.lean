import Refine
open Real
namespace Bridge
noncomputable section

/-- U=x+iA, V=y+iB describe a pairing of the four directions. -/
def Z (M D j : ℝ) := ((M-D)^2+j^2)/4
def reY (r u d M D j A B x y : ℝ) :=
  2*Z M D j*(r-u)-d*(x*y+A*B)*(r+u)/8 + d*((M-D)*(x+y)-j*(A+B))/4
def imY (r u d M D j A B x y : ℝ) :=
  -d*(A*y-B*x)*(r+u)/8 + d*((M-D)*(A-B)+j*(x-y))/4

set_option maxHeartbeats 6000000 in
theorem sos (r u d M D A B x y : ℝ)
    (hm : 2*(A+B)*M = A*y+B*x)
    (hd : D^2 = M^2+d*(x*y-A*B)/4-(d*(A+B)/4)^2) :
    Z M D (d*(A+B)/4) * ((Orbit.X r u d M D (x+y))^2 -
      Orbit.W r u d M D (d*(A+B)/4) (x+y+2+A*B)) =
    reY r u d M D (d*(A+B)/4) A B x y ^2 + imY r u d M D (d*(A+B)/4) A B x y ^2 := by
  unfold reY imY Z Orbit.X Orbit.W
  linear_combination
    ((d^2*(A+B)^2*(-4*d-r^2+2*r*u-4*r+3*u^2-4*u)+4*d*(x*y-A*B)*(r+u)^2+
      16*(-D^2*(r+u)*(r-3*u)+4*D*M*(r^2-u^2)-M^2*(3*r-u)*(r+u)+d*(D-M)*(x+y)*(r+u)))/64)*hd +
    (d^2*(4*(A+B)*D*(d+r+u)+(A+B)*M*(-4*d+2*(r+u)^2-4*(r+u))+
      d*(A+B)*(r+u)*(x+y)+(A*y+B*x)*(r+u)^2)/64)*hm

theorem nut_from_field (p d M D A B x y : ℝ) (hp : 1 < p) (hpd : p^2 = d+1)
    (he : 0 < A+B) (hM : 0 < M) (hm : 2*(A+B)*M = A*y+B*x)
    (hd : D^2 = M^2+d*(x*y-A*B)/4-(d*(A+B)/4)^2)
    (hw : ∀ r u : ℝ, 1 < r → u^2 = d+1 → 0 < Orbit.W r u d M D (d*(A+B)/4) (x+y+2+A*B)) :
    4*|D| ≤ 4*M+d*(x+y) := by
  have hd0 : 0 < d := by nlinarith
  have hz : 0 < Z M D (d*(A+B)/4) := by unfold Z; positivity
  have h (u : ℝ) (hu : u^2 = d+1) : 0 ≤ 2*M+2*D*u+d*(x+y)/2 := by
    refine Orbit.nut_sign _ _ _ _ _ hu hM ?_
    intro r hr
    have hh := sos r u d M D A B x y hm hd
    have hh' : 0 ≤ Z M D (d*(A+B)/4) * ((Orbit.X r u d M D (x+y))^2 -
        Orbit.W r u d M D (d*(A+B)/4) (x+y+2+A*B)) := by rw [hh]; positivity
    exact (hw r u hr hu).trans_le (sub_nonneg.mp (nonneg_of_mul_nonneg_right hh' hz))
  exact Orbit.nut_pair p _ _ _ _ hp.le (h (-p) (by nlinarith)) (h p hpd)

theorem cot_pair (a b : ℝ) (ha : sin a ≠ 0) (hb : sin b ≠ 0) :
    (cos a/sin a+cos b/sin b)*(sin a*sin b) = sin (a+b) ∧
    (cos a/sin a*(cos b/sin b)-1)*(sin a*sin b) = cos (a+b) := by
  rw [sin_add, cos_add]; constructor <;> field_simp; ring

theorem twist (r u d M D j E : ℝ) :
    Orbit.W r u d M D j E*(r+1)-4*j^2*(1+d-u^2)*(r-1) =
    (r^2-u^2+d)*((r+1)*(r^2-u^2+d+4*M*r+4*D*u+d*(E-2))+8*j^2) := by
  unfold Orbit.W; ring

/-- Linking the cleared polynomial checks to a real square root. -/
theorem signed_map (E F M0 D0 C d : ℝ) (hf : 0 < F)
    (hd : 4*(D0^2-M0^2) = d*C-d^2*E^2*F/4) :
    (D0/F)^2 = (M0/F)^2+d*(C/F^2)/4-(d*E/(4*√F))^2 := by
  rw [div_pow (d*E),mul_pow 4,sq_sqrt hf.le]
  field_simp
  linarith

theorem grs_angles (m x y z : ℝ) :
    (m+x+y+z)+(m+x-y-z)+(m-x+y-z)+(m-x-y+z) = 4*m ∧
    (m+x+y+z)*(m+x-y-z)*(m-x+y-z)*(m-x-y+z) =
    (m^2-x^2-y^2+z^2)^2-4*(m*z-x*y)^2 := by constructor <;> ring

theorem grs_e3 (m x y z : ℝ) :
    (m+x+y+z)*(m+x-y-z)*(m-x+y-z)+(m+x+y+z)*(m+x-y-z)*(m-x-y+z)+
    (m+x+y+z)*(m-x+y-z)*(m-x-y+z)+(m+x-y-z)*(m-x+y-z)*(m-x-y+z) =
    4*m*(m^2-x^2-y^2-z^2)+8*x*y*z := by ring

theorem repeated_angles (a e : ℝ) :
    3*a+(e-3*a) = e ∧ 3*a^2+3*a*(e-3*a) = 3*a*(e-2*a) ∧
    a^3+3*a^2*(e-3*a) = 3*a^2*e-8*a^3 := by
  exact ⟨by ring, by ring, by ring⟩

end
end Bridge

namespace Bridge
theorem field_to_ceiling (a b c d p M D A B x y : ℝ)
    (hab : b ≤ a) (hbc : c ≤ b) (hcd : d ≤ c) (hd : 0 < d) (ha : a < π)
    (hp : 2 ≤ p) (hM : 0 < M) (he : 0 < A+B)
    (hA : A*(sin a*sin d) = sin (a+d)) (hx : x*(sin a*sin d) = cos (a+d))
    (hB : B*(sin b*sin c) = sin (b+c)) (hy : y*(sin b*sin c) = cos (b+c))
    (hm : 2*(A+B)*M = A*y+B*x)
    (hD : D^2 = M^2+(p^2-1)*(x*y-A*B)/4-((p^2-1)*(A+B)/4)^2)
    (hw : ∀ r u : ℝ, 1 < r → u^2 = (p^2-1)+1 →
      0 < Orbit.W r u (p^2-1) M D ((p^2-1)*(A+B)/4) (x+y+2+A*B)) :
    (p*(p^2-1)*(A+B)/4)/M^2 ≤ p/(p+√(p^2-1)) ∧ p/(p+√(p^2-1)) ≤ 4-2*√3 := by
  let T := sin a*sin d*(sin b*sin c)
  have ht : 0 < T := by
    have := sin_pos_of_pos_of_lt_pi (by linarith : 0 < a) ha
    have := sin_pos_of_pos_of_lt_pi hd (by linarith)
    have := sin_pos_of_pos_of_lt_pi (by linarith : 0 < b) (by linarith)
    have := sin_pos_of_pos_of_lt_pi (by linarith : 0 < c) (by linarith)
    unfold T; positivity
  have hn := nut_from_field p (p^2-1) _ _ _ _ _ _ (by linarith) (by ring) he hM hm hD hw
  have hm' : 2*(T*(A+B))*M = sin (a+d+b+c) := by
    rw [add_assoc (a+d) b c, sin_add, ← hA, ← hB, ← hx, ← hy]
    unfold T
    linear_combination (sin a*sin d*(sin b*sin c))*hm
  have hD' : D^2 = M^2+(p^2-1)*cos (a+d+b+c)/(4*T)-((p^2-1)*(T*(A+B))/(4*T))^2 := by
    have hC : cos (a+d+b+c) = T*(x*y-A*B) := by
      rw [add_assoc (a+d) b c,cos_add, ← hA, ← hB, ← hx, ← hy]
      unfold T; ring
    rw [hC,hD]; field_simp
  have hw' : T*(A+B) = sin (a+d)*(sin b*sin c)+sin (b+c)*(sin a*sin d) := by
    rw [← hA, ← hB]; unfold T; ring
  have hP : T*(x+y) = cos (a+d)*(sin b*sin c)+cos (b+c)*(sin a*sin d) := by
    rw [← hx, ← hy]; unfold T; ring
  have h := Orbit.classified a b c d p _ T _ M D hab hbc hcd hd ha hp
    (mul_pos ht he) ht hM rfl hw' hP hm' hD' hn
  rw [show p*(p^2-1)*(T*(A+B))/(4*T) = p*(p^2-1)*(A+B)/4 by field_simp] at h
  exact h
end Bridge
