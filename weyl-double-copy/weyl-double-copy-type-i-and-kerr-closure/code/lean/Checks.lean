import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
set_option linter.unusedSectionVars false
namespace WDC
variable {F : Type*} [Field F] [CharZero F]
-- Exterior products and the two invariant differentials
def w (a b c d : F) := a*d-b*c
theorem alt (a b : F) : w a b a b = 0 := by unfold w; ring
theorem swap (a b c d : F) : w a b c d = -w c d a b := by unfold w; ring
theorem shift (a b c d t : F) : w a b (c+t*a) (d+t*b) = w a b c d := by unfold w; ring
theorem doubleScale (a b c d s t : F) : w (s*a) (s*b) (t*c) (t*d) = s*t*w a b c d := by unfold w; ring
theorem cross (a b c d s t : F) : w a b (s*c) (s*d) + w c d (t*a) (t*b) = (s-t)*w a b c d := by unfold w; ring
theorem collinear (a b x y : F) (ha : a ≠ 0) (h : w a b x y = 0) : y = x/a*b := by
  unfold w at h
  field_simp
  linear_combination h
theorem sameRatio (s t d : F) (hd : d ≠ 0) (h : (s-t)*d = 0) : s=t :=
  sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_right hd)
theorem plucker (a b c d x y z u : F) :
 w a b c d * w x y z u - w a b x y * w c d z u + w a b z u * w c d x y = 0 := by unfold w; ring
theorem pencil (a b c d x y z u : F) :
 w (a+x) (b+y) (c+z) (d+u) = w a b c d + w a b z u + w x y c d + w x y z u := by unfold w; ring
theorem delta (m : F) : 4*m-(m+1)^2 = -(m-1)^2 := by ring
theorem discr (m : F) : (m+1)^2-4*m=(m-1)^2 := by ring
theorem bianchi0 (r i : F) : (r+5*i+i)/2 = r/2+3*i := by ring
theorem middle (m r x i : F) : 12*(x+(m+1)*(r+6*i)/12)-(m+1)*(r+5*i+i)=12*x := by ring
theorem mix (m : F) : -12*(m^2+26*m+1)+60*(m^2+1)-168*m=48*(m^2-10*m+1) := by ring
theorem mixCubic (m : F) : (m+1)*(m^2+14*m+1)=m^3+15*m^2+15*m+1 := by ring
theorem curvature (m : F) : m^4-4*m^3+6*m^2-4*m+1=(m-1)^4 := by ring
theorem scaleNonzero (m c : F) (hm : m ≠ 1) (hc : c ≠ 0) : 18*c*(m-1)^4 ≠ 0 :=
  mul_ne_zero (mul_ne_zero (by norm_num) hc) (pow_ne_zero 4 (sub_ne_zero.mpr hm))
theorem detRequired (c d x : F) (hc : c ≠ 0) (h : d*x=c) : d ≠ 0 := by
  intro he
  rw [he,zero_mul] at h
  exact hc h.symm
theorem degenerateM (m : F) (hm : m = -1) : (m+1)*(m^2+14*m+1) = 0 := by rw [hm]; ring
theorem zeroR (t : F) (ht : t ≠ 0) : 4320*t^3 ≠ 0 := mul_ne_zero (by norm_num) (pow_ne_zero 3 ht)
theorem constantM (m : F) : m^3+3*m^2+3*m+1 = (m+1)^3 := by ring
theorem constantExclusion (m : F) (h : m+1 ≠ 0) : (m+1)^3 ≠ 0 := pow_ne_zero 3 h
theorem kRatio (m k : F) (h : (m-1)*k=m+1) : (m-1)^2*(k^2-1)=4*m := by
  linear_combination ((m-1)*k+(m+1))*h
theorem kRate (k q : F) : -(k^2-1)*(q-k)=(k-1)*(k+1)*(k-q) := by ring
theorem qRateOnDiagonal (k : F) : 27*k^3-63*k^2*k+42*k*k^2-27*k-10*k^3+27*k = -4*k^3 := by ring
theorem qRateOnAxis (k : F) : 27*k^3-27*k=27*k*(k-1)*(k+1) := by ring
-- Charged metric in the adapted frame
theorem leroyCross (x y : F) : 1-x-y+x*y=(1-x)*(1-y) := by ring
theorem leroyPoly (x : F) : 1-4*x+3*x^2=(1-x)*(1-3*x) := by ring
theorem leroyPND (x : F) : 1-4*x+3*x^2+2*(1-x)*(-2+3*x)+3*(1-x)^2=0 := by ring
theorem leroyOther (x : F) : 3*(1-4*x+3*x^2)+2*(1-3*x)*(-2+3*x)+(1-3*x)^2=0 := by ring
theorem leroyGap (x : F) : 3*(1-x)-(1-3*x)=2 := by ring
theorem leroyTest (x Q : F) : 3*(2*Q)*((1-4*x+3*x^2)*Q)-2*((-2+3*x)*Q)^2 = -2*Q^2 := by ring
theorem leroyII (Q : F) (h : Q ≠ 0) : -2*Q^2 ≠ 0 := mul_ne_zero (by norm_num) (pow_ne_zero 2 h)
theorem leroyLimit (f Q : F) (h : Q = 0) : Q*f = 0 := by rw [h,zero_mul]
theorem leroyRadial (r x y : F) : (r+x)*(r+y)=r^2+r*(x+y)+x*y := by ring
theorem leroyFlat (z w a b dr dz dw du L M : F) :
 (z*dr+b*dz)*(w*dr+a*dw)-dr*(du+z*w*dr+(w*b+L)*dz+(z*a+M)*dw)
 = a*b*dz*dw-dr*(du+L*dz+M*dw) := by ring
-- Kerr
theorem cramerU (u v w z A B : F) : u*(z*A-w*B)-w*(v*A-u*B)=(u*z-v*w)*A := by ring
theorem cramerV (u v w z A B : F) : v*(z*A-w*B)-z*(v*A-u*B)=(u*z-v*w)*B := by ring
theorem kerrDelta (u v w z : F) : z*u-w*v=u*z-v*w := by ring
theorem kerrFrame (v w : F) : (1+v*w)-v*w=1 := by ring
theorem kerrJ (v w t : F) : ((2*v*w+1)*t^2)^2-4*(v*t^2)*(w*(1+v*w)*t^2)=t^4 := by ring
theorem kerrMinor (h : F) (hh : h ≠ 0) (hk : h+1 ≠ 0) : h^3*(h+1)^3 ≠ 0 := mul_ne_zero (pow_ne_zero 3 hh) (pow_ne_zero 3 hk)
theorem kerrMinus (x : F) (h : x-6=0) (g : x+6=0) : False := by
  have he : (12:F)=0 := by linear_combination g-h
  norm_num at he
theorem kerrFixed (h : F) (hh : h ≠ 0) (he : h*(3-h)=0) : h=3 := (sub_eq_zero.mp ((mul_eq_zero.mp he).resolve_left hh)).symm
theorem kerrD (h k n d x l m j : F) :
 (4*h*x+12*l*n=3*(h+1)*d) →
 (4*h*(j-x)+12*(k*m-l*n)-3*(k-n)*(h+1)=0) →
 4*h*j+12*k*m=3*(h+1)*(d+k-n) := by
  intro p q
  linear_combination p+q
theorem kerrOne (r t x : F) : -(2*r+2*t-x)^2+16*r*t= -x^2+4*x*r+4*x*t-4*r^2+8*r*t-4*t^2 := by ring
theorem kerrLeading (x a p q r t d : F) :
 72*x^2*a^2*p*q*(r-t)*(-d)= -72*x^2*a^2*p*q*(r-t)*d := by ring
theorem kerrRoot (r : F) : (r-1)*(r^2+r+1)=r^3-1 := by ring
theorem kerrRatio (h x : F) : h*(3-h)*x=h*3*x-h^2*x := by ring
end WDC
