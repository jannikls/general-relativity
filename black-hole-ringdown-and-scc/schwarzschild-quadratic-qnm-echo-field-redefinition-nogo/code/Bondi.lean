import Mathlib
namespace Extraction

theorem eliminate (K G DRK DRG j E DRE h r : ℝ) (hr : 2 < r)
    (he : E = j - r^2/2 * DRG) :
    let f := (r-2)/r
    let Λ := 18+6/r
    K+10*G-2*E/r+2/Λ*(h-2*DRE+2/r^2*E-r*(DRK+10*DRG-2*DRE/r+2*f*E/r^2)) =
    K+10*G+2/Λ*(h-r*DRK-20*j/r) := by
  dsimp
  subst E
  have hp : 0 < r := by linarith
  field_simp
  ring

theorem massOffset (C d I : ℝ) :
    let m := 45*C-I/4
    let j := -(18/4)*C
    C+(2*m+d/2+20*j)/90 = C+(d-I)/180 := by
  dsimp
  ring

theorem strain (a b : ℝ) :
    (-2*a^2*b-72*a^2-2*a*b^2-141*a*b+315*a-72*b^2+315*b)/3240 -
    ((a+b)-a*b/(a+b))/180 =
    11/120*(a+b)+a*b/1080-(a+b)^2/45-a*b*(a+b)/1620+(a*b/(a+b))/180 := by
  ring
#print axioms eliminate
#print axioms massOffset
#print axioms strain
end Extraction
