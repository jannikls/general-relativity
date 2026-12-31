import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/- Algebraic interface only. Analytic inequalities and geometry are proved on paper. -/
namespace Packet
variable {R : Type*} [Field R] [LinearOrder R] [IsStrictOrderedRing R]

def ratio (M A J : R) := 4*A*(M^2-A)/J^2

theorem trace_split (u t : R) : u + (t-u/2) + (-t-u/2) = 0 := by ring
theorem norm_split (u t b : R) :
    u^2+(t-u/2)^2+(-t-u/2)^2+2*b^2 = 3*u^2/2 + 2*(t^2+b^2) := by ring
theorem radial_cancel (a da u du : R) :
    da*u+a*du-a*du-u*da = 0 := by ring
theorem angular_product (a da u du : R) :
    (a*du+da*u)/2 + u*da = a*du/2+3*u*da/2 := by ring
theorem polar_inverse (l w : R) (h : 2 < l) :
    (1-l/2)*(-2*w/(l-2))=w := by
  have hn : l-2 ≠ 0 := by linarith
  field_simp
  <;> ring
theorem rotation_match (b h d : R) (hd : d ≠ 0) : h+((b-h)/d)*d=b := by
  field_simp
  <;> ring
theorem spin_tail (b : R) : (3*b/2)*(2/3)=b := by ring
theorem flux_half (b : R) : 3*b/2=3*(b/2) := by ring
theorem separated_source (x y z : R) :
    (1+x)^2*y-y+x*z=2*x*y+x^2*y+x*z := by ring
theorem inverse_lapse (h : R) (hh : 1+h ≠ 0) :
    1/(1+h)^2-1+2*h=h^2*(3+2*h)/(1+h)^2 := by
  field_simp
  <;> ring
theorem cubic_lapse (h : R) (hh : 1+h ≠ 0) :
    1-1/(1+h)^3=h*(3+3*h+h^2)/(1+h)^3 := by
  field_simp
  <;> ring
theorem area_difference (x : R) :
    (1+x)^4-1=x*(4+x*(6+x*(4+x))) := by ring
theorem mass_difference (k e m a : R) :
    (2*k+e*m)^2-(4*k^2+e*a)=e*(4*k*m+e*m^2-a) := by ring
theorem scale (s M A J : R) (hs : 0 < s) (hj : 0 < J) :
    ratio (s*M) (s^2*A) (s^2*J) = ratio M A J := by
  unfold ratio
  field_simp
theorem orientation (M A J : R) : ratio M A (-J) = ratio M A J := by
  simp [ratio]
theorem deficit_equiv (M A J c : R) (ha : 0 < A) (hj : 0 < J) :
    ratio M A J < c ↔ M^2 < A+c*J^2/(4*A) := by
  unfold ratio
  rw [div_lt_iff₀ (by positivity), ← sub_lt_iff_lt_add', lt_div_iff₀ (by positivity)]
  constructor <;> intro H <;> linarith
theorem kerr_floor (A J : R) (ha : 0 < A) :
    J ≤ A+J^2/(4*A) := by
  rw [← sub_le_iff_le_add', le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (2*A-J)]
theorem positive_ratio (M A J : R) (ha : 0 < A) (hj : 0 < J) (h : A < M^2) :
    0 < ratio M A J := by
  unfold ratio
  exact div_pos (mul_pos (by positivity) (sub_pos.mpr h)) (by positivity)
theorem area_branch (A J : R) (a : 99/100 < A) (j : J < 7/10) : J < 2*A := by linarith
theorem subextremal (M J : R) (m : 99/100 < M) (j : J < 7/10) : J < M^2 := by
  nlinarith
theorem shell_positive (d v u : R) (hd : 1/4 < d) (hv : 1/2 < v) (hu : u < 1/8) :
    u < 4*d*v^3 := by
  have h : (1/2:R)^3 < v^3 := pow_lt_pow_left₀ hv (by norm_num) (by decide)
  nlinarith [mul_pos (sub_pos.mpr hd) (show 0 < v^3 by linarith)]
theorem flux_lower (j : R) (h : 2/15 < j) : 1/60 < j^2 := by nlinarith
theorem mass_upper (M : R) (h : M ≤ 1+1/100000000) (p : 0 < M) :
    M^2 < 1+3/100000000 := by nlinarith
theorem deficit_upper (M A : R) (hm : M^2 < 1+3/100000000)
    (ha : 1-1/100000000 < A) : M^2-A < 4/100000000 := by linarith
theorem bound_numerator (M A : R) (ha : 0 < A) (hu : A < 101/100)
    (h : M^2-A < 4/100000000) : 4*A*(M^2-A) < 1/6000000 := by
  nlinarith [mul_lt_mul_of_pos_left h ha]
theorem bound_ratio (M A J : R) (hd : 4*A*(M^2-A) < 1/6000000)
    (hj : 1/60 < J^2) : ratio M A J < 1/100000 := by
  unfold ratio
  rw [div_lt_iff₀ (by linarith : 0 < J^2)]
  linarith
theorem certificate (M A J : R) (hp : 0 < M) (hm : M ≤ 1+1/100000000)
    (hl : 1-1/100000000 < A) (hu : A < 101/100) (hj : 2/15 < J) :
    M^2 < A+1/100000*J^2/(4*A) := by
  have ha : 0 < A := by linarith
  apply (deficit_equiv M A J _ ha (by linarith)).mp
  exact bound_ratio M A J (bound_numerator M A ha hu
    (deficit_upper M A (mass_upper M hm hp) hl)) (flux_lower J hj)
theorem no_constant (q : R → R) (B d : R) (hb : 0 < B) (hd : 0 < d)
    (bound : ∀ t, 0 < t → t ≤ d → q t ≤ B*t) (c : R) (hc : 0 < c) :
    ∃ t, 0 < t ∧ t ≤ d ∧ q t < c := by
  let t := min d (c/(2*B))
  have ht : 0 < t := lt_min hd (by positivity)
  have he : t ≤ d := min_le_left _ _
  have hu : t ≤ c/(2*B) := min_le_right _ _
  rw [le_div_iff₀ (by positivity)] at hu
  exact ⟨t,ht,he,by linarith [bound t ht he]⟩
theorem altitude (a b : R) (ha : 0 < a) (hb : b < a/2) : 0 < a-2*b := by linarith
theorem second_variation (e m a j : R) (hj : 0 < j) :
    ratio (1+e*m) (1+e^2*a) j =
    8*m/j^2*e + 4*e^2*(m^2-a+2*a*e*m+e^2*a*(m^2-a))/j^2 := by
  unfold ratio
  field_simp
  <;> ring
end Packet
#print axioms Packet.certificate
#print axioms Packet.no_constant
