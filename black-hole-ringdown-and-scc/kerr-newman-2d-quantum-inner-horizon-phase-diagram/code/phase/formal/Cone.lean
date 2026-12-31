import Mathlib
/-! Mathematical core of the KN corner audit. Flux and ODE hypotheses are external. -/
namespace Corner
noncomputable section
set_option maxHeartbeats 1500000
def P (t : ℝ) : ℝ :=
  -59/5544 - 223/3240*t - 1457/11340*t^2 + t^3/135 + 671/3780*t^4 + 52/567*t^5
def F (a : ℝ) := P (a^2)
def R (a : ℝ) := a / Real.sqrt (1 + a^2)
def L : ℝ := 949307323846330703924781850517935048150581935938619940 / 10^54
def U : ℝ := 949307323846330703924781850517935048150581935938619941 / 10^54
def B : ℝ := 688485361807300299948636553665576206591127570124 / 10^48
def T : ℝ := 688485361807300299948636553665576206591127570125 / 10^48

theorem origin : F 0 < 0 := by norm_num [F,P]
theorem unit : 0 < F 1 := by norm_num [F,P]
theorem parity (a : ℝ) : F (-a) = F a := by simp [F]
theorem continuity : Continuous F := by unfold F P; fun_prop
theorem L_pos : 0 < L := by norm_num [L]
theorem L_lt_U : L < U := by norm_num [L,U]
theorem width : U - L = 1 / 10^54 := by norm_num [L,U]
theorem left_sign : F L < 0 := by norm_num [F,P,L]
theorem right_sign : 0 < F U := by norm_num [F,P,U]
def gap (t u : ℝ) : ℝ :=
    59/5544*(t+u) + 223/3240*t*u + t^2*u^2/135 +
    671/3780*t^2*u^2*(u+t) + 52/567*t^2*u^2*(u^2+u*t+t^2)
theorem secant (t u : ℝ) :
    t^2*P u-u^2*P t=(u-t)*gap t u := by unfold P gap; ring
theorem gap_pos {t u : ℝ} (ht : 0 < t) (hu : 0 < u) : 0 < gap t u := by
  unfold gap; positivity
theorem crossing {t u : ℝ} (ht : 0 < t) (h : t < u) (hp : 0 ≤ P t) : 0 < P u := by
  have e := mul_pos (sub_pos.mpr h) (gap_pos ht (ht.trans h))
  rw [← secant] at e
  have k := lt_of_le_of_lt (mul_nonneg (sq_nonneg u) hp) (sub_pos.mp e)
  exact pos_of_mul_pos_right k (sq_nonneg t)
theorem after {x y : ℝ} (hx : 0 < x) (h : x < y) (hf : 0 ≤ F x) : 0 < F y :=
  crossing (sq_pos_of_pos hx) (pow_lt_pow_left₀ h hx.le (by decide : (2:ℕ) ≠ 0)) hf
theorem before {x y : ℝ} (hx : 0 ≤ x) (h : x < y) (hf : F y ≤ 0) : F x < 0 := by
  rcases hx.eq_or_lt with he|he
  · rw [← he]; exact origin
  exact lt_of_not_ge (fun bad => (not_lt.mpr hf) (after he h bad))
theorem existence : ∃ a : ℝ, a ∈ Set.Icc L U ∧ F a = 0 :=
  intermediate_value_Icc L_lt_U.le continuity.continuousOn ⟨left_sign.le,right_sign.le⟩
theorem sole {x y : ℝ} (hx : 0 < x) (hy : 0 < y)
    (fx : F x = 0) (fy : F y = 0) : x = y := by
  rcases lt_trichotomy x y with h|h|h
  · exact False.elim ((after hx h fx.ge).ne' fy)
  · exact h
  · exact False.elim ((after hy h fy.ge).ne' fx)
theorem unique : ∃! x : ℝ, 0 < x ∧ F x = 0 := by
  obtain ⟨a,ha,fa⟩ := existence
  have pa := L_pos.trans_le ha.1
  exact ⟨a,⟨pa,fa⟩,fun _ hy => sole hy.1 pa hy.2 fa⟩
theorem isolation {x : ℝ} (hx : 0 < x) (fx : F x = 0) : L < x ∧ x < U := by
  constructor
  · rcases lt_trichotomy x L with h|h|h
    · exact False.elim (not_lt.mpr left_sign.le (after hx h fx.ge))
    · exact False.elim (left_sign.ne (h ▸ fx))
    · exact h
  · rcases lt_trichotomy x U with h|h|h
    · exact h
    · exact False.elim (right_sign.ne' (h ▸ fx))
    · exact False.elim ((after (L_pos.trans L_lt_U) h right_sign.le).ne' fx)
theorem signs {x : ℝ} (hx : 0 < x) (fx : F x = 0) :
    (∀ y : ℝ, 0 ≤ y → y < x → F y < 0) ∧ (∀ y : ℝ, x < y → 0 < F y) :=
  ⟨fun _ h k => before h k fx.le, fun _ k => after hx k fx.ge⟩
theorem complete_real_roots {x y : ℝ} (hx : 0 < x) (fx : F x = 0) :
    F y = 0 ↔ y = x ∨ y = -x := by
  constructor
  · intro h
    rcases lt_trichotomy 0 y with t|t|t
    · exact Or.inl (sole t hx h fx)
    · rw [← t] at h; exact False.elim (origin.ne h)
    · have k := sole (neg_pos.mpr t) hx ((parity y).trans h) fx
      right; linarith
  · rintro (rfl|rfl)
    · exact fx
    · rw [parity,fx]
theorem ratio_sq (x : ℝ) : R x ^ 2 = x^2 / (1+x^2) := by
  rw [R,div_pow,Real.sq_sqrt (by positivity)]
theorem ratio_pos {x : ℝ} (h : 0 < x) : 0 < R x := by unfold R; positivity
theorem ratio_subunit (x : ℝ) : R x ^ 2 < 1 := by
  rw [ratio_sq,div_lt_iff₀ (by positivity)]; linarith
theorem ratio_mono {x y : ℝ} (hx : 0 < x) (h : x < y) : R x < R y := by
  apply lt_of_pow_lt_pow_left₀ 2 (ratio_pos (hx.trans h)).le
  rw [ratio_sq,ratio_sq,div_lt_div_iff₀ (by positivity) (by positivity)]
  have k : x^2 < y^2 := by nlinarith
  nlinarith
theorem ratio_low : B < R L := by
  apply lt_of_pow_lt_pow_left₀ 2 (ratio_pos L_pos).le
  rw [ratio_sq]; norm_num [B,L]
theorem ratio_high : R U < T := by
  apply lt_of_pow_lt_pow_left₀ 2 (by norm_num [T])
  rw [ratio_sq]; norm_num [T,U]
theorem ratio_box {x : ℝ} (hx : 0 < x) (fx : F x = 0) : B < R x ∧ R x < T :=
  ⟨ratio_low.trans (ratio_mono L_pos (isolation hx fx).1),
   (ratio_mono hx (isolation hx fx).2).trans ratio_high⟩
theorem cone_coordinates {a d q x : ℝ} (hd : d^2 = 1-q^2-a^2) (ha : a = x*d) :
    a^2 = (R x)^2 * (1-q^2) := by
  rw [ratio_sq]
  have k : 1-q^2 = (1+x^2)*d^2 := by rw [ha] at hd; nlinarith
  rw [k,ha]; field_simp
theorem fixed_sign : (-223/3240 - 4*(-59/5544) : ℚ) = -6551/249480 ∧
    (-6551/249480 : ℚ) < 0 := by norm_num
theorem displacement {s c q q₀ a : ℝ} (hs : s ≠ 0)
    (h : s*(q-q₀)+c*a^2=0) : q=q₀-(c/s)*a^2 := by field_simp; linarith
theorem superradiance {p q w D J A n : ℝ} (hp : p < 0) (hq : q < 0) (hw : 0 < w)
    (hD : 0 ≤ D) (hJ : 0 < J) (hA : 0 < A) (hn : 0 < n) :
    0 < (p*q/w)/J*((p/q)*D+n*A) :=
  mul_pos (div_pos (div_pos (mul_pos_of_neg_of_neg hp hq) hw) hJ)
    (add_pos_of_nonneg_of_pos (mul_nonneg (div_pos_of_neg_of_neg hp hq).le hD) (mul_pos hn hA))

end
end Corner

namespace Corner
noncomputable section
set_option maxHeartbeats 1500000
/- Algebra of the matched solution. Derivative slots below use the displayed
   formal derivatives in NEAR_EXTREMAL_CONE_THEOREM.md. -/
theorem cos_coupling (m : ℝ) :
    (4-m^2)*(4-1)/((4*4-1)*4) = (4-m^2)/20 := by ring
theorem angular_commutator (b : ℝ) : b*2-0*b=2*b := by ring
theorem throat_projection (b s : ℝ) :
    8*b-8*s=0 ∧ -2*b+2*s=0 ↔ b=s := by
  constructor
  · intro h; linarith [h.1]
  · intro h; constructor <;> linarith
theorem throat_inverse (a k c : ℝ) (h : 2*a+2*k=c) (j : a-2*k=c) :
    a=2*c/3 ∧ k= -c/6 := by constructor <;> linarith
theorem horizon_norm (c : ℝ) : (2*c/3)^2/4+(-c/6)^2=5/36*c^2 := by ring
theorem quad_dual (u v : ℝ) : (2*u-6*v-(-2*v))/2=u-2*v := by ring
theorem outer_injective (u v : ℝ) (h : 2*u-6*v=0) (k : -2*v=0) : u=0 ∧ v=0 := by
  constructor <;> linarith
theorem far_square (a k : ℝ) :
    2*(2*a+6*k)+6*(-2*k)=4*a ∧ -2*(-2*k)=4*k := by constructor <;> ring
theorem far_reduction (r t y dy ddy : ℝ) :
    r^2*(12*r^2*y+8*r^3*dy+r^4*ddy)-(2*r+t*r^2)*(4*r^3*y+r^4*dy)+
      (3*t*r-4)*(r^4*y)=r^5*(r*ddy+(6-t*r)*dy-t*y) := by ring
theorem kummer_weight : (5*(1-4/2+6/3-4/4+1/5) : ℚ) = 1 := by norm_num
theorem dip_radial (r : ℝ) (hr : r ≠ 0) :
    4*(r-1)^3/r-(r-1)^4/r^2 = 3/r*((r-1)^4/r)+2/r*(2*(r-1)^3/r) := by field_simp; ring
theorem dip_transport (r : ℝ) (hr : r ≠ 0) :
    (r-1)^2*(6*(r-1)^2/r-2*(r-1)^3/r^2) =
    (2*(r-1)-3*(r-1)^2/r)*(2*(r-1)^3/r)+(6-4/r)*((r-1)^4/r) := by field_simp; ring
theorem forced_A (r : ℝ) (hr : r ≠ 0) :
    2*(2*(r-1)^2/r^2)+(6-8/r)*(2*(r-1)^2/r)-6/r*(2*(r-1)^3/r)=0 := by field_simp; ring
theorem forced_K (r : ℝ) (hr : r ≠ 0) :
    4*(r-1)^3/r^2-2*(r-1)^4/r^3 =
    3/r*((r-1)^4/r^2)-2*(2*(r-1)^2/r)+2/r*(2*(r-1)^2/r^2)+
    3/r^2*((r-1)^4/r)+6/r^2*(2*(r-1)^3/r) := by field_simp; ring
theorem forced_B (r : ℝ) (hr : r ≠ 0) :
    (r-1)^2*(4*(r-1)/r^2-4*(r-1)^2/r^3) =
    (2*(r-1)-3*(r-1)^2/r)*(2*(r-1)^2/r^2)+(6-4/r)*((r-1)^4/r^2)-
    3*(r-1)^2/r^2*(2*(r-1)^3/r) := by field_simp; ring
theorem forced_S (r : ℝ) (hr : r ≠ 0) :
    (r-1)^2*(4*(r-1)/r-2*(r-1)^2/r^2) =
    (2*(r-1)-3*(r-1)^2/r)*(2*(r-1)^2/r)-2*((r-1)^4/r^2)+6/r*((r-1)^4/r) := by field_simp; ring
theorem throat_quad (z t : ℝ) :
    (z^2-1)*2-2*t*(2*z-2*t)-2*(z^2-2*t*z+2*t^2-1)=0 := by ring
theorem quad_constant (z t : ℝ) :
    (z^2-1)*(2*z-2*t)-2*(z+t)*(z^2-2*t*z+2*t^2-1)=4*t*(1-t^2) := by ring
theorem throat_dip (z t : ℝ) :
    (z^2-1)*(6*z-3*t)-2*t*(3*z^2-3*t*z+t^2-1)-
    6*(z^3-3*t*z^2/2+(t^2-1)*z-t^3/3+5*t/6)=0 := by ring
theorem dip_exit (t : ℝ) :
    -2*(1+t)*(1-3*t/2+(t^2-1)-t^3/3+5*t/6)=2/3*t*(1-t^2)*(2-t) := by ring
theorem dip_reflection (x : ℝ) :
    (2/3*x*(1+x^2))^2*(2^2+x^2)=4/9*x^2*(1+x^2)^2*(4+x^2) := by ring
theorem quad_factor : (16*(5/36)*5/25 : ℚ) = 4/9 := by norm_num
theorem mixing_factor (m : ℝ) : 16*(5/36)*2^2*((4-m^2)/20)=4/9*(4-m^2) := by ring
theorem mixing_channels (m : ℝ) (h : m^2 ≤ 1) : 0 < 4/9*(4-m^2) := by linarith
theorem no_dipole (m : ℝ) (h : m^2=4) : 4/9*(4-m^2)=0 := by rw [h]; norm_num
theorem transmission (s x a m : ℝ) :
    4/9*s^3*x*(1+x^2)*(4+x^2)+4/9*s^5*x*(1+x^2)+
    4/9*s^3*x*(1+x^2)*a^2*(4-m^2) =
    4/9*s^3*x*(1+x^2)*(4+x^2+s^2+a^2*(4-m^2)) := by ring
theorem paired_cubic (x h : ℝ) : (x+h)^3+(x-h)^3=2*x^3+6*x*h^2 := by ring
theorem paired_quintic (x h : ℝ) : (x+h)^5+(x-h)^5=2*x^5+20*x^3*h^2+10*x*h^4 := by ring
theorem beta32 : (1/3-3/4+3/5-1/6 : ℚ)=1/60 := by norm_num
theorem beta34 : (1/5-3/6+3/7-1/8 : ℚ)=1/280 := by norm_num
theorem beta36 : (1/7-3/8+3/9-1/10 : ℚ)=1/840 := by norm_num
theorem beta52 : (1/3-5/4+10/5-10/6+5/7-1/8 : ℚ)=1/168 := by norm_num
theorem beta54 : (1/5-5/6+10/7-10/8+5/9-1/10 : ℚ)=1/1260 := by norm_num
theorem constant_term : ((-3*(4/504+5/480+1/264)-5*(1/480+1/264))/9 : ℚ)= -59/5544 := by norm_num
theorem quadratic_term : ((-6*(4/240+5/504+1/480)-100*(1/504+1/480)-10*(1/504+1/480))/9 : ℚ)= -223/3240 := by norm_num
theorem quartic_term : ((-170*(1/240+1/504)-18*(1/240+1/504))/9 : ℚ)= -1457/11340 := by norm_num
theorem sextic_term : (4/60/9 : ℚ)=1/135 := by norm_num
theorem octic_term : ((5/280+257/168+3/60)/9 : ℚ)=671/3780 := by norm_num
theorem decic_term : ((1/840+1025/1260+3/280)/9 : ℚ)=52/567 := by norm_num
theorem assembled (u : ℝ) :
    (-491/66528-289/15120*u+u^3/135+u^4/504+u^5/7560)+
    (-31/9504-205/4536*u-527/4536*u^2+257/1512*u^4+205/2268*u^5)+
    (-41/9072*u-31/2520*u^2+u^4/180+u^5/840)=P u := by unfold P; ring
end
end Corner
