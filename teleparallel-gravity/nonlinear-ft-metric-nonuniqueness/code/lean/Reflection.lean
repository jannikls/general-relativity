import Inverse

noncomputable section
namespace Reflection
set_option autoImplicit false
set_option maxHeartbeats 1400000
open Exterior Front Joined Set Filter Topology ReturnPath Turn MeasureTheory
open scoped ContDiff

def z (v : ℝ) := 1-v^2
def x (v : ℝ) := z v ^ 2
def u (v : ℝ) := (1+z v)*(1+x v+x v^2)
def t (a v : ℝ) := 1-a*g (x v)
def n (a v : ℝ) := Real.sqrt (t a v)
def s (v : ℝ) := Real.sqrt (1-z v ^ 6)
def h (a v : ℝ) := z v ^ 7 / n a v ^ 3
def tail (a v : ℝ) := ∫ w in (0:ℝ)..v, weight a w
def pole (a v : ℝ) := h a v / s v
def rate (a v : ℝ) := v*z v ^ 12 / (s v * n a v)^3
def prim (l : Leaf) (v : ℝ) := integral l.p (Real.sqrt l.R * z v)

theorem basic (v : ℝ) (hv : v ∈ Icc (-1:ℝ) 1) :
    0 ≤ z v ∧ x v ∈ Icc (0:ℝ) 1 ∧ 0 < u v ∧ v^2*u v = 1-z v ^ 6 := by
  have zz : 0 ≤ z v := by unfold z; nlinarith [hv.1,hv.2]
  have z1 : z v ≤ 1 := by unfold z; nlinarith
  refine ⟨zz,⟨sq_nonneg _,by unfold x; nlinarith⟩,by unfold u x; positivity,?_⟩
  unfold u x z
  ring

theorem middle (a v : ℝ) (ha : a ∈ Icc 0 (11/10)) (hv : v ∈ Ioc (0:ℝ) 1) :
    0 < t a v ∧ 0 < n a v ∧ 0 < s v ∧ s v = v*Real.sqrt (u v) := by
  obtain ⟨_,xv,uv,eq⟩ := basic v ⟨by linarith [hv.1],hv.2⟩
  have t0 := (bounds a _ ha xv).1
  have vv := hv.1
  have e : s v = v*Real.sqrt (u v) := by
    rw [s,← eq,Real.sqrt_mul (sq_nonneg _),Real.sqrt_sq vv.le]
  exact ⟨t0,Real.sqrt_pos.mpr t0,by rw [e]; positivity,e⟩

theorem z_diff (v : ℝ) : HasDerivAt z (-2*v) v := by
  convert ((hasDerivAt_id' v).pow 2).const_sub 1 using 1
  · rfl
  ring

theorem pole_deriv (a v : ℝ) (ha : a ∈ Icc 0 (11/10)) (hv : v ∈ Ioc (0:ℝ) 1) :
    HasDerivAt (pole a) (-weight a v - 6*rate a v) v := by
  obtain ⟨tt,nn,ss,sv⟩ := middle a v ha hv
  obtain ⟨_,xv,uv,_⟩ := basic v ⟨by linarith [hv.1],hv.2⟩
  have st : 0 < Real.sqrt (u v) := by positivity
  have nd : n a v ^ 2 = t a v := Real.sq_sqrt tt.le
  have X : HasDerivAt x (-4*z v*v) v := by
    convert (z_diff v).pow 2 using 1
    · rfl
    ring
  have G := (normalized a _ xv.1).2.comp v X
  have T : HasDerivAt (t a) (4*a*gp (x v)*z v*v) v := by
    convert (G.const_mul a).const_sub 1 using 1
    · rfl
    ring
  have N : HasDerivAt (n a) (2*a*gp (x v)*z v*v/n a v) v := by
    convert T.sqrt tt.ne' using 1
    · rfl
    unfold n
    ring
  have S : HasDerivAt s (6*v*z v ^5/s v) v := by
    have q : 0 < 1-z v ^6 := Real.sqrt_pos.mp ss
    convert (((z_diff v).pow 6).const_sub 1).sqrt q.ne' using 1
    · rfl
    unfold s
    simp only [Pi.pow_apply]
    ring
  have W : weight a v =
      4*z v*(z v^5*(7*t a v+3*x v*a*gp (x v))/(2*t a v^2*n a v))/Real.sqrt (u v) := rfl
  have H' : HasDerivAt (h a) (-weight a v*s v) v := by
    convert ((z_diff v).pow 7).div (N.pow 3) (pow_ne_zero 3 nn.ne') using 1
    · rfl
    simp only [Pi.pow_apply]
    rw [W,sv,← nd, x]
    field_simp
    ring
  convert H'.div S ss.ne' using 1
  · rfl
  unfold h rate
  field_simp

theorem positive (l : Leaf) (v : ℝ) (hv : v ∈ Ioc (0:ℝ) 1) :
    ∀ w ∈ Icc 0 (Real.sqrt l.R * z v), 0 < H l.p (w^2) := by
  obtain ⟨_,m,_,_,ha⟩ := numbers l
  have R : 0 < l.R := by linarith [l.radius]
  have zz : z v < 1 := by unfold z; nlinarith [hv.1]
  intro w hw
  have w' : w < Real.sqrt l.R :=
    hw.2.trans_lt (mul_lt_of_lt_one_right (by positivity) zz)
  have k := pow_lt_pow_left₀ w' hw.1 (by decide : (2:ℕ) ≠ 0)
  rw [Real.sq_sqrt R.le] at k
  have j := first_root (a l) (w^2/l.R) ha ⟨by positivity, (div_lt_one R).mpr k⟩
  have e := profile l (w^2/l.R)
  rw [mul_div_cancel₀ _ R.ne'] at e
  rw [e]
  exact mul_pos (by linarith) j.1

theorem norm_H (l : Leaf) (v : ℝ) :
    H l.p (l.R*x v) = 2*M (l.p/1000)*((1-z v^6)*t (a l) v) := by
  rw [profile,(normalized (a l) (x v) (sq_nonneg _)).1]
  simp [t,x,← pow_mul]

theorem prim_deriv (l : Leaf) (v : ℝ) (hv : v ∈ Ioc (0:ℝ) 1) :
    HasDerivAt (prim l) (-4*A l*rate (a l) v) v := by
  obtain ⟨_,m,_,_,ha⟩ := numbers l
  have R : 0 < l.R := by linarith [l.radius]
  have pos := positive l v hv
  have zz := (basic v ⟨by linarith [hv.1],hv.2⟩).1
  let V := Real.sqrt l.R * z v
  have V0 : 0 ≤ V := by unfold V; positivity
  have hd : 0 < H l.p (V^2) := pos V ⟨V0,le_rfl⟩
  have top : Continuous (fun w : ℝ => 2*d l.p*y l.p*w^12) := by fun_prop
  have bot : Continuous (fun w : ℝ => (Real.sqrt (H l.p (w^2)))^3) := by
    unfold H
    fun_prop
  have C : ContinuousOn (integrand l.p) (uIcc 0 V) := by
    rw [uIcc_of_le V0]
    exact top.continuousOn.div bot.continuousOn
      (fun w hw => pow_ne_zero 3 (Real.sqrt_pos.mpr (pos w hw)).ne')
  have D : ContinuousAt (integrand l.p) V := top.continuousAt.div bot.continuousAt
      (pow_ne_zero 3 (Real.sqrt_pos.mpr hd).ne')
  have meas : Measurable (integrand l.p) := by unfold integrand H; fun_prop
  have G := intervalIntegral.integral_hasDerivAt_right C.intervalIntegrable
    meas.stronglyMeasurable.stronglyMeasurableAtFilter D
  convert G.comp v ((z_diff v).const_mul (Real.sqrt l.R)) using 1
  · rfl
  obtain ⟨tt,nn,ss,_⟩ := middle (a l) v ha hv
  have Hm : 0 < 2*M (l.p/1000) := by linarith
  have s0 := Real.sqrt_pos.mp ss
  have e : V^2 = l.R*x v := by unfold V x; rw [mul_pow,Real.sq_sqrt R.le]
  have e' : V^12 = l.R^6*z v ^12 := by
    unfold V
    rw [mul_pow,show (12:ℕ) = 2*6 by decide,pow_mul,Real.sq_sqrt R.le]
  unfold integrand rate A n s
  rw [e,e',norm_H,Real.sqrt_mul Hm.le,Real.sqrt_mul s0.le]
  ring

theorem by_parts (l : Leaf) (v : ℝ) (hv : v ∈ Ioc (0:ℝ) 1) :
    b l + prim l v = E l + 2*A l/3*(pole (a l) v + tail (a l) v) := by
  have ha := (numbers l).2.2.2.2
  have I := weight_integrable _ ha
  have I1 : IntervalIntegrable (weight (a l)) volume v 1 :=
    I.mono_set (by rw [uIcc_of_le hv.2,uIcc_of_le zero_le_one]; exact Icc_subset_Icc hv.1.le le_rfl)
  have I2 : IntervalIntegrable (weight (a l)) volume 0 v :=
    I.mono_set (by rw [uIcc_of_le hv.1.le,uIcc_of_le zero_le_one]; exact Icc_subset_Icc le_rfl hv.2)
  let c := 2*A l/3
  have D (w : ℝ) (hw : w ∈ uIcc v 1) :
      HasDerivAt (fun y => prim l y - c*pole (a l) y) (c*weight (a l) w) w := by
    rw [uIcc_of_le hv.2] at hw
    have e : w ∈ Ioc (0:ℝ) 1 := ⟨hv.1.trans_le hw.1,hw.2⟩
    convert (prim_deriv l w e).sub ((pole_deriv _ _ ha e).const_mul c) using 1
    unfold c
    ring
  have F := intervalIntegral.integral_eq_sub_of_hasDerivAt D (I1.const_mul c)
  rw [intervalIntegral.integral_const_mul,show prim l 1 = 0 by simp [prim,Front.integral,z],
    show pole (a l) 1 = 0 by simp [pole,h,z]] at F
  have Q := intervalIntegral.integral_add_adjacent_intervals I2 I1
  unfold c at F
  unfold E tail
  rw [← Q]
  linarith

theorem reversed (a v : ℝ) : tail a (-v) = -tail a v := by
  have e : (fun y => weight a (-y)) = weight a := by
    ext y
    simp [weight]
  have D := intervalIntegral.integral_comp_neg (weight a) (a := 0) (b := v)
  rw [e,neg_zero,intervalIntegral.integral_symm 0 (-v)] at D
  unfold tail
  linarith

def r (p v : ℝ) := Inverse.radius p * x v
def alpha (p : ℝ) := d p^2*Inverse.radius p^5/(2*M (p/1000))
def coeff (p : ℝ) :=
  d p*y p*Inverse.radius p^6*Real.sqrt (Inverse.radius p) / (Real.sqrt (2*M (p/1000)))^3
def finite (p : ℝ) := 1/(1000*p*Real.log (4/p)^2)-2*coeff p*tail (alpha p) 1/3
def K (p v : ℝ) := Real.sqrt (r p v * (2*M (p/1000)*t (alpha p) v))
def J (p v : ℝ) := v*Real.sqrt (u v)*K p v
def C (p v : ℝ) := J p v*finite p -
  2*coeff p/3*(K p v*h (alpha p) v + J p v*tail (alpha p) v)

theorem identify (l : Leaf) :
    alpha l.p = a l ∧ coeff l.p = A l ∧ finite l.p = E l := by
  simp [finite,coeff,alpha,Inverse.inverse,a,A,E,b,tail]

theorem signed_rad (l : Leaf) (v : ℝ) (hv : v ∈ Ioc (0:ℝ) 1) :
    J l.p v = -rad l.p (r l.p v) ∧ J l.p (-v) = rad l.p (r l.p v) ∧
    J l.p v = s v*K l.p v ∧ K l.p (-v) = K l.p v ∧
    Real.sqrt (r l.p v) = Real.sqrt l.R*z v := by
  obtain ⟨tt,_,_,sv⟩ := middle _ v (numbers l).2.2.2.2 hv
  obtain ⟨zz,_,_,_⟩ := basic v ⟨by linarith [hv.1],hv.2⟩
  have R : 0 < l.R := by linarith [l.radius]
  have e : r l.p v = l.R*x v := by rw [r,Inverse.inverse]
  have z0 : K l.p (-v) = K l.p v := by simp [K,t,r,x,z]
  have j : J l.p v = s v*K l.p v := by rw [J,sv]
  have jp : J l.p v = -rad l.p (r l.p v) := by
    have w : 0 ≤ 1 - z v^6 := (Real.sqrt_pos.mp (middle _ v (numbers l).2.2.2.2 hv).2.2.1).le
    rw [j,K,(identify l).1,rad,neg_neg,e,norm_H,s,← Real.sqrt_mul w]
    congr 1
    ring
  refine ⟨jp,?_,j,z0,?_⟩
  · have eq : u (-v) = u v := by simp [u,x,z]
    rw [J,eq,z0,neg_mul,neg_mul,← J,jp,neg_neg]
  · rw [e,x,Real.sqrt_mul R.le,Real.sqrt_sq zz]

theorem reflects (l : Leaf) (v : ℝ) (hv : v ∈ Ioc (0:ℝ) 1) :
    C l.p (-v) = rad l.p (r l.p v) *
      (b l+integral l.p (Real.sqrt (r l.p v))) ∧
    C l.p v = -rad l.p (r l.p v) * B l (r l.p v) := by
  obtain ⟨jp,jn,j,k,root⟩ := signed_rad l v hv
  obtain ⟨al,co,fi⟩ := identify l
  have pos := (middle _ v (numbers l).2.2.2.2 hv).2.2.1
  have he : h (a l) (-v) = h (a l) v := by simp [h,n,t,x,z]
  have Jn : J l.p (-v) = -(s v*K l.p v) := by rw [← j,jp,neg_neg,jn]
  have e : b l+integral l.p (Real.sqrt (r l.p v)) =
      E l+2*A l/3*(h (a l) v / s v+tail (a l) v) := by
    rw [root]
    exact by_parts l v hv
  unfold C B
  rw [← jn,fi,co,al,k,Jn,e,he,reversed,j]
  constructor <;> field_simp <;> ring

end Reflection
