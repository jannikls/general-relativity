import Mathlib
open Set
namespace Trapping
set_option maxHeartbeats 1500000
noncomputable def poly (M k B u : ℝ) := u^3-B*u-2*M*k
noncomputable def phi (M k A x : ℝ) :=
  k*x^2/M^2 + 2*(M^2+A+2*k)*x/M + 4*(2*M^2+A+k)+8*M^3/x
noncomputable def slope (M k A x : ℝ) :=
  2*k*x/M^2+2*(M^2+A+2*k)/M-8*M^3/x^2

theorem phi_factored (M k A x : ℝ) (hm : M ≠ 0) (hx : x ≠ 0) :
    phi M k A x = (x+2*M)*(k*x^2/M^2+2*(M^2+A+k)*x/M+4*M^2)/x := by
  unfold phi
  field_simp
  ring

theorem first_derivative (M k A x : ℝ) (hx : x ≠ 0) :
    HasDerivAt (phi M k A) (slope M k A x) x := by
  unfold phi slope
  have h := (((((hasDerivAt_id' x).pow 2).const_mul k |>.div_const (M^2)).add
        (((hasDerivAt_id' x).const_mul (2*(M^2+A+2*k))).div_const M)).add_const
        (4*(2*M^2+A+k))).add ((hasDerivAt_const x (8*M^3)).div (hasDerivAt_id' x) hx)
  convert h using 1
  ring

theorem curvature_pos (M k x : ℝ) (hm : 0 < M) (hk : 0 < k) (hx : 0 < x) :
    0 < 2*k/M^2+16*M^3/x^3 := by positivity

theorem slope_difference (M k A x y : ℝ) (hm : M ≠ 0) (hx : x ≠ 0) (hy : y ≠ 0) :
    slope M k A x-slope M k A y =
    (x-y)*(2*k/M^2+8*M^3*(x+y)/(x^2*y^2)) := by
  unfold slope
  field_simp
  ring

theorem slope_strict (M k A x y : ℝ) (hm : 0 < M) (hk : 0 < k)
    (hy : 0 < y) (hxy : y < x) : slope M k A y < slope M k A x := by
  have hx := lt_trans hy hxy
  rw [← sub_pos, slope_difference M k A x y hm.ne' hx.ne' hy.ne']
  exact mul_pos (sub_pos.mpr hxy) (by positivity)

theorem minimum_remainder (M k A x y : ℝ) (hm : M ≠ 0) (hx : x ≠ 0) (hy : y ≠ 0) :
    phi M k A x-phi M k A y-(x-y)*slope M k A y =
      (x-y)^2*(k/M^2+8*M^3/(x*y^2)) := by
  unfold slope phi
  field_simp
  ring

theorem strict_minimum (M k A x y : ℝ) (hm : 0 < M) (hk : 0 < k) (hx : 0 < x)
    (hy : 0 < y) (hne : x ≠ y) (h : slope M k A y = 0) : phi M k A y < phi M k A x := by
  have hr := minimum_remainder M k A x y hm.ne' hx.ne' hy.ne'
  rw [h] at hr
  have hp := mul_pos (sq_pos_of_ne_zero (sub_ne_zero.mpr hne))
    (show 0 < k/M^2+8*M^3/(x*y^2) by positivity)
  linarith

theorem physical_equation (M k A u : ℝ) :
    2*(M+u)*(u^2-k)-u*((M+u)^2+A) = poly M k (M^2+A+2*k) u := by
  unfold poly; ring

theorem dictionary (M k A u : ℝ) (hm : M ≠ 0) (hu : u ≠ 0) :
    -(M*u/2)*slope M k A (2*M^2/u) = poly M k (M^2+A+2*k) u := by
  unfold slope poly
  field_simp
  ring

theorem photon_iff (M k A r : ℝ) (hm : 0 < M) (hr : M < r) :
    slope M k A (2*M^2/(r-M)) = 0 ↔
    2*r*((r-M)^2-k) = (r-M)*(r^2+A) := by
  have hu := sub_pos.mpr hr
  have e := dictionary M k A (r-M) hm.ne' hu.ne'
  rw [← physical_equation, add_sub_cancel] at e
  have hn : -(M*(r-M)/2) ≠ 0 := neg_ne_zero.mpr (by positivity)
  rw [← sub_eq_zero (a := 2*r*((r-M)^2-k)), ← e, mul_eq_zero, or_iff_right hn]

theorem root_compare (M k B u v : ℝ) (hu : poly M k B u=0) :
    u*poly M k B v=(v-u)*(u*v*(u+v)+2*M*k) := by
  unfold poly at *
  linear_combination v*hu

theorem one_positive (M k B u v : ℝ) (hm : 0 < M) (hk : 0 < k)
    (hu : 0 < u) (hv : 0 < v) (eu : poly M k B u=0) (ev : poly M k B v=0) :
    v=u := by
  have e := root_compare M k B u v eu
  rw [ev,mul_zero] at e
  have hp : 0 < u*v*(u+v)+2*M*k := by positivity
  exact sub_eq_zero.mp ((mul_eq_zero.mp e.symm).resolve_right hp.ne')

theorem positive_exists (M k B : ℝ) (hm : 0 < M) (hk : 0 < k) :
    ∃! u : ℝ, 0 < u ∧ poly M k B u = 0 := by
  let L := |B|+2*M*k+2
  have hp : 0 < 2*M*k := by positivity
  have hL : 1 < L := by unfold L; linarith [abs_nonneg B]
  have hb : B+2*M*k < L := by unfold L; linarith [le_abs_self B]
  have top : 0 ≤ poly M k B L := by
    unfold poly
    nlinarith [mul_pos (show 0 < L by linarith) (show 0 < L^2-B-2*M*k by nlinarith)]
  have bot : poly M k B 0 < 0 := by unfold poly; nlinarith
  have co : ContinuousOn (poly M k B) (Icc 0 L) := by unfold poly; fun_prop
  obtain ⟨u,hu,eu⟩ := intermediate_value_Icc (show 0 ≤ L by linarith) co
    (show (0:ℝ) ∈ Icc (poly M k B 0) (poly M k B L) from ⟨bot.le,top⟩)
  have up : 0 < u := lt_of_le_of_ne hu.1 (by intro h; rw [← h] at eu; linarith)
  exact ⟨u,⟨up,eu⟩,fun v hv => one_positive M k B u v hm hk up hv.1 eu hv.2⟩

theorem root_moves (M k B D u v : ℝ) (eu : poly M k B u=0) (ev : poly M k D v=0) :
    (v-u)*(u*v*(u+v)+2*M*k)=u*v*(D-B) := by
  unfold poly at *
  linear_combination u*ev - v*eu

theorem decreasing_impact (M k a p q u v : ℝ) (hm : 0 < M) (hk : 0 < k)
    (hu : 0 < u) (hv : 0 < v) (h : p < q)
    (eu : poly M k (M^2+a^2-p+2*k) u=0)
    (ev : poly M k (M^2+a^2-q+2*k) v=0) : v < u := by
  have e := root_moves M k _ _ u v eu ev
  have t : 0 < u*v*(u+v)+2*M*k := by positivity
  have n := mul_neg_of_pos_of_neg (mul_pos hu hv)
    (show M^2+a^2-q+2*k-(M^2+a^2-p+2*k)<0 by linarith)
  by_contra! hle
  linarith [mul_nonneg (sub_nonneg.mpr hle) t.le]

theorem horizon_value (M s A : ℝ) :
    poly M (s^2) (M^2+A+2*s^2) s = -s*((M+s)^2+A) := by
  unfold poly; ring

theorem exterior (M s A u : ℝ) (hm : 0 < M) (hs : 0 < s) (hu : 0 < u)
    (eu : poly M (s^2) (M^2+A+2*s^2) u=0) :
    M+s < M+u ↔ 0 < (M+s)^2+A := by
  have h := root_compare M (s^2) _ u s eu
  rw [horizon_value] at h
  have t : 0 < u*s*(u+s)+2*M*s^2 := by positivity
  have e : (u-s)*(u*s*(u+s)+2*M*s^2) = u*s*((M+s)^2+A) := by linarith
  rw [add_lt_add_iff_left, ← sub_pos, ← mul_pos_iff_of_pos_right t, e,
    mul_pos_iff_of_pos_left (mul_pos hu hs)]

theorem signed_frequency (D w a m : ℝ) (hD : 0 < D) (hw : w ≠ 0) :
    0 < D-a*m/w ↔ 0 < w*(w-m*(a/D)) := by
  have h : w^2*(D-a*m/w)=D*(w*(w-m*(a/D))) := by field_simp
  rw [← mul_pos_iff_of_pos_left (sq_pos_of_ne_zero hw), h, mul_pos_iff_of_pos_left hD]

theorem all_m (M a Q w m u : ℝ) (hm : 0 < M) (hsub : a^2+Q^2<M^2) (hw : w ≠ 0)
    (hu : 0 < u) (eu : poly M (M^2-(a^2+Q^2))
    (M^2+(a^2-a*m/w)+2*(M^2-(a^2+Q^2))) u = 0) :
    M+Real.sqrt (M^2-(a^2+Q^2)) < M+u ↔
    0 < w*(w-m*(a/((M+Real.sqrt (M^2-(a^2+Q^2)))^2+a^2))) := by
  let s := Real.sqrt (M^2-(a^2+Q^2))
  have hs : 0 < s := Real.sqrt_pos_of_pos (sub_pos.mpr hsub)
  have hk : s^2=M^2-(a^2+Q^2) := Real.sq_sqrt (sub_nonneg.mpr hsub.le)
  rw [← hk] at eu
  rw [exterior M s _ u hm hs hu eu, ← signed_frequency ((M+s)^2+a^2) w a m (by positivity) hw]
  constructor <;> intro h <;> linarith

theorem exact_x (M k A u x : ℝ) (hm : 0 < M) (hk : 0 < k) (hu : 0 < u) (hx : 0 < x)
    (eu : poly M k (M^2+A+2*k) u=0) (ex : slope M k A x=0) :
    x=2*M^2/((M+u)-M) := by
  rw [add_sub_cancel_left]
  have hh := dictionary M k A u hm.ne' hu.ne'
  rw [eu] at hh
  have ey := (mul_eq_zero.mp hh).resolve_left (neg_ne_zero.mpr (by positivity))
  have hy : 0 < 2*M^2/u := by positivity
  rcases lt_trichotomy x (2*M^2/u) with h|h|h
  · linarith [slope_strict M k A _ _ hm hk hx h]
  · exact h
  · linarith [slope_strict M k A _ _ hm hk hy h]

theorem minimum_value (M k A x : ℝ) (hm : M ≠ 0) (hx : x ≠ 0)
    (he : slope M k A x=0) :
    phi M k A x = (x+2*M)^2/M^2*((2*M^2/x)^2-k) := by
  have h : phi M k A x - (x+2*M)^2/M^2*((2*M^2/x)^2-k) =
      (x+2*M)*slope M k A x := by
    unfold phi slope; field_simp; ring
  rw [he,mul_zero] at h
  exact sub_eq_zero.mp h

theorem signed_carter (D w a m K : ℝ) (hD : 2*a^2 ≤ D) (hs : w*(w*D-m*a) ≤ 0)
    (hc : (m-a*w)^2 ≤ K) : m^2/4 ≤ K := by
  nlinarith [mul_le_mul_of_nonneg_right hD (sq_nonneg w),sq_nonneg (m-2*a*w)]

theorem radial_gap (R w m K : ℝ) (hr : R ≤ 0) (hc : m^2/4 ≤ K) :
    w^2*R-K ≤ -(m^2/4) := by
  linarith [mul_nonpos_of_nonneg_of_nonpos (sq_nonneg w) hr]

theorem no_double_root (R w m K : ℝ) (hr : R ≤ 0) (hc : m^2/4 ≤ K) (hm : m ≠ 0) :
    w^2*R-K < 0 := by linarith [radial_gap R w m K hr hc,sq_pos_of_ne_zero hm]

theorem closed_form (M k B t θ : ℝ) (ht : 3*t^2=B) (hc : t^3*Real.cos (3*θ)=M*k) :
    poly M k B (2*t*Real.cos θ)=0 := by
  rw [Real.cos_three_mul] at hc
  unfold poly
  rw [← ht]
  linear_combination 2*hc

theorem schwarzschild (M : ℝ) : poly M (M^2) (3*M^2) (2*M)=0 := by unfold poly; ring

theorem critical_exists (M k A : ℝ) (hm : 0 < M) (hk : 0 < k) :
    ∃! x : ℝ, 0 < x ∧ slope M k A x = 0 := by
  obtain ⟨u,⟨hu,eu⟩,_⟩ := positive_exists M k (M^2+A+2*k) hm hk
  have h := dictionary M k A u hm.ne' hu.ne'
  rw [eu] at h
  have hx := (mul_eq_zero.mp h).resolve_left (neg_ne_zero.mpr (by positivity))
  refine ⟨2*M^2/u,⟨by positivity,hx⟩,?_⟩
  intro y hy
  simpa only [add_sub_cancel_left] using exact_x M k A u y hm hk hu hy.1 eu hy.2

theorem signed_barrier (M a Q w m K x : ℝ) (hm : 0 < M) (ht : a^2+Q^2<M^2)
    (hw : w ≠ 0) (hx : 0 < x)
    (ex : slope M (M^2-(a^2+Q^2)) (a^2-a*m/w) x = 0)
    (hs : w*(w-m*(a/((M+Real.sqrt (M^2-(a^2+Q^2)))^2+a^2))) ≤ 0)
    (hc : (m-a*w)^2 ≤ K) :
    w^2*phi M (M^2-(a^2+Q^2)) (a^2-a*m/w) x-K ≤ -(m^2/4) := by
  let k := M^2-(a^2+Q^2)
  let A := a^2-a*m/w
  let s := Real.sqrt k
  let D := (M+s)^2+a^2
  have hk : 0 < k := sub_pos.mpr ht
  have hp : 0 < s := Real.sqrt_pos_of_pos hk
  have hD : 0 < D := by unfold D; positivity
  have h2 : 2*a^2 ≤ D := by unfold D; nlinarith [mul_pos hm hp,sq_nonneg Q]
  have hband : w*(w*D-m*a) ≤ 0 := by
    change w*(w-m*(a/D)) ≤ 0 at hs
    have hid : w*(w*D-m*a)=D*(w*(w-m*(a/D))) := by field_simp
    rw [hid]
    exact mul_nonpos_of_nonneg_of_nonpos hD.le hs
  apply radial_gap _ _ _ _ _ (signed_carter D w a m K h2 hband hc)
  obtain ⟨u,⟨hu,eu⟩,_⟩ := positive_exists M k (M^2+A+2*k) hm hk
  have hle : u ≤ s := by
    by_contra! h
    exact (not_lt.mpr hs) ((all_m M a Q w m u hm ht hw hu eu).mp (add_lt_add_right h M))
  have hd : (2*M^2/x)^2-k ≤ 0 := by
    have he := exact_x M k A u x hm hk hu hx eu ex
    rw [add_sub_cancel_left] at he
    have inv : 2*M^2/x=u := by rw [he]; field_simp
    rw [inv]
    have eq : s^2=k := Real.sq_sqrt hk.le
    nlinarith
  rw [minimum_value M k A x hm.ne' hx.ne' ex]
  exact mul_nonpos_of_nonneg_of_nonpos (by positivity) hd
end Trapping
