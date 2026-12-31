import Mathlib
namespace Gap.Bulk
noncomputable section
set_option maxHeartbeats 1200000

theorem normal_split (F B w E t : ℝ) :
    w^2*F-E = w^2*(F-(1-t)*B)-(E-(1-t)*B*w^2) := by ring
theorem slope_coeff (q a : ℝ) :
    6-4*q-2*a^2 = 2+2*(1-q)+2*(1-q-a^2) := by ring
theorem radial_expand (q a b x t : ℝ) (hx : x ≠ 0) :
    (x+2)^3/x-q*(x+2)^2-a^2*(x+b+2)*(x-b)-(1-t)*a^2*b*(b+2) =
    (1-q-a^2)*x^2+(6-4*q-2*a^2)*x+12-4*q+t*a^2*b*(b+2)+8/x := by
  field_simp; ring
theorem turn_parameter (q k X : ℝ) (hx : 0 < X)
    (h : 2*k*X+2+2*(1-q)+2*k-8/X^2=0) :
    q=2+k*(X+1)-4/X^2 := by field_simp at *; linarith
theorem spin_cap (k X : ℝ) (hx : 0 < X) :
    1-(2+k*(X+1)-4/X^2)-k=(X+2)*((2-X)/X^2-k) := by
  field_simp; ring
theorem slope_factor (K L x X : ℝ) (h : 2*K*X^3+L*X^2=8) :
    X^2*(2*K*x^3+L*x^2-8)=(x-X)*(2*K*x^2*X^2+8*x+8*X) := by
  linear_combination x^2*h
theorem slope_secant (K L x X : ℝ) :
    (2*K*x+L)*x^2-(2*K*X+L)*X^2=(x-X)*(2*K*(x^2+x*X+X^2)+L*(x+X)) := by ring
theorem positive_factor (K x X : ℝ) (hk : 0 ≤ K) (hx : 0 < x) (h : 0 < X) :
    0 < 2*K*x^2*X^2+8*x+8*X := by positivity
theorem z_range (x X : ℝ) (h : 0 < x) (hx : 0 < X) :
    -1 < (x-X)/(x+X) ∧ (x-X)/(x+X) < 1 := by
  constructor
  · rw [lt_div_iff₀ (by positivity)]; linarith
  · rw [div_lt_iff₀ (by positivity)]; linarith
theorem z_derivative (x X : ℝ) (h : 0 < x) (hx : 0 < X) :
    HasDerivAt (fun z => (z-X)/(z+X)) (2*X/(x+X)^2) x := by
  have H := hasDerivAt_id' x
  convert (H.sub_const X).div (H.add_const X) (by positivity) using 1
  ring
theorem monotone_multiplier (z k : ℝ) (h : -1 < z) (hk : 0 ≤ k) (h' : k ≤ 2/5) :
    0 < 1+2*k*z := by nlinarith
theorem multiplier_factor (x X k : ℝ) (h : 0 < x) (hx : 0 < X) :
    (x-X)/(x+X)*(1+k*((x-X)/(x+X))) =
    (x-X)*((1+k)*x+(1-k)*X)/(x+X)^2 := by field_simp; ring
theorem A_nonneg (x X H l N : ℝ) (hh : 0 < H) (hl : 0 < l) :
    0 ≤ ((x-X)*l)*((x-X)*H)/N^2 := by
  rw [show (x-X)*l*((x-X)*H)=(x-X)^2*l*H by ring]
  positivity

theorem scaled_gap (l C d Q : ℝ) (h : Q*C=3/2) :
    Q^2*((l+C)*(l-(C+d)))=(Q*l+3/2)*(Q*l-3/2-Q*d) := by
  rw [← h]
  ring
theorem joint_lower (q E Z w t h : ℝ) (ht : t ≤ 1) (he : q*E=w^2-9/4)
    (hz : q*Z ≤ (w+3/2)*(w-3/2-h)) :
    t*(w^2-9/4)+(1-t)*h*(w+3/2) ≤ q*(E-(1-t)*Z) := by
  nlinarith only [he, mul_le_mul_of_nonneg_left hz (sub_nonneg.mpr ht)]
theorem positive_endpoint (u q : ℝ) (hu : u^2=9/4+4*q) (t : ℝ) :
    t*(u^2-9/4)+(1-t)*(u-3/2)*(u+3/2)=4*q := by
  linear_combination hu
theorem joint_bulk (q E Z w t h A J G : ℝ)
    (ha : 0 ≤ A) (ht : t ≤ 1) (he : q*E=w^2-9/4)
    (hz : q*Z ≤ (w+3/2)*(w-3/2-h)) :
    A*(t*(w^2-9/4)+(1-t)*h*(w+3/2))+q*(G+J*w) ≤
    q*(A*(E-(1-t)*Z)+G+J*w) := by
  linarith only [mul_le_mul_of_nonneg_left (joint_lower _ _ _ _ _ _ ht he hz) ha]
theorem shift_negative (q w t h A J G : ℝ) :
    A*(t*(w^2-9/4)+(1-t)*h*(w+3/2))+q*(G+J*w) =
    t*A*(w+3/2)^2+(((1-t)*h-3*t)*A+q*J)*(w+3/2)+q*(G-3/2*J) := by ring
theorem vertex_identity (a b c v : ℝ) :
    4*a*(a*v^2+b*v+c)=(2*a*v+b)^2+4*a*c-b^2 := by ring
theorem vertex_pos (a b c v : ℝ) (ha : 0 < a) (h : 0 < 4*a*c-b^2) :
    0 < a*v^2+b*v+c := by
  apply pos_of_mul_pos_right _ (show 0 ≤ 4*a by positivity)
  rw [vertex_identity]
  linarith [sq_nonneg (2*a*v+b)]
theorem left_min (a b c v : ℝ) (ha : 0 ≤ a) (hb : b ≤ 0) (hv : v ≤ 0) (hc : 0 < c) :
    0 < a*v^2+b*v+c :=
  add_pos_of_nonneg_of_pos (add_nonneg (by positivity) (mul_nonneg_of_nonpos_of_nonpos hb hv)) hc
theorem right_min (a b c v u : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b+2*a*u)
    (hv : u ≤ v) (hc : 0 < a*u^2+b*u+c) : 0 < a*v^2+b*v+c := by
  nlinarith only [hc, mul_nonneg hb (sub_nonneg.mpr hv), mul_nonneg ha (sq_nonneg (v-u))]
theorem gated (a b c v u : ℝ) (ha : 0 < a) (hu : 0 < u)
    (h : v ≤ 0 ∨ u ≤ v) (hc : 0 < c) (hr : 0 < a*u^2+b*u+c)
    (test : 0 < 4*a*c-b^2 ∨ b*(b+2*a*u) ≤ 0) : 0 < a*v^2+b*v+c := by
  rcases test with hw | hg
  · exact vertex_pos _ _ _ _ ha hw
  have hs : b < b+2*a*u := by nlinarith
  have hl : b ≤ 0 := by
    by_contra! h'
    exact (not_lt.mpr hg) (mul_pos h' (lt_trans h' hs))
  have hh : 0 ≤ b+2*a*u := by
    by_contra! h'
    exact (not_lt.mpr hg) (mul_pos_of_neg_of_neg (lt_trans hs h') h')
  rcases h with h | h
  · exact left_min _ _ _ _ ha.le hl h hc
  · exact right_min _ _ _ _ _ ha.le hh h hr
theorem original_left (w q A T J G : ℝ) (ht : 0 < T) (hq : 0 < q)
    (ha : 0 < A) (hw : w ≤ -3/2)
    (hs : 0 < 4*A*(G-3/2*J)-q*(J+2*A/T)^2) :
    0 < A*(w^2-9/4)+q*(G+J*w) := by
  have hv := vertex_pos A (q*(J+2*A/T)) (q*(G-3/2*J)) (w+3/2) ha (by
    linarith only [mul_pos hq hs])
  have hn : 0 ≤ (3*A+q*(2*A/T))*(-w-3/2) := mul_nonneg (by positivity) (by linarith)
  linarith only [hv,hn]
theorem original_right (w u q A T J G : ℝ) (hu : u^2=9/4+4*q)
    (hq : 0 < q) (ha : 0 < A) (hw : u ≤ w) (ht : q/T ≤ u)
    (hs : 0 < 4*A*(G+4*A+u*J)-q*(J+2*A/T)^2) :
    0 < A*(w^2-9/4)+q*(G+J*w) := by
  have hv := vertex_pos A (q*(J+2*A/T)) (q*(G+4*A+u*J)) (w-u) ha (by
    linarith only [mul_pos hq hs])
  have hn := mul_nonneg (mul_nonneg (show 0 ≤ 2*A by positivity) (sub_nonneg.mpr ht)) (sub_nonneg.mpr hw)
  simp only [div_eq_mul_inv] at *
  linarith only [hv,hn,congrArg (fun z : ℝ => A*z) hu]
theorem trapping_center (J G w : ℝ) (h : J=0) (hg : 0 < G-3/2*J) : 0 < G+J*w := by
  subst J; linarith
theorem liouville_chain (H Hp Hpp a b c : ℝ) :
    Hp*b+H*c+(Hpp*a+Hp*b)/2=H*c+3/2*Hp*b+Hpp*a/2 := by ring
theorem spin_correction (x D e : ℝ) (he : e^2=1)
    (ht : D*x+2 ≠ 0) (hy : x+2 ≠ 0) :
    let T := D*x+2
    let y := x+2
    let g := -D/(2*T)-3*e/(2*y)
    3*e/T+x*y*(D^2/(2*T^2)+3*e/(2*y^2)+g^2)+(2*x+2)*g =
    (2*D^2*x^3+7*D*x^2+(3-D)^2*x-4*D)/(y*T^2) := by
  dsimp only
  field_simp
  ring_nf
  rw [he]
  ring
theorem virial (f fp fpp fppp W Vp u p g : ℝ) :
    let r := g-W*u
    fp*p^2+2*f*p*r+fp*W*u^2-f*Vp*u^2+2*f*W*u*p+
    fpp*p*u+fp*(r*u+p^2)-fppp*u^2/2-fpp*u*p =
    2*fp*p^2+(-f*Vp-fppp/2)*u^2+g*(2*f*p+fp*u) := by
  dsimp only; ring
theorem flux (W u v p r g h : ℝ) :
    (h-W*v)*u+r*p-(g-W*u)*v-p*r=h*u-g*v := by ring
theorem outgoing_end (f w u v : ℝ) :
    f*((-w*v)^2+(w*u)^2)+f*w^2*(u^2+v^2)=2*f*w^2*(u^2+v^2) := by ring
theorem flux_bound (f k w L R : ℝ) (hl : 0 ≤ L) (hf : f ≤ k) :
    2*w^2*(k*R+f*L) ≤ 2*k*w^2*(R+L) := by
  nlinarith only [mul_nonneg (mul_nonneg (sq_nonneg w) hl) (sub_nonneg.mpr hf)]
theorem kinetic (F H P : ℝ) (hf : 0 < F) (hh : 0 < H) (hp : 0 < P) : 0 < P*H/F := by positivity
end
end Gap.Bulk
