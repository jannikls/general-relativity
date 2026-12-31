import Mathlib
namespace Bulk
set_option maxHeartbeats 1500000

theorem charge_factor (q e : ℝ) (h : q*e^2+3*e=4) :
    (e-1)*(e+4)=(1-q)*e^2 := by nlinarith

theorem shifted_lambda (C d l b : ℝ) (hd : d^2+2*C*d=4) :
    l^2-C^2-b*l=(l-d/2)^2-(C+d/2)^2+2+(l-d/2)*(d-b)-d*b/2 := by
  linear_combination hd/2

theorem speed (k D x : ℝ) (hx : x ≠ 0) (hy : x+2 ≠ 0) :
    ((x+2)*(k*x^2+2*(1+D)*x+4)/x)/(x*(x+2)) =
     (k*x^2+2*(1+D)*x+4)/x^2 := by field_simp

theorem radiation_scale (q k D : ℝ) (h : D ≠ 0) :
    D*(1-k)*(4*q/D^2)=4*(q*(1-k))/D := by field_simp

theorem centre_low (k D : ℝ) (h : k ≤ 1) (hD : 0 ≤ D) (h1 : D ≤ 1) :
    k*D*(1+1)+(1+D)-4 ≤ 0 := by nlinarith

theorem centre_high (k D : ℝ) (h : 0 ≤ k) (hD : 0 ≤ D) :
    0 ≤ 4*k*D*(2+1)+4*(1+D)-4 := by nlinarith

theorem centre_slope (k D u v : ℝ) :
    (1+D+D*k*(1+u))*u^2-(1+D+D*k*(1+v))*v^2 =
    (u-v)*((1+D+D*k)*(u+v)+D*k*(u^2+u*v+v^2)) := by ring

theorem centre_unique (k D u v : ℝ) (hk : 0 ≤ k) (hd : 0 ≤ D) (hu : 0 < u) (hv : 0 < v)
    (eu : (1+D+D*k*(1+u))*u^2=4) (ev : (1+D+D*k*(1+v))*v^2=4) : u=v := by
  have e := centre_slope k D u v
  rw [eu,ev,sub_self] at e
  have h : 0 < (1+D+D*k)*(u+v)+D*k*(u^2+u*v+v^2) := by positivity
  exact sub_eq_zero.mp ((mul_eq_zero.mp e.symm).resolve_right h.ne')

theorem centre_exists (k D : ℝ) (hk : 0 ≤ k) (hk1 : k ≤ 1) (hd : 0 ≤ D) (hd1 : D ≤ 1) :
    ∃ c ∈ Set.Icc (1:ℝ) 2, (1+D+D*k*(1+c))*c^2=4 := by
  let f := fun u : ℝ => (1+D+D*k*(1+u))*u^2
  have hc : ContinuousOn f (Set.Icc 1 2) := by unfold f; fun_prop
  have lo : f 1 ≤ 4 := by unfold f; linarith [centre_low k D hk1 hd hd1]
  have hi : 4 ≤ f 2 := by unfold f; linarith [centre_high k D hk hd]
  exact intermediate_value_Icc (by norm_num : (1:ℝ) ≤ 2) hc ⟨lo,hi⟩

theorem theta_division (x c k D : ℝ) (hc : (1+D+k*(1+c))*c^2=4) (hn : c ≠ 0) :
    2*k*x^3+2*(1+D+k)*x^2-8=(x-c)*(2*k*x^2+8*(x+c)/c^2) := by
  have e : 1+D+k*(1+c)=4/c^2 := (eq_div_iff (by positivity)).2 hc
  have he : D=4/c^2-1-k*(1+c) := by linarith
  rw [he]; field_simp; ring

theorem z_range (x c : ℝ) (hx : 0 < x) (hc : 0 < c) :
    -1 < (x-c)/(x+c) ∧ (x-c)/(x+c)<1 := by
  have h : 0 < x+c := by positivity
  exact ⟨(lt_div_iff₀ h).2 (by linarith),(div_lt_iff₀ h).2 (by linarith)⟩

theorem z_derivative (x c : ℝ) (hx : 0 < x) (hc : 0 < c) :
    HasDerivAt (fun t => (t-c)/(t+c)) (2*c/(x+c)^2) x := by
  have h := ((hasDerivAt_id' x).sub_const c).div ((hasDerivAt_id' x).add_const c)
    (by positivity : x+c ≠ 0)
  convert h using 1
  ring

theorem width_derivative (x c : ℝ) (hx : 0 < x) (hc : 0 < c) :
    HasDerivAt (fun t => (t-c)^2/(t+c)) ((x-c)*(x+3*c)/(x+c)^2) x := by
  have h := (((hasDerivAt_id' x).sub_const c).pow 2).div ((hasDerivAt_id' x).add_const c)
    (by positivity : x+c ≠ 0)
  convert h using 1
  simp only [Pi.pow_apply]
  ring

theorem z_weight (Z : ℝ) (hz : -1 < Z) : 1/5 < 1+4*Z/5 := by linarith

theorem amp_bound (q k : ℝ) (hq : 0 ≤ q) (hk : 0 ≤ k) (hq1 : q ≤ 1) (hk1 : k ≤ 1) :
    0 ≤ q*(1-k)/2 ∧ q*(1-k)/2 ≤ 1/2 := by
  constructor <;> nlinarith

theorem G_range (amp W : ℝ) (ha : 0 ≤ amp) (hw : 0 ≤ W) :
    0 ≤ amp/(2+W) ∧ amp/(2+W) ≤ amp/2 := by
  exact ⟨by positivity,div_le_div_of_nonneg_left ha (by norm_num) (by linarith)⟩

theorem base_signed (Z t : ℝ) (hz : -1 < Z) (ht : 0 ≤ t) :
    0 ≤ Z*(1+2*Z/5)*(Z*t) := by
  have h : 0 < 1+2*Z/5 := by linarith
  linarith [mul_nonneg (mul_nonneg (sq_nonneg Z) h.le) ht]

theorem kinetic_decomposition (a p u g : ℝ) :
    2*(a*(1+u)+p*g)-p*(1+u)*g=2*a*(1+u)+p*g*(1-u) := by ring

theorem kinetic_strict (a p u g : ℝ) (ha : 0 < a) (hu : 0 ≤ u) (hb : u ≤ 1/2)
    (hg : 0 ≤ p*g) : 0 < 2*(a*(1+u)+p*g)-p*(1+u)*g := by
  rw [kinetic_decomposition]
  exact add_pos_of_pos_of_nonneg (by positivity) (mul_nonneg hg (by linarith))

theorem endpoint_left (G A : ℝ) (ha : A ≤ 1/2) (hg : 0 ≤ G) :
    (3/5)*(1+A-G) ≤ 9/10 := by linarith

theorem endpoint_right (A : ℝ) (ha : A ≤ 1/2) : (7/5)*(1+A) ≤ 21/10 := by linarith

theorem old_flux (w L R : ℝ) (hl : 0 ≤ L) :
    2*w^2*((3/5)*L+(7/5)*R) ≤ (14/5)*w^2*(L+R) := by
  linarith [mul_nonneg (sq_nonneg w) hl]

theorem old_flux_sharp (C : ℝ) (h : ∀ L R : ℝ, 0 ≤ L → 0 ≤ R →
    2*((3/5)*L+(7/5)*R) ≤ C*(L+R)) : 14/5 ≤ C := by
  linarith [h 0 1 le_rfl (by norm_num)]

theorem new_flux (w a b L R : ℝ) (ha : a ≤ 9/10) (hb : b ≤ 21/10)
    (hl : 0 ≤ L) (hr : 0 ≤ R) :
    2*w^2*(a*L+b*R) ≤ (21/5)*w^2*(L+R) := by
  have h : 0 ≤ 21/5*(L+R)-2*(a*L+b*R) := by
    linarith [mul_le_mul_of_nonneg_right ha hl,mul_le_mul_of_nonneg_right hb hr]
  linarith [mul_nonneg (sq_nonneg w) h]

theorem wronskian (u v p r V W S T : ℝ) :
    p*r+u*((V-W)*v+T)-r*p-v*((V-W)*u+S)=u*T-v*S := by ring

theorem outgoing_bracket (f w u v : ℝ) :
    f*((-w*v)^2+(w*u)^2)+f*w^2*(u^2+v^2)=2*f*w^2*(u^2+v^2) := by ring

theorem outgoing_im (w u v : ℝ) : u*(w*u)-v*(-w*v)=w*(u^2+v^2) := by ring

theorem channel_min (a b U V : ℝ) (hu : 0 ≤ U) (hv : 0 ≤ V) :
    min a b*(U+V) ≤ a*U+b*V := by
  rw [mul_add]
  exact add_le_add (mul_le_mul_of_nonneg_right (min_le_left a b) hu)
    (mul_le_mul_of_nonneg_right (min_le_right a b) hv)

theorem frequency_channel (f R G A D w : ℝ) (ha : A ≠ 0) (hd : D ≠ 0) :
    (-f*G*R*D/(4*A))*(4*A/D*w^2) = -f*G*R*w^2 := by field_simp

theorem root_excess (q n E r : ℝ) (hq : 0 ≤ q) (he : 0 ≤ E)
    (hr : 0 ≤ r) (hn : 0 ≤ n) (h : r^2=n^2+q*E) :
    n ≤ r ∧ (r-n)^2 ≤ q*E := by
  have hl : n ≤ r := by nlinarith [mul_nonneg hq he]
  exact ⟨hl,by nlinarith⟩

theorem channel_endpoint (q n E r g μ : ℝ) (hq : 0 ≤ q) (he : 0 ≤ E)
    (hr : 0 ≤ r) (hn : 0 ≤ n) (h : r^2=n^2+q*E) (hm : 0 ≤ μ)
    (hreg : g*q ≤ 2*n*μ) (hp : 0 < q) :
    -g*n ≤ μ*E-g*r := by
  have hl := (root_excess q n E r hq he hr hn h).1
  apply le_of_mul_le_mul_left _ hp
  linarith [mul_le_mul_of_nonneg_right hreg (sub_nonneg.mpr hl),
    mul_nonneg hm (sq_nonneg (r-n)),congrArg (fun t => μ*t) h]

theorem channel_square (q n E r g μ : ℝ) (hp : 0 < q) (hm : 0 < μ)
    (h : r^2=n^2+q*E) :
    -(q*g^2/(4*μ))-μ*n^2/q ≤ μ*E-g*r := by
  have e : μ*E-g*r+(q*g^2/(4*μ))+μ*n^2/q=(2*μ*r-q*g)^2/(4*μ*q) := by
    field_simp
    nlinarith [congrArg (fun t => 4*μ^2*t) h]
  linarith [show 0 ≤ (2*μ*r-q*g)^2/(4*μ*q) by positivity]

theorem channel_uniform (q n E r g μ : ℝ) (hq : 0 ≤ q) (he : 0 ≤ E)
    (hr : 0 ≤ r) (hn : 0 ≤ n) (h : r^2=n^2+q*E) (hm : 0 < μ) :
    -g*n-q*g^2/(4*μ) ≤ μ*E-g*r := by
  rcases hq.eq_or_lt with h0|hp
  · rw [← h0] at h ⊢
    have e : r=n := by nlinarith
    rw [e,zero_mul,zero_div]; nlinarith [mul_nonneg hm.le he]
  have t := (root_excess q n E r hq he hr hn h).2
  have sq : 0 ≤ (2*μ*(r-n)-q*g)^2/(4*μ*q) := by positivity
  have eq : (2*μ*(r-n)-q*g)^2/(4*μ*q) =
      μ*(r-n)^2/q-g*(r-n)+q*g^2/(4*μ) := by field_simp; ring
  have hl : μ*(r-n)^2/q ≤ μ*E := (div_le_iff₀ hp).mpr (by
    linarith [mul_le_mul_of_nonneg_left t hm.le])
  linarith

theorem cancel_theta_loss (Z l g A q : ℝ) (hz : Z ≠ 0) (ha : A ≠ 0) :
    q*(Z*l*g)^2/(4*(Z^2*A))=q*l^2*g^2/(4*A) := by field_simp

theorem cancel_gamma_loss (Z l g H q : ℝ) (hz : Z ≠ 0) (hl : l ≠ 0) (hh : H ≠ 0) :
    q*(Z*l*g)^2/(4*((Z*l)^2*H))=q*g^2/(4*H) := by field_simp

theorem affine_inverse (c d : ℝ) (hc : c ≠ 0) (hs : c+d ≠ 0) :
    1/(c+d) = 1/c-d/c^2+d^2/(c^2*(c+d)) := by field_simp; ring

theorem affine_sqrt (a b : ℝ) (ha : a ≠ 0) (hs : a+b ≠ 0) :
    b=a+(b^2-a^2)/(2*a)-(b^2-a^2)^2/(2*a*(a+b)^2) := by field_simp; ring

theorem unscale_inner (x R I : ℝ) (hx : 0 < x) (hR : 0 < R)
    (h : 27/10000000 ≤ R*I/x) :
    27/10000000*min x 1/R ≤ I := by
  apply (div_le_iff₀ hR).mpr
  linarith [(le_div_iff₀ hx).mp h,min_le_left x (1:ℝ)]

theorem sign_condition (Z k : ℝ) (hz : -1 < Z) (hk : 0 ≤ k) (hu : k ≤ 1) :
    0 < 1+k*Z := by
  rcases hk.eq_or_lt with h|h
  · rw [← h]; norm_num
  nlinarith

theorem sign_counterexample : (1:ℝ)+2*(-3/4)<0 := by norm_num

end Bulk
