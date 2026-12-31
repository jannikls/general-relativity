import Mathlib

/- Algebraic certificates for the two radial gauges.  Variables for jets are
   independent scalars. No interval computation is postulated as a theorem. -/
namespace KN
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 800000

section Geometry
def cubic (k b x : ℝ) : ℝ := x^3 - b*x - 2*k
def optical (k b x : ℝ) : ℝ := k*x^2 + 2*b*x + 4*b - 4*k + 4 + 8/x

theorem cubic_comparison (u v b k : ℝ) : u*(v^3-b*v-2*k)-v*(u^3-b*u-2*k) = (v-u)*(u*v*(u+v)+2*k) := by ring
theorem cubic_sign {k b u v : ℝ} (hk : 0 < k) (hu : 0 < u) (hv : 0 < v)
    (h : cubic k b u = 0) : cubic k b v < 0 ↔ v < u := by
  have e := cubic_comparison u v b k
  unfold cubic at *
  rw [h, mul_zero, sub_zero] at e
  have hp : 0 < u*v*(u+v)+2*k := by positivity
  constructor
  · intro hn
    by_contra! hle
    exact (mul_neg_of_pos_of_neg hu hn).not_ge (e.symm ▸ mul_nonneg (sub_nonneg.mpr hle) hp.le)
  · intro hlt
    by_contra! hn
    exact (mul_neg_of_neg_of_pos (sub_neg.mpr hlt) hp).not_ge (e ▸ mul_nonneg hu.le hn)

theorem root_unique {k b u v : ℝ} (hk : 0 < k) (hu : 0 < u) (hv : 0 < v)
    (h : cubic k b u = 0) (g : cubic k b v = 0) : v = u := by
  apply le_antisymm
  · by_contra! c
    have := (cubic_sign hk hv hu g).mpr c
    linarith
  · by_contra! c
    have := (cubic_sign hk hu hv h).mpr c
    linarith

theorem positive_root {k : ℝ} (hk : 0 < k) (b : ℝ) : ∃ u, 0 < u ∧ cubic k b u = 0 := by
  let R := |b| + 2*k + 2
  have hb : b+2*k+1 < R := by dsimp [R]; linarith [le_abs_self b]
  have hr : 1 < R := by dsimp [R]; linarith [abs_nonneg b]
  have hr2 : b+2*k < R^2 := by nlinarith
  have hp : 0 < cubic k b R := by
    unfold cubic
    nlinarith [mul_pos (sub_pos.mpr hr2) (show 0 < R by linarith)]
  have hn : cubic k b 0 < 0 := by unfold cubic; linarith
  obtain ⟨u, hmem, hu⟩ := intermediate_value_Icc (show 0 ≤ R by linarith)
    (show ContinuousOn (cubic k b) (Set.Icc 0 R) by unfold cubic; fun_prop)
    (show (0:ℝ) ∈ Set.Icc (cubic k b 0) (cubic k b R) from ⟨hn.le,hp.le⟩)
  exact ⟨u, lt_of_le_of_ne hmem.1 (by intro h; rw [← h] at hu; linarith), hu⟩

theorem photon_dictionary (k b u : ℝ) (hu : u ≠ 0) :
    k*(2/u)^3 + b*(2/u)^2 - 4 = -4*cubic k b u/u^3 := by
  unfold cubic
  field_simp
  ring

theorem horizon_evaluation (s D t : ℝ) : s^3-(1+D+s^2-t)*s-2*s^2 = -s*(1+D+2*s-t) := by ring
theorem horizon_test {s D t u : ℝ} (hs : 0 < s) (hu : 0 < u)
    (h : cubic (s^2) (1+D+s^2-t) u = 0) : s < u ↔ t < 1+D+2*s := by
  rw [← cubic_sign (sq_pos_of_pos hs) hu hs h]
  unfold cubic
  rw [horizon_evaluation]
  constructor
  · intro hn
    by_contra! ht
    exact hn.not_ge (mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith))
  · intro ht
    exact mul_neg_of_neg_of_pos (by linarith) (by linarith)

theorem signed_frequency {a m w d : ℝ} (hd : 0 < d) (hw : w ≠ 0) :
    a*m/w < d ↔ 0 < w*(w-m*a/d) := by
  have e : w*(w-m*a/d) = w^2/d*(d-a*m/w) := by field_simp
  rw [e, mul_pos_iff_of_pos_left (div_pos (sq_pos_of_ne_zero hw) hd), sub_pos]

theorem exact_threshold {s D a m w u : ℝ} (hs : 0 < s) (hu : 0 < u) (hw : w ≠ 0)
    (hd : 0 < 1+D+2*s) (h : cubic (s^2) (1+D+s^2-a*m/w) u = 0) :
    s < u ↔ 0 < w*(w-m*a/(1+D+2*s)) :=
  (horizon_test hs hu h).trans (signed_frequency hd hw)

theorem threshold_contact {s D u : ℝ} (hs : 0 < s) (hu : 0 < u)
    (h : cubic (s^2) (1+D+s^2-(1+D+2*s)) u = 0) : u = s := by
  apply root_unique (sq_pos_of_pos hs) hs hu _ h
  unfold cubic
  ring

theorem optical_remainder {x r k b : ℝ} (hx : 0 < x) (hr : 0 < r)
    (h : k*r^3+b*r^2=4) :
    optical k b x - optical k b r = (x-r)^2*(k+8/(x*r^2)) := by
  unfold optical
  field_simp
  linear_combination 2*x*(x-r)*h

theorem optical_min {x r k b : ℝ} (hx : 0 < x) (hr : 0 < r) (hk : 0 < k)
    (h : k*r^3+b*r^2=4) (hne : x ≠ r) : optical k b r < optical k b x := by
  rw [← sub_pos, optical_remainder hx hr h]
  exact mul_pos (sq_pos_of_ne_zero (sub_ne_zero.mpr hne)) (by positivity)

theorem level_at_root {r k b : ℝ} (hr : 0 < r) (h : k*r^3+b*r^2=4) :
    optical k b r = (r+2)^2*((2/r)^2-k) := by
  unfold optical
  field_simp
  linear_combination (2*r+4)*h

theorem nonexterior_level {s r b : ℝ} (hs : 0 < s) (hr : 0 < r)
    (h : s^2*r^3+b*r^2=4) (hu : 2/r ≤ s) : optical (s^2) b r ≤ 0 := by
  rw [level_at_root hr h]
  exact mul_nonpos_of_nonneg_of_nonpos (sq_nonneg _) (by nlinarith [show 0 < 2/r by positivity])

theorem polar_difference (m a v : ℝ) : (m-a*v)^2-v*(m-a)^2 = (1-v)*(m^2-v*a^2) := by ring
theorem square_gap (m a : ℝ) : (m-a)^2-m^2/4 = 3*(m-2*a)^2/4+m*a-2*a^2 := by ring
theorem angular_gap {m a : ℝ} (h : 2*a^2 ≤ m*a) : m^2/4 ≤ (m-a)^2 := by
  nlinarith [square_gap m a, sq_nonneg (m-2*a)]
theorem signed_barrier {K p m w a : ℝ} (hp : p ≤ 0) (ha : 2*a^2 ≤ m*a)
    (hK : (m-a)^2 ≤ K) : w^2*p-K ≤ -(m^2/4) := by
  linarith [angular_gap ha,mul_nonpos_of_nonneg_of_nonpos (sq_nonneg w) hp]
theorem excludes_trapping {K p m w : ℝ} (hm : m ≠ 0)
    (h : w^2*p-K ≤ -(m^2/4)) : K ≠ w^2*p := by
  intro e
  nlinarith [sq_pos_of_ne_zero hm]
theorem gap_level_equivalence {z R w E L phi : ℝ} (hR : 0 < R) (hz : 0 < z)
    (he : R*E=z*(w^2*phi-L)) : 0 < E ↔ L < w^2*phi := by
  rw [← mul_pos_iff_of_pos_left hR, he, mul_pos_iff_of_pos_left hz, sub_pos]
theorem level_factor (k b x L : ℝ) : (x+2)*(k*x^2+(2*b-2*k)*x+4)-x*L = k*x^3+2*b*x^2+(4*b-4*k+4-L)*x+8 := by ring
theorem schwarzschild_level (w : ℝ) : (1+2)*(1+4+4)*w^2-27*w^2 = 0 := by ring
theorem subextremal_spin (s a : ℝ) : (1+s)^2+a^2-2*a^2 = 1-a^2+2*s+s^2 := by ring
end Geometry


section Current
theorem current_jet (u v p dp f df g dg ddg H : ℝ) :
    df*(v^2+p*u^2)+f*(2*v*(H-p*u)+dp*u^2+2*p*u*v)+dg*v*u+
    g*((H-p*u)*u+v^2)-ddg*u^2/2-dg*u*v =
    H*(2*f*v+g*u)+(df+g)*v^2+(f*dp+(df-g)*p-ddg/2)*u^2 := by ring

theorem flux_jet (u v r s p h k : ℝ) : (k-p*v)*u+s*r-(h-p*u)*v-r*s = k*u-h*v := by ring
theorem outgoing_right (u v w : ℝ) : (w*u)*u-(-w*v)*v = w*(u^2+v^2) := by ring
theorem outgoing_left (u v w : ℝ) : (-w*u)*u-(w*v)*v = -w*(u^2+v^2) := by ring
theorem outgoing_current (u v w f : ℝ) : f*((w*u)^2+(w*v)^2+w^2*(u^2+v^2)) = 2*f*w^2*(u^2+v^2) := by ring
theorem two_end_flux (A B w : ℝ) : w*A-(-w*B) = w*(A+B) := by ring
theorem flux_cs (a b u v : ℝ) : (a^2+b^2)*(u^2+v^2)-(a*v-b*u)^2 = (a*u+b*v)^2 := by ring
theorem flux_integrand (a b u v : ℝ) : (a*v-b*u)^2 ≤ (a^2+b^2)*(u^2+v^2) := by
  nlinarith [flux_cs a b u v,sq_nonneg (a*u+b*v)]
theorem signed_flux_control {A B w F : ℝ} (ha : 0 ≤ A) (hb : 0 ≤ B)
    (h : w*A-(-w*B)=F) : |w| *(A+B)=|F| := by
  rw [← h,two_end_flux,abs_mul,abs_of_nonneg (add_nonneg ha hb)]
theorem endpoint_bound {A B f g t w : ℝ} (ha : 0 ≤ A) (hb : 0 ≤ B)
    (hf : f ≤ 2*t) (hg : -g ≤ 2*t) :
    2*f*w^2*A-2*g*w^2*B ≤ 4*t*w^2*(A+B) := by
  have a := mul_le_mul_of_nonneg_right hf (mul_nonneg (sq_nonneg w) ha)
  have b := mul_le_mul_of_nonneg_right hg (mul_nonneg (sq_nonneg w) hb)
  linarith
theorem traced_current {A B f g t w F : ℝ} (ha : 0 ≤ A) (hb : 0 ≤ B)
    (hf : f ≤ 2*t) (hg : -g ≤ 2*t) (h : w*A-(-w*B)=F) :
    2*f*w^2*A-2*g*w^2*B ≤ 4*t*|w| *|F| := by
  rw [← signed_flux_control ha hb h]
  convert endpoint_bound (w:=w) ha hb hf hg using 1
  rw [show 4*t*|w| *(|w| *(A+B)) = 4*t*|w|^2*(A+B) by ring, sq_abs]
theorem coulomb_endpoint {w j o : ℝ} (hw : 0 < w) :
    w*(1+j*o/w)=w+j*o := by field_simp
theorem coulomb_loss {w j o : ℝ} (hw : 0 < w) (hj : 0 ≤ j) (ho : o ≤ 1) :
    w*(1+j*o/w) ≤ w+j := by
  rw [coulomb_endpoint hw]
  nlinarith
theorem redshift_square (s x D : ℝ) : s^2*x^2+2*(1+D)*x+4-2*(1+D+2*s)*x = (s*x-2)^2 := by ring
theorem redshift_max (s x D : ℝ) : 2*(1+D+2*s)*x ≤ s^2*x^2+2*(1+D)*x+4 := by
  nlinarith [redshift_square s x D,sq_nonneg (s*x-2)]
theorem coulomb_cancellation (p d A B : ℝ) (hp : p*(A+B)=B) :
    -B*d+p*d*(A+B)=0 := by linear_combination d*hp
theorem tau_derivative (p r dr : ℝ) : -(r-1)*p*(1-p)*(r-1)+p*dr+(p*(r-1))^2 = p*dr+(2*p^2-p)*(r-1)^2 := by ring
theorem concave_chord (a b c p : ℝ) : a+b*p-c*p^2-((1-p)*a+p*(a+b-c)) = c*p*(1-p) := by ring
theorem concave_endpoints {a b c p L : ℝ} (h0 : L ≤ a) (h1 : L ≤ a+b-c)
    (hp : 0 ≤ p) (hq : p ≤ 1) (hc : 0 ≤ c) : L ≤ a+b*p-c*p^2 := by
  have hc' := mul_nonneg (mul_nonneg hc hp) (sub_nonneg.mpr hq)
  linarith [concave_chord a b c p, mul_le_mul_of_nonneg_left h0 (sub_nonneg.mpr hq),
    mul_le_mul_of_nonneg_left h1 hp]
theorem envelope_valid (g p t : ℝ) : -(max g 0)*p^2*t^2 ≤ -g*p^2*t^2 :=
  mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
    (neg_le_neg (le_max_left g 0)) (sq_nonneg p)) (sq_nonneg t)
theorem young_identity (c x y : ℝ) : c^2*x^2+y^2-2*c*x*y = (c*x-y)^2 := by ring
theorem weighted_absorption {I N C : ℝ} (h : I ≤ C*N)
    (hc : C^2 ≤ I) : I ≤ N^2 := by
  nlinarith [sq_nonneg (C-N)]
theorem quadratic_closure {I H a b : ℝ} (h : I^2 ≤ a*H*I+b*H^2) :
    I^2 ≤ (a^2+2*b)*H^2 := by nlinarith [sq_nonneg (I-a*H)]
theorem transmission_flux {a b : ℝ} (h : a^2-b^2 = -1) : 1 ≤ b^2 := by nlinarith [sq_nonneg a]
theorem no_outgoing_kernel {w A B : ℝ} (hw : w ≠ 0) (ha : 0 ≤ A) (hb : 0 ≤ B)
    (h : w*A-(-w*B)=0) : A=0 ∧ B=0 := by
  rw [two_end_flux] at h
  have e := (mul_eq_zero.mp h).resolve_left hw
  constructor <;> linarith
end Current

section Compact
theorem lower_radial (k D x : ℝ) : k*x^2+2*(1+D)*x+4-2*(x+2) = k*x^2+2*D*x := by ring
theorem upper_radial (k D x : ℝ) : (x+2)^2-(k*x^2+2*(1+D)*x+4) = (1-k)*x^2+2*(1-D)*x := by ring
theorem compact_n (k D x : ℝ) : k*x^2+2*(1+D)*x+4-k*(x+2)^2 = 2*(1+D-2*k)*x+4*(1-k) := by ring
theorem compact_w (D x : ℝ) : D*x+2-D*(x+2) = 2*(1-D) := by ring
theorem compact_charge (D e w : ℝ) : w+D*(1-w)-(e-1+w) = D*(1-w)+1-e := by ring
theorem rho_upper (k D x : ℝ) : 2*(k*x^2+2*(1+D)*x+4)-(x+2)*(2*k*x+2*(1+D)) = 2*(1+D-2*k)*x+4*(1-D) := by ring
theorem rho_lower (k D x : ℝ) : (x+2)*(2*k*x+2*(1+D))-(k*x^2+2*(1+D)*x+4) = k*x^2+4*k*x+4*D := by ring
theorem rho_jet (a b : ℝ) : 4*a+b-(2*a+b)^2 = (2*a+b)*(1-(2*a+b))+2*a := by ring
theorem liouville_correction (z r dr : ℝ) : z*(1-z)/2+dr/4+(z/2+r/4)^2-r*(z/2+r/4)/2 = z*(2-z)/4+dr/4-r^2/16 := by ring
theorem log_gauge (w v t p r dr : ℝ) : t+r*v/2+(dr/4+r^2/16)*w-r/2*(v+r*w/4)+p*w = t+(p+dr/4-r^2/16)*w := by ring
theorem log_forcing (b H : ℝ) : b^2*(b^3*H)^2 = b^8*H^2 := by ring
theorem radial_partial_fractions (D x : ℝ) :
    (2*D^2*x^3+7*D*x^2+(3-D)^2*x-4*D)+(1+x/4)*(D*x+2)^2 =
    (9*(x+2)/4-4)*(D*x+2)^2+(D-2)*(x+2)*(D*x+2)/2+3*(1-D)*(x+2) := by ring
theorem quadratic_split (k D x a m w : ℝ) : w^2*(k*x^2+2*(1+D)*x+4)-2*a*m*w*x = k*w^2*x^2+(2*(1+D)*w^2-2*a*m*w)*x+4*w^2 := by ring
theorem center_kinetic (z d F l w g : ℝ) : 2*(2*d*F+g*(2*z-1)*l*(1-w))-g*(2*z-1)^2*l*(1-w)/2 = 4*d*F+g*(2*z-1)*l*(1-w)*(2-(2*z-1)/2) := by ring
theorem outer_kinetic {d F Z l h : ℝ} (hd : 0 ≤ d) (hF : 1 ≤ F) (hz : 0 ≤ Z)
    (hz' : Z ≤ 1) (hl : 0 ≤ l) (hh : 0 ≤ h) :
    4*d ≤ 4*d*F+Z*l*h*(2-Z/2)/32 := by
  have h2 : 0 ≤ 2-Z/2 := by linarith
  nlinarith [show 0 ≤ Z*l*h*(2-Z/2) by positivity]
theorem inner_kinetic {d F L : ℝ} (hd : 1/2 ≤ d) (hF : 1 ≤ F) (hL : -5/2 ≤ L) :
    3*d ≤ 4*d*F+L/32 := by nlinarith
theorem drift_operator (A a da G Gp Gpp : ℝ) : (Gpp+a*Gp+da*G)+A*(Gp+a*G) = Gpp+(A+a)*Gp+(da+A*a)*G := by ring
theorem derivative_split (z c dz dc r f H : ℝ) : f*(r*z*c-(dz*c+z*dc))+H*z*c = (f*(r*z-dz)+H*z)*c-f*z*dc := by ring
theorem charge_split (Z F t g v w H b : ℝ) : (Z*F*t-g*Z^2*v/2+H)*b-Z*F*w = Z*((F*t-g*Z*v/2)*b-F*w)+H*b := by ring
theorem mixed_square (a b : ℝ) : a^2/2-2*a*b+2*b^2 = (a-2*b)^2/2 := by ring
theorem mixed_payment (a b : ℝ) : 2*a*b ≤ a^2/2+2*b^2 := by
  nlinarith [mixed_square a b, sq_nonneg (a-2*b)]
theorem charge_envelope {p L Z : ℝ} (hl : 0 ≤ L) (hz : 0 ≤ Z)
    (h : p^2 ≤ 4+L^2+4*L*Z+Z^2) : |p| ≤ 2+2*L+Z := by
  nlinarith [sq_abs p,abs_nonneg p,sq_nonneg L]
theorem angular_tail {j w L : ℝ} (hw : 0 ≤ w) (hl : 128*(1+w) ≤ L)
    (h : j^2-4-(2*j+4)*w ≤ L^2) : j ≤ 2*L := by
  by_contra! e
  nlinarith [mul_pos (sub_pos.mpr e) (show 0 < j+2*L-2*w by linarith)]
theorem box_implication {mu g Z a b L : ℝ} 
    (test : 1/16 ≤ mu-4*g*Z^2-a-b) :
    L^2/16 ≤ mu*L^2-4*g*Z^2*L^2-(a+b)*L^2 := by
  linarith [mul_le_mul_of_nonneg_right test (sq_nonneg L)]
theorem upper_bump (z : ℝ) : z*(1-z) ≤ 1/4 := by nlinarith [sq_nonneg (2*z-1)]
theorem small_charge (D x : ℝ) : (D*x+2)^2-8*D*x = (D*x-2)^2 := by ring
end Compact


section Tail
theorem charge_repair (D e w : ℝ) : 4*(w+D*(1-w))/3-(e-1+w) = (4/3-e)*w+(4*D/3+1-e)*(1-w) := by ring
theorem charge_repaired_bound {D e w : ℝ} (he : e ≤ 4/3) (hd : e-1 ≤ 4*D/3)
    (hw : 0 ≤ w) (hw' : w ≤ 1) : e-1+w ≤ 4*(w+D*(1-w))/3 := by
  rw [← sub_nonneg,charge_repair]
  exact add_nonneg (mul_nonneg (by linarith) hw) (mul_nonneg (by linarith) (by linarith))
theorem log_turn_tangent (a b c x y : ℝ) : (x-y)*(2*a*x+b)-(a*x^2+b*x+c) = a*(x-y)^2-(a*y^2+b*y+c) := by ring
theorem reciprocal_tangent (x y : ℝ) : x*(x+2)*(y+2)-2*(x-y)*(y+2)-y*(x+2)^2 = 2*(x-y)^2 := by ring
def P (k b L x : ℝ) := k*x^2+b*x+4-L*x/(x+2)
theorem barrier_identity {x y : ℝ} (k b L : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (x-y)*(2*k*x+b-2*L/(x+2)^2)-P k b L x =
    -P k b L y+(k+2*L/((x+2)^2*(y+2)))*(x-y)^2 := by
  unfold P
  field_simp
  ring
theorem barrier_drift {x y k b L d : ℝ} (hx : 0 < x) (hy : 0 < y) (hk : 0 ≤ k)
    (hl : 0 ≤ L) (hp : P k b L y ≤ -d) :
    d ≤ (x-y)*(2*k*x+b-2*L/(x+2)^2)-P k b L x := by
  rw [barrier_identity k b L hx hy]
  exact le_add_of_le_of_nonneg (by linarith) (by positivity)
theorem barrier_profile (F r : ℝ) : 2*F*(-1/2+3*r/2)+F = 3*F*r := by ring
theorem barrier_jet (F r : ℝ) : F*(1-r)+F*(-1/2+3*r/2)+F*r = F*(1/2+3*r/2) := by ring
theorem barrier_second (F r : ℝ) : F/8+27*F*r/8 = F*(1+27*r)/8 := by ring
theorem barrier_bulk (F r w p q e de : ℝ) : F*(1-r)*(w^2*q+de)-F*(w^2*p+e)-F*(1+27*r)/16 = F*(w^2*((1-r)*q-p)+(1-r)*de-e-(1+27*r)/16) := by ring
theorem barrier_positive {F d w J E : ℝ} (hf : 0 ≤ F) (hj : d ≤ J)
    (he : -(d*w^2/2) ≤ E) : F*d*w^2/2 ≤ F*(w^2*J+E) := by
  have g : d*w^2/2 ≤ w^2*J+E := by linarith [mul_le_mul_of_nonneg_left hj (sq_nonneg w)]
  linarith [mul_le_mul_of_nonneg_left g hf]
theorem barrier_witness_cap {k L x y b d : ℝ}
    (hk : 0 ≤ k) (hl : 0 ≤ L) (hy : 0 < y) (hyx : y ≤ x)
    (he : k*x+b+4/x-L/(x+2) ≤ -2*d) (hc : 4/y ≤ d) :
    k*y+b+4/y-L/(y+2) ≤ -d := by
  have hx : 0 < x := by linarith
  have hL := div_le_div_of_nonneg_left hl (show 0 < y+2 by linarith)
    (show y+2 ≤ x+2 by linarith)
  linarith [mul_le_mul_of_nonneg_left hyx hk,show 0 < 4/x by positivity]
theorem energy_drift (v p dp f t : ℝ) : (t*p+f*dp)*v^2 = t*p*v^2+f*dp*v^2 := by ring
theorem monotone_energy {Pz f q W t : ℝ} (hf : 0 ≤ f)
    (ht : t*Pz=W*Pz+f*|q|) : W*Pz ≤ t*Pz+f*q := by
  linarith [mul_le_mul_of_nonneg_left (neg_le_abs q) hf]
theorem positive_gap {d w E e : ℝ} (hw : 0 < w) (hd : 8 ≤ d*w)
    (hE : d*w^2 ≤ E) (he : |e| ≤ 4*w) : d*w^2/2 ≤ E-e := by
  nlinarith [le_abs_self e,mul_le_mul_of_nonneg_right hd hw.le]
theorem escape_scale {w j : ℝ} (hw : 1 ≤ w) (h : j^2-4-(2*j+4)*w-6*j*w ≤ 27*w^2) :
    j ≤ 12*w := by
  by_contra! h'
  nlinarith [mul_pos (sub_pos.mpr h') (show 0 < j+4*w by linarith)]
theorem positive_kinetic {F r : ℝ} (hf : 0 < F) (hr : 0 < r) : 0 < 3*F*r := by positivity
theorem mid_tail_kinetic (a F : ℝ) : -a*F+F = F*(1-a) := by ring
theorem mid_tail_drift (A B C a E dE : ℝ) : 2*A+B+dE-(1+a)*(A+B+C+E)-a^2/2 = (1-a)*A-a*B-(1+a)*C+dE-(1+a)*E-a^2/2 := by ring
theorem mid_flat_drift {A C E dE eta : ℝ} (ha : 0 ≤ A) (hc : C ≤ -eta)
    (he : E ≤ eta/4) (hd : -eta/4 ≤ dE) :
    eta/2 ≤ A-C+dE-E := by linarith
theorem mid_falling_drift {A B C E dE H : ℝ} (hab : H ≤ A-B)
    (hc : 3*C/2+3*E/2-dE+1/8 ≤ H/4) : H/4 ≤ (A-B)/2-3*C/2+dE-3*E/2-1/8 := by linarith
theorem join_gain (g w : ℝ) : -(-g/2)*w^2/2 = g*w^2/4 := by ring
theorem join_nonnegative {g : ℝ} (hg : 0 ≤ g) (w : ℝ) : 0 ≤ -(-g/2)*w^2/2 := by
  rw [join_gain]
  positivity
theorem weak_energy_jet (P C v w F : ℝ) : 2*v*(F-P*w)+2*C*w*v = 2*F*v+2*(C-P)*w*v := by ring
theorem weak_control {a : ℝ} (ha : 1/64 ≤ a) (v w : ℝ) :
    2*|w*v| ≤ 8*(v^2+a*w^2) := by
  rw [abs_mul]
  nlinarith [sq_abs v,sq_abs w,sq_nonneg (8*|v|-|w|),
    mul_le_mul_of_nonneg_right ha (sq_nonneg w)]
theorem weak_absorb {E D S : ℝ} (hd : D ≤ E/4+S) :
    D-E/2 ≤ S-E/4 := by linarith
theorem right_comparison {A B : ℝ} (h : 2*|B| ≤ A) : (A+|B|)/3 ≤ A+B := by
  linarith [neg_le_abs B]
theorem right_positive {A B : ℝ} (h : 0 ≤ B) : A+|B|=A+B := by rw [abs_of_nonneg h]
theorem upper_cut (A B : ℝ) (h : A=2*B) : A+B=3*B := by linarith
theorem wkb_connection (r dr w v H P : ℝ) : H-P*w+dr*w+r*v-r*(v+r*w) = H-P*w+(dr-r^2)*w := by ring
theorem wkb_energy (r dr w v H P : ℝ) :
    2*(v+r*w)*(H-P*w+dr*w+r*v)-2*r*(v+r*w)^2+2*r*P*w^2+2*P*w*v =
    2*(v+r*w)*(H+(dr-r^2)*w) := by ring
theorem wkb_remainder (h k : ℝ) : (k-h^2)/4-(h/4)^2 = k/4-5*h^2/16 := by ring
theorem wkb_source (V H B : ℝ) : V^2+B^2*H^2-2*B*H*V = (V-B*H)^2 := by ring
theorem growth_rate {A B : ℝ} (ha : 0 ≤ A) : A+B ≤ 2*A+B := by linarith
theorem log_to_normal (a b c : ℝ) : 2*(a^2+(b*c)^2)-(a+b*c)^2 = (a-b*c)^2 := by ring
theorem absorption_trace {I S B C : ℝ} (hc : 0 ≤ C) (h : I^2 ≤ C*(B+S^2))
    (hf : B ≤ S*I) : I^2 ≤ (C^2+2*C)*S^2 := by
  apply quadratic_closure (a:=C) (b:=C)
  linarith [mul_le_mul_of_nonneg_left hf hc]
end Tail
end
end KN


namespace KN
noncomputable section
set_option autoImplicit false
set_option maxHeartbeats 800000
theorem super_spin {a w m D : ℝ} (hd : 0 < D) (hs : 2*a^2 ≤ D)
    (h : w*(w-m*a/D) ≤ 0) : 2*(a*w)^2 ≤ m*(a*w) := by
  have e : D*(w*(w-m*a/D)) = D*w^2-m*(a*w) := by field_simp
  linarith [mul_nonpos_of_nonneg_of_nonpos hd.le h,mul_le_mul_of_nonneg_right hs (sq_nonneg w)]

theorem excluded_level {s r b a m w K D : ℝ} (hs : 0 < s) (hr : 0 < r)
    (h : s^2*r^3+b*r^2=4) (hu : 2/r ≤ s) (hd : 0 < D) (hs2 : 2*a^2 ≤ D)
    (hw : w*(w-m*a/D) ≤ 0) (hm : m ≠ 0) (hK : (m-a*w)^2 ≤ K) :
    K ≠ w^2*optical (s^2) b r :=
  excludes_trapping hm (signed_barrier (nonexterior_level hs hr h hu) (super_spin hd hs2 hw) hK)

theorem weighted_log_current {E V W Q : ℝ} (hw : 0 ≤ W)
    (h : V ≤ E/4+Q) : W*V-W*E/2 ≤ W*Q-W*E/4 := by
  linarith [mul_le_mul_of_nonneg_left h hw]
theorem left_propagator {E dE r q w : ℝ} (hw : 0 ≤ w)
    (h : dE ≤ r*E+q) : (r+1)*w*E-w*dE ≥ w*E-w*q := by
  linarith [mul_le_mul_of_nonneg_left h hw]
theorem right_propagator {E dE r q w : ℝ} (hw : 0 ≤ w)
    (h : -r*E-q ≤ dE) : (r+1)*w*E+w*dE ≥ w*E-w*q := by
  linarith [mul_le_mul_of_nonneg_left h hw]
theorem square_trace_absorb {E N F C : ℝ} (hc : 0 ≤ C)
    (hE : E^2 ≤ C*(F+N^2)) (hF : F ≤ N*E) (hn : 0 ≤ N) :
    E ≤ (C+1)*N := by
  have hb := absorption_trace hc hE hF
  have hh : 0 ≤ (C+1)*N := by positivity
  nlinarith [sq_nonneg N]
theorem barrier_cutoff_bound {x y k : ℝ} (hx : 0 < x) (hy : 0 < y)
    (hk : 0 ≤ k) : 0 < 3*y/x + k := by positivity
theorem trial_expansion (A m b c a d l t s w : ℝ) : A+m*(l*a*w+3*(a*w)^2/5)+b*(c+d*a*w)+t*a*w-s*w^2 = (A+b*c)+a*(m*l+b*d+t)*w+(3*m*a^2/5-s)*w^2 := by ring
theorem trial_factor {A B C r : ℝ} (h : A+B*r+C*r^2=0) (w : ℝ) :
    r*(A+B*w+C*w^2) = (w-r)*(C*r*w-A) := by linear_combination w*h
theorem trial_obstruction {A B C r w : ℝ} (hA : 0 < A) (hC : C < 0)
    (hr : 0 < r) (h : A+B*r+C*r^2=0) (hw : r < w) :
    A+B*w+C*w^2 < 0 := by
  have hn : C*r*w < 0 := mul_neg_of_neg_of_pos (mul_neg_of_neg_of_pos hC hr) (by linarith)
  by_contra! hbad
  have hg := mul_nonneg hr.le hbad
  rw [trial_factor h] at hg
  exact (mul_neg_of_pos_of_neg (sub_pos.mpr hw) (sub_neg.mpr (lt_trans hn hA))).not_ge hg
theorem two_zero_obstruction {f E : ℝ → ℝ} {a b : ℝ} (hab : a < b)
    (ha : E a = 0) (hb : E b = 0) : ¬ StrictMono (fun x => f x * E x) := by
  intro h
  have ht := h hab
  simp [ha,hb] at ht
theorem exact_passing {f E : ℝ → ℝ} (h : StrictMono (fun x => f x * E x))
    {a b : ℝ} (ha : E a = 0) (hb : E b = 0) : a=b := by
  apply h.injective
  simp [ha,hb]
end
end KN


namespace KN
set_option autoImplicit false
set_option maxHeartbeats 800000
/-- Uniform absorption at a box, with the linear and constant losses
    collected before applying the angular lower bound. -/
theorem angular_box_closure {a b μ r L w C : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hw : 0 ≤ w) (hl : 1+w ≤ r*L) (hL : 0 ≤ L)
    (test : 1/16 ≤ μ-a*r^2-b*r)
    (estimate : μ*L^2-a*(1+w)^2-b*(1+w)*L ≤ C) :
    L^2/16 ≤ C := by
  have one : (1+w)^2 ≤ (r*L)^2 := by gcongr
  have two := mul_le_mul_of_nonneg_left one ha
  have three := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hl hb) hL
  linarith [mul_le_mul_of_nonneg_right test (sq_nonneg L)]

/-- Both quadratic payments share one positive gain. -/
theorem shared_gain {G A B s t : ℝ} (hg : 0 ≤ G)
    (ha : s^2 ≤ 2*G*A) (hb : t^2 ≤ 2*G*B)
    (ha0 : 0 ≤ A) (hb0 : 0 ≤ B) : s+t ≤ G+A+B := by
  have hs : s ≤ G/2+A := by
    by_contra! h
    nlinarith [sq_nonneg (G/2-A),mul_pos (sub_pos.mpr h) (show 0 < s+(G/2+A) by linarith)]
  have ht : t ≤ G/2+B := by
    by_contra! h
    nlinarith [sq_nonneg (G/2-B),mul_pos (sub_pos.mpr h) (show 0 < t+(G/2+B) by linarith)]
  linarith

theorem extreme_weight_transfer {x R χ X t A B : ℝ} (hR : 0 < R)
    (ha : 0 ≤ A) (hden : 0 < A+B*χ) (hχ : x=χ*R)
    (hle : χ ≤ X) (h : t*(A+B*χ)=A+B*X) : t*x/R ≤ X := by
  rw [hχ,← mul_assoc,mul_div_cancel_right₀ _ hR.ne']
  apply le_of_mul_le_mul_right _ hden
  linarith [congrArg (fun z : ℝ => z*χ) h, mul_le_mul_of_nonneg_left hle ha]

theorem boundary_with_loss {w t j o L N E F : ℝ} (hw : 0 < w) (hj : 0 ≤ j)
    (ho : o ≤ 1) (hL : w+j ≤ 3*L) (ht : t=1+j*o/w)
    (htrace : L*F ≤ N*E) (hF : 0 ≤ F) :
    w*t*F ≤ 3*N*E := by
  have h := coulomb_loss hw hj ho
  rw [← ht] at h
  linarith [mul_le_mul_of_nonneg_right (le_trans h hL) hF]

theorem log_barrier_from_witness {x y k b L d w error : ℝ}
    (hx : 0 < x) (hy : 0 < y) (hk : 0 ≤ k) (hl : 0 ≤ L)
    (hp : P k b L y ≤ -d) (he : -(d*w^2/2) ≤ error) :
    d*w^2/2 ≤ w^2*((1-y/x)*(x*(2*k*x+b-2*L/(x+2)^2))-P k b L x)+error := by
  rw [← mul_assoc (1-y/x) x, show (1-y/x)*x = x-y by field_simp]
  linarith [mul_le_mul_of_nonneg_left (barrier_drift hx hy hk hl hp) (sq_nonneg w)]

theorem no_absolute_escape {r K w : ℝ} (hr : 0 < r)
    (h : w^2=K/r) : w^2*r-K=0 := by
  rw [h, div_mul_cancel₀ _ hr.ne',sub_self]
end KN

