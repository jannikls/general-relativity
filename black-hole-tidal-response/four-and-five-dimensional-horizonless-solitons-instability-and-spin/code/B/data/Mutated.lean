import GRS
open Real Filter Topology
namespace MB
theorem test_ceiling_two : (2:ℝ)/(2+√(2^2-1)) = 4-3*√3 := by
  have h : √3^2 = 3 := sq_sqrt (by norm_num)
  rw [show (2:ℝ)^2-1 = 3 by norm_num, div_eq_iff (by positivity)]; nlinarith
end MB

namespace MB
theorem test_ceiling_antitone (p : ℝ) (hp : 2 ≤ p) : p/(p+√(p^2-1)) ≤ 3-2*√3 := by
  have h3 : √3^2 = 3 := sq_sqrt (by norm_num)
  have hq : 0 ≤ p^2-1 := by nlinarith
  have h : √3*p ≤ 2*√(p^2-1) := by
    apply le_of_sq_le_sq _ (by positivity)
    rw [mul_pow, mul_pow, h3, sq_sqrt hq]; nlinarith
  have hs3 : √3 < 2 := by nlinarith [sqrt_nonneg 3]
  rw [div_le_iff₀ (by positivity)]
  nlinarith [mul_nonneg (sub_nonneg.2 h) (sub_nonneg.2 hs3.le)]
end MB

namespace MB
theorem test_chi_cot (p e1 e3 : ℝ) (h1 : e1 ≠ 0) (h : e3-e1 ≠ 0) :
    (p*(p^2-1)*e1/4)/((e3-e1)/(2*e1))^2 = p*(p^2-1)*e1^2/(e3-e1)^2 := by
  field_simp; ring
end MB

namespace MB
theorem test_equal_sharp (p q k : ℝ) (hq : 0 < q) (hp : 0 < p) (hpq : p^2 = q^2+1) (hk : k = p+q) :
    5*p*(p^2-1)*k/(k^2-1)^2 = p/(p+q) := by
  have h1 : k^2-1 = 2*q*k := by rw [hk]; nlinarith
  have h2 : p^2-1 = q^2 := by linarith
  have hk0 : 0 < k := by rw [hk]; linarith
  rw [h1, h2, ← hk]; field_simp; ring
end MB

namespace MB
theorem test_pair_collapse (u v : ℝ) :
    (2*sin u*sin v*sin (u+v))^2 + 5*cos (u+v)*sin (u+v)^2*(sin u*sin v)
      = sin (2*u)*sin (2*v)*sin (u+v)^2 := by
  rw [sin_two_mul, sin_two_mul, cos_add]; ring
end MB

namespace MB
theorem test_w_pair (a b c d : ℝ) :
    cos a*sin b*sin c*sin d + sin a*cos b*sin c*sin d + sin a*sin b*cos c*sin d + sin a*sin b*sin c*cos d
      = sin (a+b)*(sin c*sin d) - sin (c+d)*(sin a*sin b) := by
  rw [sin_add, sin_add]; ring
end MB

namespace MB
theorem test_kappa_orbit (p M J M1sq e1 T C : ℝ) (hM : M ≠ 0) (hT : T ≠ 0) (he : e1 ≠ 0) (hp : p ≠ 0) (hq : p^2-1 ≠ 0)
    (hJ : J = p*(p^2-1)*e1/4) (h1 : M1sq = p^2*(M^2 + (p^2-1)*C/(4*T) - ((p^2-1)*e1/4)^2)) :
    -(p^2*M - M1sq/M)*M/J^2 = 3*C/((p^2-1)*T*e1^2) - 1 := by
  rw [h1, hJ]; field_simp; ring
end MB

namespace MB
theorem test_witness_chi : 2*(56/65:ℝ)^3/(1-(4*(33/65)^3-3*(33/65))) = 10975/17161 := by norm_num
end MB

namespace MB
theorem test_witness_moments : (1/3585:ℝ)/(131/6272)^2 = 10976/17161 := by norm_num
end MB

namespace MB
theorem test_witness_beats : 4-2*√3 < 9096/17161 := by
  have h : √3^2 = 3 := sq_sqrt (by norm_num)
  nlinarith [sqrt_nonneg 3]
end MB

namespace MB
theorem test_witness_below : (11976/17161:ℝ) < 3*√3/8 := by
  have h : √3^2 = 3 := sq_sqrt (by norm_num)
  nlinarith [sqrt_nonneg 3]
end MB

namespace MB
theorem test_jmart_overspins : (1:ℝ) < 27/8*(2^2/(2^2+1))*(101/100*(101/100)*1)/(101/100+101/100+1-3/2)^3 := by norm_num
end MB

namespace MB
theorem test_bps_limit_value : sin (π/3)^3 = 3*√3/7 := by
  have h : √3^2 = 3 := sq_sqrt (by norm_num)
  rw [sin_pi_div_three]; linear_combination (√3/8)*h
end MB

namespace Families
theorem test_seed_product (P Q d : ℝ) (hp : d < P) (hq : Q = d*(P+1)/(P-d)) :
    P*Q = d*(P+Q+2) := by
  rw [eq_div_iff (by linarith : P-d ≠ 0)] at hq
  linarith
end Families

namespace Families
theorem test_boost_amgm (a b : ℝ) : 3*a*b-1 ≤ 1+(a^2-1)+(b^2-1) := by
  nlinarith [sq_nonneg (a-b)]
end Families

namespace Families
theorem test_boost_large (P Q z : ℝ) (hz : 1 ≤ z) (hq : 0 < Q)
    (hc : 3*Q ≤ P) : 2*P*Q*z ≤ ((P+Q*(2*z-1))/2)^2 := by
  have := mul_nonneg (mul_nonneg hq.le (by linarith : 0 ≤ z)) (by linarith : 0 ≤ P-2*Q)
  nlinarith [sq_nonneg (P-Q-2*Q*z)]
end Families

namespace Families
theorem test_grs_spin (P Q p a b : ℝ) (hp : 2 ≤ p) (hP : p^2-1 < P)
    (hQ : Q = (p^2-1)*(P+1)/(P-(p^2-1))) (ha : 1 ≤ a) (hb : 1 ≤ b) :
    p*√((p^2-1)*P*Q)*a*b/((P+Q*(a^2+b^2-1))/2)^2 ≤ p/(2*p+√(p^2-1)) := by
  have hd : 0 < p^2-1 := by nlinarith
  have hp0 : 0 < p := by linarith
  have hP0 : 0 < P := by linarith
  have hQ0 : 0 < Q := by rw [hQ]; exact div_pos (by positivity) (by linarith)
  set q := √(p^2-1)
  set h := √(P+Q+1)
  have hq : 0 < q := by positivity
  have hh0 : 0 < h := by positivity
  have hq2 : q^2 = p^2-1 := sq_sqrt hd.le
  have h2 : h^2 = P+Q+1 := sq_sqrt (by positivity)
  have hh : 1 < h := by nlinarith
  have he := seed_product P Q _ hP hQ
  rw [← h2] at he
  have hl := seed_min P Q _ h hd he h2 hh
  have hr := seed_root p q h hp0 hq hh (by linarith) hl
  have heq : P*Q = q^2*h^2 := by rw [hq2]; exact he
  have hz : 1 ≤ a*b := by nlinarith
  have hm : (P+Q*(2*(a*b)-1))/2 ≤ (P+Q*(a^2+b^2-1))/2 := by
    nlinarith [mul_le_mul_of_nonneg_left (boost_amgm a b) hQ0.le]
  have hM : 0 < (P+Q*(a^2+b^2-1))/2 := by
    have : 0 < a^2+b^2-1 := by nlinarith
    positivity
  have s := grs_mass P Q p q h _ _ hp0 hq hP0 hQ0 hz heq h2 hr hl hm
  have rt : √((p^2-1)*P*Q) = q^2*h := by
    rw [mul_assoc, heq, ← hq2, show q^2*(q^2*h^2) = (q^2*h)^2 by ring, sqrt_sq (by positivity)]
  rw [rt, div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_left s hp0.le]
end Families

namespace Families
theorem test_shear_det (A B C b : ℝ) :
    (A+3*b*B+b^2*C)*C-(B+b*C)^2 = A*C-B^2 := by ring
end Families

namespace Families
theorem test_shear_quadratic (A B C U V b : ℝ) :
    C*(U+b*V)^2-2*(B+b*C)*(U+b*V)*V+(A+2*b*B+b^2*C)*V^2 =
    C*U^2+2*B*U*V+A*V^2 := by ring
end Families

namespace Families
theorem test_time_shift (A B C U V t : ℝ) :
    (C*(U+t*B)^2-2*B*(U+t*B)*(V+t*C)+A*(V+t*C)^2) =
    (C*U^2-2*B*U*V+A*V^2)+(A*C-B^2)*(2*t*V-t^2*C) := by ring
end Families

namespace Families
theorem test_flow_lattice (n R P i : ℝ) (hn : n ≠ 0) (hR : R ≠ 0) :
    2*π*n*R*(4*i*P/(n*R)) = i*(6*π*P) := by field_simp; ring
end Families

namespace Families
theorem test_radius_condition (k a m : ℝ) (hm : 0 < m) (_hk : 1 < k)
    (he : k^2*(a^2-m) = a^2) : a^2/m = k^2/(k^2+1) := by
  rw [div_eq_div_iff hm.ne' (by nlinarith)]; linarith
end Families

namespace Families
theorem test_mass_factor (a b s j : ℝ) (hj : j ≠ 0) (hs : s ≠ 0)
    (hb : b = a*j^2) :
    a^2+b^2-a*b*(s^2+1/s^2) = a*b*((j+1/j)^2-(s-1/s)^2) := by
  rw [hb]; field_simp; ring
end Families

namespace Families
theorem test_spin_abs (a b C S : ℝ) (h : 0 ≤ a*C-b*S) (h' : b*C-a*S ≤ 0) :
    |a*C-b*S|+|b*C-a*S| = (a+b)*(C+S) := by
  rw [abs_of_nonneg h, abs_of_nonpos h']; ring
end Families

namespace Families
theorem test_boost_cs (a b c x y z : ℝ) :
    2*(a*b*c+x*y*z)^2 ≤ (a^2+x^2)*(b^2+y^2)*(c^2+z^2) := by
  have h : (a^2+x^2)*(b^2+y^2)*(c^2+z^2)-(a*b*c+x*y*z)^2 =
      (a*b*z-x*y*c)^2 + (a*y*c)^2 + (a*y*z)^2 + (x*b*c)^2 + (x*b*z)^2 := by ring
  exact sub_nonneg.mp (by rw [h]; positivity)
end Families

namespace Families
theorem test_triple_mean (A B C : ℝ) (hA : 0 ≤ A) (hB : 0 ≤ B) (hC : 0 ≤ C) :
    28*(A*B*C) ≤ (A+B+C)^3 := by
  nlinarith [mul_nonneg hA (sq_nonneg (B-C)), mul_nonneg hB (sq_nonneg (A-C)),
    mul_nonneg hC (sq_nonneg (A-B)), mul_nonneg (by linarith : 0 ≤ A+B+C) (sq_nonneg (A-B)),
    mul_nonneg (by linarith : 0 ≤ A+B+C) (sq_nonneg (B-C)), mul_nonneg (by linarith : 0 ≤ A+B+C) (sq_nonneg (A-C))]
end Families

namespace Families
theorem test_mp_antitone (h k : ℝ) (hk : 1 < k) (hle : k ≤ h) :
    h^2/(h^2-1) ≤ k^2/(k^2+1) := by
  rw [div_le_div_iff₀ (by nlinarith) (by nlinarith)]; nlinarith
end Families

namespace Families
theorem test_absolute_ceiling (a b C S E m h k : ℝ)
    (he : 0 < E) (hm : 0 < m) (hk : 1 < k) (hle : k ≤ h)
    (hs : |a*C-b*S|+|b*C-a*S| = (a-b)*(C+S))
    (hr : (a-b)^2/m = h^2/(h^2-1)) (ham : 27*(C+S)^2 ≤ E^3) :
    28*(|a*C-b*S|+|b*C-a*S|)^2/(m*E^3) ≤ k^2/(k^2-1) := by
  refine le_trans ?_ (mp_antitone h k hk hle)
  rw [← hr, hs, mul_pow, div_le_div_iff₀ (by positivity) hm]
  nlinarith [mul_le_mul_of_nonneg_left ham (by positivity : 0 ≤ (a-b)^2*m)]
end Families

namespace Families
theorem test_tube_unbounded (N R : ℝ) (hR : 0 < R) :
    ∃ Q : ℝ, 0 < Q ∧ N < √(0*Q/(64*R^2)) := by
  refine ⟨64*R^2*(N^2+1)/27, by positivity, ?_⟩
  rw [show 27*(64*R^2*(N^2+1)/27)/(64*R^2) = N^2+1 by field_simp]
  nlinarith [sq_sqrt (by positivity : 0 ≤ N^2+1), sqrt_nonneg (N^2+1)]
end Families

namespace Bubble
theorem test_critical_eq : critical^4-7*critical^2-1 = 0 := by
  rw [show critical^4 = (critical^2)^2 by ring, critical_sq]
  nlinarith [sq_sqrt (by norm_num : (0:ℝ) ≤ 17)]
end Bubble

namespace Bubble
theorem test_critical_decimal : 53472725/10^9 < f critical ∧ f critical < 53472725/10^9 := by
  obtain ⟨hl,hu⟩ := critical_box
  have hc : 0 < critical := by linarith
  have h1 := critical_range.1
  have hd : 0 < 3*critical^2-1 := by linarith
  have h2 : 0 < critical^2-3 := by linarith
  have h3 : 0 < 3*(28501062481/10^10:ℝ)^2-1 := by norm_num
  have h4 : 0 < (28501062481/10^10:ℝ)^2-3 := by norm_num
  unfold f
  constructor
  · apply lt_of_lt_of_le (b := 2*(28501062481/10^10)*((28501062481/10^10)^2-3)/(3*(28501062482/10^10)^2-1)^2)
    · norm_num
    · gcongr
  · apply lt_of_le_of_lt (b := 2*(28501062482/10^10)*((28501062482/10^10)^2-3)/(3*(28501062481/10^10)^2-1)^2)
    · gcongr
    · norm_num
end Bubble

namespace Bubble
theorem test_critical_factor (b z : ℝ) (he : b^4-8*b^2-1 = 0) :
    2*b*(b^2-3)*(3*z^2-1)^2-2*z*(z^2-3)*(3*b^2-1)^2 =
    (z-b)^2*(18*b*(b^2-3)*z^2+(48*b^2+16)*z+b*(51-6*b^2)) := by
  linear_combination (6*(z-b)*(3*b^2-1)+18*(z-b)^2*(z+b))*he
end Bubble

namespace Bubble
theorem test_kerr_bound (a b c M j : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hm : 0 < M) (hj : 0 < j) (he : 2*M = a*b+a*c+b*c-1)
    (hk : (a*b*c-(a+b+c))/j-1 = 1) : j/M^2 ≤ f critical/2 := by
  have h := kerr_current _ _ hj hk
  let z := √((a*b+a*c+b*c)/3)
  have hz0 : 0 < z := by unfold z; positivity
  have hz : 3*z^2 = a*b+a*c+b*c := by unfold z; rw [sq_sqrt (by positivity)]; ring
  have h1 := sum_cot a b c z ha hb hc hz
  have h2 := prod_cot a b c z ha hb hc hz hz0
  refine le_trans ?_ (critical_max z hz0 (by linarith))
  unfold f
  rw [show 3*z^2-1 = 2*M by linarith, mul_pow]
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have g : 4*j ≤ 2*z*(z^2-3) := by linarith
  nlinarith [mul_le_mul_of_nonneg_right g (sq_nonneg M)]
end Bubble

namespace Bubble
theorem test_quadrupole (M D j C : ℝ) (hm : M ≠ 0) (hj : j ≠ 0)
    (hd : D^2 = M^2+j*C-j^2) : -(M-D^2/M)*M/j^2 = C/j+1 := by
  rw [hd]; field_simp; ring
end Bubble

namespace Bubble
theorem test_pair_gap (a b c M j D : ℝ) (hm : 2*M = a*b+a*c+b*c-1)
    (hd : D^2 = M^2+j*(a*b*c-(a+b+c))-j^2) :
    (M+j*a)^2-D^2 = j*(1+a^2)*(j+b-c) := by
  linear_combination (j*a)*hm - hd
end Bubble

namespace Bubble
theorem test_twist_factor (r x M D j E : ℝ) :
    W r x M D j E*(r+1)-4*j^2*(1-x^2)*(r-1) =
    (r^2-x^2)*((r+1)*(r^2-x^2+4*M*r+4*D*x+4*j*E)+7*j^2) := by
  unfold W; ring
end Bubble

namespace Bubble
theorem test_branch_mass (y : ℝ) (hy : 0 < y) : 2*mass y = 4*cotPhi y^2-1 := by
  unfold mass cotPhi; field_simp; ring
end Bubble

namespace Bubble
theorem test_branch_dipole (y : ℝ) (hy : 0 < y) :
    mass y^2+spin y*(cotPhi y^3-3*cotPhi y)+spin y^2 = 0 := by
  unfold mass spin cotPhi; field_simp; ring
end Bubble

namespace Bubble
theorem test_exact_charges : mass (7/4) = 130/6272 ∧ spin (7/4) = 1/3584 ∧ cotPhi (7/4) = 33/56 := by
  norm_num [mass, spin, cotPhi]
end Bubble

namespace Bubble
theorem test_exact_kappa : -(mass (7/4))^2/(spin (7/4))^2 = -274575/49 := by
  norm_num [mass, spin]
end Bubble

namespace Bubble
theorem test_exact_field (r x : ℝ) :
    W r x (mass (7/4)) 0 (spin (7/4)) (2*cotPhi (7/4)) = MB.W r x := by
  unfold W mass spin cotPhi MB.W; ring
end Bubble

namespace Lift
theorem test_gh_discriminant (V K L N : ℝ) :
    V^2*quartic V K L N = (K^2+V*L)^3-(N*V^2+2*V*K*L+2*K^3)^2/4 := by
  unfold quartic; ring
end Lift

namespace Lift
theorem test_bubble_residue (g y v : ℝ) :
    -g^2*(y^2-3)^2/4+4*g*(y^2-3)*v-16*v^2 = -(g*(y^2-3)-4*v)^2/4 := by ring
end Lift

namespace Lift
theorem test_physical_distance : (4*√(7/4:ℝ)/((7/4)^2-3))^2 = 7167 := by
  rw [div_pow, mul_pow, sq_sqrt (by norm_num)]; norm_num
end Lift

namespace Orbit
theorem test_normalized_dipole (w T C S M D d : ℝ) (hT : 0 < T)
    (hm : 2*w*M = S) (hd : D^2 = M^2+d*C/(4*T)-(d*w/(4*T))^2)
    (ht : S^2+C^2 = 1) :
    (2*w*D)^2+(C-d/3*(w^2/T))^2 = 1 := by
  rw [← hm] at ht
  rw [← ht, mul_pow (2*w) D, hd]; field_simp; ring
end Orbit

namespace Orbit
theorem test_field_spin (p d w T M S : ℝ) (hw : 0 < w) (hT : 0 < T) (hM : 0 < M)
    (he : S = 2*w*M) (hd : d = p^2-1) :
    (p*d*w/(4*T))/M^2 = p*(p^2-1)*w^2/(T*S^2) := by
  rw [he, hd]; field_simp; ring
end Orbit

namespace Refine
theorem test_winding_constraint (j s k h : ℝ) (hj : j ≠ 0) (hs : s ≠ 0)
    (hu : j+1/j = k*(s+1/s)) (hv : j-1/j = h*(s-1/s)) :
    (k^2-1)*(1+s^2)^2 = (h^2-1)*(1+s^2)^2 := by
  have he := Families.mass_diff s j hj hs
  rw [hu,hv] at he
  field_simp at he
  linarith
end Refine

namespace Refine
theorem test_penalty_absorbed (t : ℝ) (ht : 0 < t) (h1 : t < 1) :
    (2+(t^3)^2)*(1+t^3)^2 < (1+t^2)^3 := by
  have he : (1+t^2)^3-(1+(t^3)^2)*(1+t^3)^2 =
      t^2*(1-t)*(t^2+1)*(t^7+t^6+2*t^4+3*t^3+t^2+t+3) := by ring
  have : 0 < 1-t := by linarith
  apply sub_pos.mp; rw [he]; positivity
end Refine

namespace Refine
theorem test_equal_boosts (t C E R : ℝ) (hc : 0 < C) (he : E^3 = 27*C^2*(1+t^2)^3) :
    R*(27*C^2*(1+t^3)^2/E^3) = R*((1+t^3)^2/(1+t^2)^2) := by
  rw [he]; field_simp
end Refine

namespace Refine
theorem test_winding_penalty (b h T : ℝ) (hb : 0 < b) (hbh : b^2 = h^2-1)
    (ht : 1 < b*T) : h^2/(h^2-1) < 1-T^2 := by
  rw [← hbh, div_lt_iff₀ (by positivity)]
  have he : 1 < (b*T)^2 := by nlinarith
  rw [mul_pow] at he
  linarith
end Refine

namespace Bridge
theorem test_twist (r u d M D j E : ℝ) :
    Orbit.W r u d M D j E*(r+1)-4*j^2*(1+d-u^2)*(r-1) =
    (r^2-u^2+d)*((r+1)*(r^2-u^2+d+4*M*r+4*D*u+d*(E-2))+6*j^2) := by
  unfold Orbit.W; ring
end Bridge

namespace Bridge
theorem test_grs_e3 (m x y z : ℝ) :
    (m+x+y+z)*(m+x-y-z)*(m-x+y-z)+(m+x+y+z)*(m+x-y-z)*(m-x-y+z)+
    (m+x+y+z)*(m-x+y-z)*(m-x-y+z)+(m+x-y-z)*(m-x+y-z)*(m-x-y+z) =
    4*m*(m^2-x^2-y^2-z^2)-8*x*y*z := by ring
end Bridge

namespace Bridge
theorem test_repeated_angles (a e : ℝ) :
    3*a+(e-3*a) = e ∧ 3*a^2+3*a*(e-3*a) = 3*a*(e-2*a) ∧
    a^3+3*a^2*(e-3*a) = 3*a^2*e-9*a^3 := by
  exact ⟨by ring, by ring, by ring⟩
end Bridge

namespace Bridge
theorem test_field_to_ceiling (a b c d p M D A B x y : ℝ)
    (hab : b ≤ a) (hbc : c ≤ b) (hcd : d ≤ c) (hd : 0 < d) (ha : a < π)
    (hp : 2 ≤ p) (hM : 0 < M) (he : 0 < A+B)
    (hA : A*(sin a*sin d) = sin (a+d)) (hx : x*(sin a*sin d) = cos (a+d))
    (hB : B*(sin b*sin c) = sin (b+c)) (hy : y*(sin b*sin c) = cos (b+c))
    (hm : 2*(A+B)*M = A*y+B*x)
    (hD : D^2 = M^2+(p^2-1)*(x*y-A*B)/4-((p^2-1)*(A+B)/4)^2)
    (hw : ∀ r u : ℝ, 1 < r → u^2 = (p^2-1)+1 →
      0 < Orbit.W r u (p^2-1) M D ((p^2-1)*(A+B)/4) (x+y+2+A*B)) :
    (p*(p^2-1)*(A+B)/4)/M^2 ≤ p/(2*p+√(p^2-1)) ∧ p/(p+√(p^2-1)) ≤ 4-2*√3 := by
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

namespace GRS
theorem test_auxiliary (P Q p r x : ℝ) (hp : P*Q = (p^2-1)*(P+Q+1)) :
    let d := p^2-1
    let G := r^2-p^2*x^2+d
    let A := G+2*P*(r+d+p^2*x)
    let B := G+2*Q*(r+d-p^2*x)
    let G0 := G+2*(P-Q)*r+2*p^2*(P+Q)*x+2*d*(P-Q)+4*Q*(d-P)
    (A*G-B*G0)*(P+Q) = 3*Q*(Q^2+d)*(r-1+(1+P)*(1-x))^2 := by
  dsimp only
  linear_combination (-4*Q*(P*Q*x^2-2*P*Q*x+P*Q+P*p^2*x^2-P*p^2-2*P*r-P*x^2+2*P*x+
    P+Q*p^2*x^2-Q*p^2-2*Q*r*x+Q*x^2+Q-r^2+2*r*x-x^2))*hp
end GRS

namespace GRS
theorem test_moments (P Q p a b : ℝ) (hp : P*Q = (p^2-1)*(P+Q+1)) :
    let d := p^2-1
    let H := P+Q+1
    let m2 := H*a*b
    let U := (P+1)*(a-1)*b
    let V := (P+1)*(b-1)*a
    let Z := H*(a-1)*(b-1)
    let M := (P+Q*(a+b-1))/2
    let D := p*(P-Q*(a+b-1))/2
    let e2 := 6*m2-2*(U+V+Z)
    let e4 := (m2-U-V+Z)^2-4*(H-P-1)^2*a*b*(a-1)*(b-1)
    m2-U-V-Z+2*(P+1)*(a-1)*(b-1) = 1+3*M ∧
    d^2*m2 = d*P*Q*a*b ∧
    D^2 = M^2+d*(e4-e2+1)/4-d*P*Q*a*b := by
  dsimp only
  refine ⟨?_,?_,?_⟩
  · ring
  · linear_combination (-a*b*(p^2-1))*hp
  · linear_combination (-a-b+1)*hp
end GRS

namespace GRS
theorem test_full_field (P Q p a b r x : ℝ) (hp : P*Q = (p^2-1)*(P+Q+1)) :
    let d := p^2-1
    let H := P+Q+1
    let G := r^2-p^2*x^2+d
    let A := G+2*P*(r+d+p^2*x)
    let B := G+2*Q*(r+d-p^2*x)
    let G0 := G+2*(P-Q)*r+2*p^2*(P+Q)*x+2*d*(P-Q)+4*Q*(d-P)
    let M := (P+Q*(a+b-1))/2
    let D := p*(P-Q*(a+b-1))/2
    let e2 := 6*H*a*b-2*((P+1)*((a-1)*b+(b-1)*a)+H*(a-1)*(b-1))
    let j2 := d*P*Q*a*b
    A*B*a*b-A*G*(a*(b-1)+b*(a-1))+G*G0*(a-1)*(b-1) =
    G*(G+4*M*r+4*D*p*x+d*(e2-2)+4*j2)-3*j2*(r-1)^2 := by
  dsimp only
  linear_combination (-4*(a+b-1)*(p^2*x^2-p^2-r^2+1))*hp
end GRS

