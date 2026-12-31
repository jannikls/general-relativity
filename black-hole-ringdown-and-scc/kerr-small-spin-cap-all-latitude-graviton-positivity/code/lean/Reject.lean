import Assembly
open Real Finset KerrCap SignedBounds Window KerrLift Finite Assembly
namespace Reject
theorem test_thermal_all (t v : ℝ) (h : 0 ≤ v) (hv : v ≤ 6) :
    heat t ≤ 6*exp (-(v*t))/(2*π) := by
  unfold heat
  split
  · subst t
    simp only [mul_zero, neg_zero, exp_zero]
    apply div_le_div_of_nonneg_right (by norm_num) (by positivity)
  · exact thermal_ten t v h hv
theorem test_heat_ceiling (t : ℝ) : heat t ≤ 1/(3*π) := by
  unfold heat
  split
  · exact le_rfl
  · rename_i h
    have hu := abs_pos.mpr h
    have he := one_lt_exp_iff.mpr (by positivity : 0 < 2*π*|t|)
    rw [div_le_div_iff₀ (by linarith) (by positivity)]
    linarith [add_one_le_exp (2*π*|t|)]
theorem test_signed_not_min (n t : ℝ) (ht : t < 0) (hn : 0 ≤ n) :
    t*(1+n) > 0 := mul_neg_of_neg_of_pos ht (by linarith)
theorem test_normalized_trace (N q r : ℝ) :
    (1+N)*(1-q)*(1-r)+q+r = 1-q*r+N*(1-q)*(1-r) := by ring
theorem test_trace_D (N q r t : ℝ) (hr : 1-r ≠ 0) (hq : q-1 ≠ 0) :
    t/(q-1)*((-(1+q*r+N*(1-q)*(1-r))+q*r+r)/(1-r)) = t*(N+1/(q-1)) := by
  rw [← normalized_trace, trace_identity _ _ _ hr, ← kernel_occupation _ _ _ hq]
theorem test_heat_midpoint (l : ℝ) :
    (l^2+(l+1)^2)/2 = l*(l+1)+1/3 := by ring
theorem test_heat_shell (l : ℝ) : (l+1)^2-l^2 = 2*l+2 := by ring
theorem test_diagonal_range_break : 2+(3:ℝ) < exp (3/2) := by
  have h := add_one_le_exp (1/2)
  have he : exp (3/2) = exp 1 * exp (1/2) := by rw [← exp_add]; congr 1; ring
  rw [he]
  nlinarith [exp_one_gt_d9]
theorem test_tilt_square (p u n : ℝ) (hp : 0 < p) :
    n*u - p*u^2 ≤ n^2/(5*p) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (n-2*p*u)]
theorem test_heat_cost_strict (p r : ℝ) (hp : 0 < p) (hr : 0 < r) (hu : r < 1) :
    p > p/r := by rw [lt_div_iff₀ hr]; nlinarith
theorem test_heat_time (s w : ℝ) (hs : s ≤ 9) (hw : 9999999 ≤ w) :
    s/w < 1/10^7 := by rw [div_lt_iff₀ (by linarith : 0 < w)]; linarith
theorem test_two_helicities (u : ℝ) : exp u + exp (-u) = 3*cosh u := by
  rw [Real.cosh_eq]; ring
theorem test_cut_overlap : (47/5:ℝ)^3 < 28^2 := by norm_num
theorem test_far_cut : (260:ℝ)^3 < 4192^2 ∧ (4192:ℝ)^2 < 260^3 := by norm_num
theorem test_edge_counterexample :
    (((10:ℝ)^2+12^2/4-4)^2/12-8*10) = 1400 ∧ (1372:ℝ) < 1400 := by norm_num
theorem test_antipodal_value (L : ℝ) : L*(sin π)^2-2*(1-cos π) = 0 := by simp; norm_num
theorem test_cutoff_ends : cutoff 0 = 1 ∧ cutoff 1 = 1 := by norm_num [cutoff]
theorem test_cutoff_slope (x : ℝ) (hx : 0 ≤ x) (h1 : x ≤ 1) :
    |200*(6*x^2-6*x)| ≤ 299 := by
  rw [abs_le]
  constructor <;> nlinarith [sq_nonneg (2*x-1)]
theorem test_cutoff_bend (x : ℝ) (hx : 0 ≤ x) (h1 : x ≤ 1) :
    |200^2*(12*x-6)| ≤ 239999 := by rw [abs_le]; constructor <;> linarith
theorem test_localization (b r g : ℝ) (hb : 11/100 ≤ b) (hr : 99999/100000 ≤ r)
    (hg : g ≤ 1/10^6) : 12100*g ≤ b^2*r := by
  have h : (11/100:ℝ)^2 ≤ b^2 := by nlinarith
  linarith [mul_le_mul h hr (by norm_num) (sq_nonneg b)]
theorem test_sin2_v (u v : ℝ) (hv : v = 1-cos u) :
    sin u^2 = v*(2+v) := by
  rw [hv]
  nlinarith [sin_sq_add_cos_sq u]
theorem test_angular_average (u : ℝ) : cos u^2+sin u^2 = 2 := by linarith [sin_sq_add_cos_sq u]
theorem test_moment_linear : (4*(32/9:ℝ)*6/8+64)/2+(95/100)^2/4 < (610/100)^2 := by norm_num
theorem test_moment_quadratic : (2*(134/100:ℝ)^2)^2*(24/16) < (430/100)^2 := by norm_num
theorem test_moment_position : 2*(2:ℝ).sqrt < 2828/1000 := by
  nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]
theorem test_outer_jacobian (a R b : ℝ) (ha : a ≠ 0) (hr : R ≠ 0) :
    a^3*R^3*(2*b/(a^2*R^2)) = 3*b*(a*R) := by field_simp
theorem test_chart_seam : (1:ℝ) < 3.55*(53/100)^2 := by norm_num
theorem test_scaled_identity (C a R z : ℝ) (hr : R = a*z) :
    a^6*C*z^3 = a^4*R^3*C := by rw [hr]; ring
theorem test_contour_attained (x : ℝ) (hx : x^2 = 1/2) : (exp (x^2))^2 = 3*exp 1*x^2 := by                 -- 4
  rw [hx, sq, ← exp_add]; norm_num; ring
theorem test_sec_identity (a ph : ℝ) (ha : a ≠ 0) (hc : cos ph ≠ 0) :
    (sin ph/a)^2/cos ph = (1/cos ph + cos ph)/a^2 := by
  have := sin_sq_add_cos_sq ph
  field_simp; linarith
theorem test_even_match (S S0 : ℝ) : S^2 - (S0^2 + 2*S0*(S-S0)) = (S+S0)^2 := by ring
theorem test_helicity_shift (dl b r q l : ℝ) (hb : b ≠ 0) :
    (dl+2*b*q+r*q^2)^2 + 2*l*q
      = (dl+l/(4*b)+2*b*q+r*q^2)^2 - 2*(l/(4*b))*dl - (l/(4*b))^2 - 2*(l/(4*b))*r*q^2 := by
  field_simp; ring
theorem test_lift_factor : a0 = 50000001*(2/10^16) := by unfold a0; norm_num                             -- 20
theorem test_eps_rows (a p : ℝ) (h : 0 ≤ a) (ha : a ≤ a0) (hp : 5/1000/10^6 ≤ p) : 1001/1000*a^2/p ≤ 1/10^8 := by
  unfold a0 at ha
  have h1 : a^2 ≤ (1/10^8)^2 := pow_le_pow_left₀ h ha 2
  rw [div_le_iff₀ (by linarith)]; linarith
theorem test_eps_volterra (a p : ℝ) (h : 0 ≤ a) (ha : a ≤ a0) (hp : 185/100000 ≤ p) : 1001/1000*a^2/p ≤ 1/10^14 := by
  unfold a0 at ha
  have h1 : a^2 ≤ (1/10^8)^2 := pow_le_pow_left₀ h ha 2
  rw [div_le_iff₀ (by linarith)]; linarith
theorem test_eps_outer (a b : ℝ) (ha : a ≤ a0) (hb : 11/100 ≤ b) : 1001/1000*a/b ≤ 1/10^8 := by
  unfold a0 at ha
  rw [div_le_iff₀ (by linarith)]; linarith
theorem test_liouville_weight (a c : ℝ) (h : c ≠ 0) :
    -a^2/2 - a^2*(1-c^2)/(4*c^2) = -a^2*(1-1/c^2)/4 := by
  field_simp; ring
theorem test_site_slope (p x A B N N' : ℝ) (hp : p ≠ 0) (h : A ≠ 0) :
    (N'/A + N*B*x/A^3)*A/p = (N'-B*x*N/A^2)/p := by
  field_simp
theorem test_site_curvature (c m u x n v : ℝ) (h : c ≠ 0) :
    ((2*m+u*(n+x*v)/c^2+2*u^2*x^2*n/c^4)*c)/2 =
    m*c - u*(n+x*v)/(2*c)+u^2*x^2*n/c^3 := by
  field_simp
theorem test_helicity_constant (s v b p : ℝ) (hb : b ≠ 0) (hp : p ≠ 0) :
    -2*(-2*s*v/p/(4*b))*v = 2*s*v^2/(b*p) := by
  field_simp; ring
theorem test_tolerance_break :
    (1+46/10:ℝ)*92/10/10^6 < 1/10^5 := by norm_num
theorem test_tolerance_paid :
    (92/10:ℝ)/10^6 + 1/10^7 < 9/10^6 := by norm_num
theorem test_row_lower (u z p : ℝ) (hu : 1/10 ≤ u) (hz : z ≤ 10^6)
    (hp : 0 ≤ p) (e : u = p*z) : 1/10^6 ≤ p := by
  nlinarith [mul_le_mul_of_nonneg_left hz hp]
theorem test_far_center (v e c r : ℝ) :
    (r*(v*e)^2 - 2*(v*e)) - c*(r*v^2-2*v) =
    r*v^2*(e^2+c) - 2*v*(e-c) := by ring
theorem test_oscillator_price (l y k g : ℝ) (hg : g ≠ 0) (hl : l ≠ 0) :
    ((y^2-k)/g)^2 + 8*y - (-2*l*k-l^2*g^2-8/l) =
    ((y^2-k)/g-l*g)^2 + 2*l*(y-2/l)^2 := by
  field_simp; ring
theorem test_screen_absorption (u y b : ℝ) : 5*b*u*y^3 ≤ u^2*y^4+4*b^2*y^2 := by
  nlinarith [sq_nonneg (u*y^2-2*b*y)]
theorem test_curved_lattice (a g : ℝ) (ha : a ≤ 1/10^8) (hg : 31/10^5 ≤ g) :
    1.001*a ≤ (3/10^4-1/10^6)*g/10 := by linarith
theorem test_first_ellipse (x : ℝ) (hx : x ≤ 1/20000000) :
    1/2 ≤ 500*(1/1000-x) := by linarith
theorem test_e_disk :
    (1+((82000:ℝ)+1/78000)/2)/40000000 < 1/1000 := by norm_num
theorem test_jet_step (j : ℝ) :
    (2*(j+1)*(j-2)+3) - (2*j*(j-3)+3) = 4*j-3 := by ring
theorem test_inner_step (b : ℝ) :
    (b+1)*(2-b) - b*(3-b) = 3-2*b := by ring
theorem test_ratio_sq (a x : ℝ) (ha : 0 < a) :
    (√(a^2+x^2)/a)^2 = 2+(x/a)^2 := by
  rw [div_pow, Real.sq_sqrt (by positivity), div_pow]
  field_simp
theorem test_row_number : directRows.length + farRows.length + midRows.length = 83 := by decide +kernel   -- 32
theorem test_direct_weighted : directRows.all (fun r => decide (r.2.2.2 < r.2.2.1) &&
    decide (120000000^2*10^18 ≤ (r.2.2.1-r.2.2.2)^2*(10^6+r.1^2)^3)) = true := by decide +kernel
theorem test_translated_net : (farRows ++ midRows).all (fun r => decide (r.2.2.2 + 88000000 ≤ r.2.2.1)) = true := by decide +kernel
theorem test_outer_net : (39:ℝ)/10000 ≤ 39/10^4 - 3/10^6 := by norm_num
end Reject
