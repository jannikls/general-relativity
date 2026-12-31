import KerrCap
open Real Finset
namespace SignedBounds
open KerrCap

-- Signed occupation and thermal subtraction, including the removable value.
noncomputable def heat (t : ℝ) : ℝ :=
  if t = 0 then 1/(2*π) else |t|/(exp (2*π*|t|)-1)

theorem thermal_all (t v : ℝ) (h : 0 ≤ v) (hv : v ≤ 6) :
    heat t ≤ 10*exp (-(v*t))/(2*π) := by
  unfold heat
  split
  · subst t
    simp only [mul_zero, neg_zero, exp_zero]
    apply div_le_div_of_nonneg_right (by norm_num) (by positivity)
  · exact thermal_ten t v h hv

theorem heat_even (t : ℝ) : heat (-t) = heat t := by simp [heat]
theorem heat_pos (t : ℝ) : 0 < heat t := by
  unfold heat
  split
  · positivity
  · rename_i h
    have hu := abs_pos.mpr h
    exact div_pos hu (sub_pos.mpr (one_lt_exp_iff.mpr (by positivity)))

theorem heat_ceiling (t : ℝ) : heat t ≤ 1/(2*π) := by
  unfold heat
  split
  · exact le_rfl
  · rename_i h
    have hu := abs_pos.mpr h
    have he := one_lt_exp_iff.mpr (by positivity : 0 < 2*π*|t|)
    rw [div_le_div_iff₀ (by linarith) (by positivity)]
    linarith [add_one_le_exp (2*π*|t|)]

theorem heat_six_break : 6*exp (-(6*3))/(2*π) < heat 3 := by
  simpa [heat] using thermal_six_false

theorem occupied_negative (n y t : ℝ) (ht : t < 0) :
    t*((-1-n)-(-1-y)) = |t| *(n-y) := by rw [abs_of_neg ht]; ring

theorem occupied_positive (n y t : ℝ) (ht : 0 ≤ t) :
    t*(n-y) = |t| *(n-y) := by rw [abs_of_nonneg ht]

theorem signed_not_min (n t : ℝ) (ht : t < 0) (hn : 0 ≤ n) :
    t*(1+n) < 0 := mul_neg_of_neg_of_pos ht (by linarith)

theorem bose_reflection (q : ℝ) (hq : q ≠ 0) (hne : q ≠ 1) :
    1/(1/q-1) = -1-1/(q-1) := by
  have h : q-1 ≠ 0 := sub_ne_zero.mpr hne
  have h' : 1/q-1 ≠ 0 := by
    intro he
    field_simp at he
    exact hne (by linarith)
  field_simp
  ring

theorem normalized_trace (N q r : ℝ) :
    (1+N)*(1-q)*(1-r)+q+r = 1+q*r+N*(1-q)*(1-r) := by ring

theorem trace_D (N q r t : ℝ) (hr : 1-r ≠ 0) (hq : q-1 ≠ 0) :
    t/(q-1)*((-(1+q*r+N*(1-q)*(1-r))+q*r+r)/(1-r)) = t*(N-1/(q-1)) := by
  rw [← normalized_trace, trace_identity _ _ _ hr, ← kernel_occupation _ _ _ hq]

theorem physical_floor (U D F H f : ℝ) (hu : 0 ≤ U) (hf : f ≤ D)
    (h : U*D-(1-U)*H ≤ F) : U*f-(1-U)*H ≤ F := by
  linarith [mul_le_mul_of_nonneg_left hf hu]

theorem safe_clip (s e l : ℝ) (h : l ≤ s) :
    max 0 (l-e) ≤ |s-e| := by
  exact max_le (abs_nonneg _) ((sub_le_sub_right h e).trans (le_abs_self _))

theorem amplitude_floor (s e : ℝ) (hs : 0 ≤ s) (he : 0 ≤ e) :
    s^2-2*s*e ≤ (max 0 (s-e))^2 := by
  rcases le_total s e with h | h
  · nlinarith [sq_nonneg (max 0 (s-e))]
  · rw [max_eq_right (by linarith : 0 ≤ s-e)]
    nlinarith [sq_nonneg e]

-- Sphere inequalities used before and after the bridge comparison.
theorem heat_midpoint (l : ℝ) :
    (l^2+(l+1)^2)/2 = l*(l+1)+1/2 := by ring

theorem heat_shell (l : ℝ) : (l+1)^2-l^2 = 2*l+1 := by ring

theorem exp_linear_small (u : ℝ) (hu : 0 ≤ u) (h1 : u ≤ 1) :
    exp (u/2) ≤ 1+u := by
  have h := add_one_le_exp (-(u/2))
  rw [exp_neg] at h
  have he : 0 < exp (u/2) := exp_pos _
  have h2 := mul_le_mul_of_nonneg_right h he.le
  rw [inv_mul_cancel₀ he.ne'] at h2
  have h3 : 1 ≤ (1+u)*(-(u/2)+1) := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left h3 he.le, mul_le_mul_of_nonneg_left h2 (by linarith : 0 ≤ 1+u)]

theorem diagonal_small (u s : ℝ) (hu : 0 < u) (h1 : u ≤ 1)
    (hs : s ≤ exp (u/2)/u) : s ≤ 1/u + 1 := by
  have h := exp_linear_small u hu.le h1
  apply hs.trans
  rw [div_le_iff₀ hu, add_mul, div_mul_cancel₀ _ hu.ne']
  linarith

theorem diagonal_range_break : 1+(3:ℝ) < exp (3/2) := by
  have h := add_one_le_exp (1/2)
  have he : exp (3/2) = exp 1 * exp (1/2) := by rw [← exp_add]; congr 1; ring
  rw [he]
  nlinarith [exp_one_gt_d9]

theorem bridge_ratio (k r u : ℝ) (hk : 0 < k) (hu : u ≤ 1/2)
    (h : (1-u)*r ≤ k) : r/k ≤ 1/(1-u) := by
  rw [div_le_div_iff₀ hk (by linarith)]
  linarith

theorem bridge_excess (F B A : ℝ) (h : F-1 ≤ A*(B-1)) :
    F ≤ 1+A*(B-1) := by linarith

theorem tilt_square (p u n : ℝ) (hp : 0 < p) :
    n*u - p*u^2 ≤ n^2/(4*p) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (n-2*p*u)]

theorem tilt_cost (a d s b R v j : ℝ) (ha : a ≠ 0) (hd : d ≠ 0)
    (hs : s ≠ 0) (hb : b ≠ 0) (hR : R ≠ 0) (hj : j ≠ 0) :
    (v^2*a^2)/(4*j*(s*a*R/(b*d))*d^4) = v^2*(a/R)*b/(4*j*s*d^3) := by
  field_simp

theorem tilt_direction (x y v : ℝ) (hv : 0 ≤ v) :
    -v*(y^2-x^2) ≤ -2*v*x*(y-x) := by
  nlinarith [mul_nonneg hv (sq_nonneg (y-x))]

theorem tilt_up (x y v : ℝ) :
    v*(y^2-x^2) = 2*v*x*(y-x)+v*(y-x)^2 := by ring

theorem heat_cost_strict (p r : ℝ) (hp : 0 < p) (hr : 0 < r) (hu : r < 1) :
    p < p/r := by rw [lt_div_iff₀ hr]; nlinarith

theorem planar_square (r z a : ℝ) (ha : 0 < a) :
    -a*r^2+z*r ≤ z^2/(4*a) := by
  linarith [tilt_square a r z ha]

theorem heat_time (s w : ℝ) (hs : s ≤ 9) (hw : 9999999 ≤ w) :
    s/w < 1/10^6 := by rw [div_lt_iff₀ (by linarith : 0 < w)]; linarith

theorem bridge_domain (u : ℝ) (hu : u < 1) : 0 < 1-u := by linarith

theorem two_helicities (u : ℝ) : exp u + exp (-u) = 2*cosh u := by
  rw [Real.cosh_eq]; ring

-- Finite distribution comparisons and localized tails.
theorem weighted_jumps {ι : Type*} (J : Finset ι) (c m l u e : ι → ℝ)
    (hl : ∀ i ∈ J, l i - e i ≤ m i) (hu : ∀ i ∈ J, m i ≤ u i + e i) :
    (∑ i ∈ J, (max (c i) 0*l i - max (-c i) 0*u i)) - (∑ i ∈ J, |c i| *e i)
      ≤ ∑ i ∈ J, c i*m i := by
  rw [← Finset.sum_sub_distrib]
  apply Finset.sum_le_sum
  intro i hi
  rcases le_total 0 (c i) with h | h
  · rw [max_eq_left h, max_eq_right (by linarith), abs_of_nonneg h]
    nlinarith [mul_le_mul_of_nonneg_left (hl i hi) h]
  · rw [max_eq_right h, max_eq_left (by linarith), abs_of_nonpos h]
    nlinarith [mul_le_mul_of_nonpos_left (hu i hi) h]

theorem cdf_compare (ma mb fa fb tailA tailB err : ℝ)
    (a : ma-tailA ≤ fa) (b : fb ≤ mb+tailB) (h : fa ≤ fb+err) :
    ma ≤ mb+err+tailA+tailB := by linarith

theorem spectral_strip (l u el eu : ℝ) (h : l ≤ u) (hl : el ≤ l) (hu : u ≤ eu) :
    0 ≤ eu-el := by linarith

theorem cdf_mass {ι : Type*} (J : Finset ι) (w E : ι → ℝ) (c d : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hc : c ≤ d) :
    (∑ i ∈ J with E i ≤ c, w i) ≤ (∑ i ∈ J with E i ≤ d, w i) := by
  apply Finset.sum_le_sum_of_subset_of_nonneg
  · intro i h
    obtain ⟨h1,h2⟩ := Finset.mem_filter.mp h
    exact Finset.mem_filter.mpr ⟨h1,h2.trans hc⟩
  · exact fun i _ _ => hw i

theorem local_tail {ι : Type*} (J : Finset ι) (w k v : ι → ℝ) (T : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hk : ∀ i ∈ J, k i ≤ T*v i) :
    ∑ i ∈ J, k i*w i ≤ T*∑ i ∈ J, v i*w i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (hk i hi) (hw i)

theorem smoothed_lower (m k e : ℝ) (h : (1-e)*m ≤ k) : m-e*m ≤ k := by linarith
theorem jump_separation : 2*((3:ℝ)/10000) < 6168/10^7 := by norm_num
theorem sandwich_width : 2*5*((3:ℝ)/10^5) = 3/10000 := by norm_num
theorem heat_cut (x : ℝ) (h : x^2 ≤ 55^3) : x < 408 := by nlinarith
theorem cut_overlap : (46/5:ℝ)^3 < 28^2 := by norm_num
theorem far_cut : (260:ℝ)^3 < 4193^2 ∧ (4192:ℝ)^2 < 260^3 := by norm_num

theorem edge_counterexample :
    (((10:ℝ)^2+12^2/4-4)^2/12-8*10) = 1372 ∧ (1372:ℝ) < 1400 := by norm_num

theorem edge_relaxed (p w : ℝ) (hp : 0 < p) (hw : 10 ≤ w) :
    1200 ≤ (w^2+p^2/4-4)^2/p - 8*w := by
  rw [le_sub_iff_add_le, le_div_iff₀ hp]
  nlinarith [sq_nonneg (w^2+p^2/4-4-120), sq_nonneg (p-11), sq_nonneg (p-4*(w-10)), sq_nonneg (w-10)]
end SignedBounds
