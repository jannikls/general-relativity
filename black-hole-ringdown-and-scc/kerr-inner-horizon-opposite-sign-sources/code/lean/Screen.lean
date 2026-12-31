import Mathlib
open Filter Topology Set
namespace KerrScreen

noncomputable def area (k q : ℝ) := k - q / 4
def gauge (x c s : ℝ) := (2*(1-x) - (1-x)^2)*c - (1-x)*s
def raw (c s : ℝ → ℝ) (a : ℝ) := c a - s a

theorem det_screen (e a b : ℝ) :
    (1+e*a)*(1-e*a) - (e*b)^2 = 1 - e^2*(a^2+b^2) := by ring

theorem det_two_jet (e a b k j l : ℝ) :
    (1+e*a+e^2*k)*(1-e*a+e^2*l)-(e*b+e^2*j)^2 =
    1+2*e^2*area ((k+l)/2) (2*(a^2+b^2)) +
    e^3*(a*(l-k)-2*b*j)+e^4*(k*l-j^2) := by unfold area; ring

theorem inverse_det_two_jet (t a : ℝ) :
    (1+2*t*a)*(1-2*t*a) = 1-4*t^2*a^2 := by ring

theorem twist_split (w k q : ℝ) :
    -2*w*area k q = w*q/2-2*w*k := by unfold area; ring

theorem optical_trace (t a b w : ℝ) :
    (t/2+a)^2+2*(b+w)*(b-w)+(t/2-a)^2 =
    t^2/2 + 2*(a^2+b^2) - 2*w^2 := by ring

theorem optical_skew (t a b w : ℝ) :
    ((t/2+a)*(b+w)+(b+w)*(t/2-a) -
    ((b-w)*(t/2+a)+(t/2-a)*(b-w)))/2 = t*w := by ring

theorem affine_rescale (c cr t q1 q2 : ℝ) :
    c^2*(q2+t*q1) = (c^2*q2+c*cr*q1)+(c*t-cr)*(c*q1) := by ring

theorem raychaudhuri (t s q q1 q2 k k1 k2 w g e : ℝ)
    (source : -g = s - (q2+t*q1)/4 - w*q/2)
    (response : e = -(k2+t*k1)-2*w*k) (vac : e+g=0) :
    area k2 q2 + t*area k1 q1 = -s-2*w*area k q := by
  unfold area
  linarith

theorem sourced (t s q q1 q2 k k1 k2 w g e r : ℝ)
    (source : -g = s - (q2+t*q1)/4 - w*q/2)
    (response : e = -(k2+t*k1)-2*w*k) (field : e+g=r) :
    area k2 q2 + t*area k1 q1 = -s-r-2*w*area k q := by
  unfold area
  linarith

theorem mean_response (k2 t k1 e g w k : ℝ)
    (h : e = -(k2+t*k1)-2*w*k) (hv : e+g=0) :
    k2+t*k1 = g-2*w*k := by linarith

theorem area_difference (k q : ℝ) : k-area k q = q/4 := by unfold area; ring

theorem length_law (L t : ℝ → ℝ) (s w r v : ℝ)
    (a : HasDerivAt L (t v * L v / 2) v)
    (b : HasDerivAt t (-(t v)^2/2-s+w-r) v) :
    HasDerivAt (fun x => t x * L x / 2) ((w-s-r)*L v/2) v := by
  convert (b.mul a).div_const 2 using 1
  ring

theorem area_jet (k q : ℝ → ℝ) (v k' q' : ℝ)
    (a : HasDerivAt k k' v) (b : HasDerivAt q q' v) :
    HasDerivAt (fun x => area (k x) (q x)) (area k' q') v :=
  a.sub (b.div_const 4)

theorem gauge_split (g g' e e' x : ℝ)
    (pullback : g'+e'=g+e) (shift : e'=e+x) : g'-g = -x := by linarith

theorem covariant_quadratic (g g' x y : ℝ)
    (pullback : g'+x+y/2=g) : -g' = -g+x+y/2 := by linarith

theorem gauge_jet (h u v x : ℝ) :
    -(x-1)*(-x*u^2+2*h*v+u^2)/2 = (1-x)*h*v+(1-x)^2*u^2/2 := by ring

theorem gauge_average (x hhv uu c s : ℝ)
    (a : uu/2=c) (b : hhv+uu/2=s-c) :
    -((1-x)*hhv+(1-x)^2*uu/2) = gauge x c s := by
  unfold gauge
  rw [show hhv = s-2*c by linarith, show uu=2*c by linarith]
  ring

theorem radiation (c s : ℝ) : gauge 0 c s = c-s := by unfold gauge; ring
theorem fermi (c s : ℝ) : gauge 1 c s = 0 := by unfold gauge; ring
theorem reflected (c s : ℝ) : gauge 2 c s = s-3*c := by unfold gauge; ring

theorem both_signs (c s : ℝ) (hc : 0<c) (hs : 3*c<s) :
    gauge 0 c s < 0 ∧ gauge 1 c s = 0 ∧ 0 < gauge 2 c s := by
  rw [radiation, fermi, reflected]
  exact ⟨by linarith, rfl, by linarith⟩

theorem shear_rotation (a b x y : ℝ) (h : x^2+y^2=1) :
    (a*x-b*y)^2+(a*y+b*x)^2=a^2+b^2 := by
  linear_combination (a^2+b^2)*h

theorem shear_stability (f g : ℝ → ℝ) (s : ℝ)
    (a : Tendsto (fun v => v*f v) (𝓝[<] (0:ℝ)) (𝓝 s))
    (b : Tendsto (fun v => v*g v) (𝓝[<] (0:ℝ)) (𝓝 0)) :
    Tendsto (fun v => v^2*(f v+g v)^2) (𝓝[<] (0:ℝ)) (𝓝 (s^2)) := by
  simpa only [add_zero, ← mul_add, mul_pow] using (a.add b).pow 2

theorem optical_invariance (s b : ℝ → ℝ) (c : ℝ)
    (h : Tendsto s atTop (𝓝 c)) (d : Tendsto b atTop (𝓝 0)) :
    Tendsto (fun t => s t + b t) atTop (𝓝 c) := by
  simpa using h.add d

theorem focusing_limit (s d t : ℝ → ℝ) (c : ℝ)
    (hs : Tendsto s atTop (𝓝 c)) (ht : Tendsto t atTop (𝓝 0))
    (eq : ∀ x, d x = -s x+t x) : Tendsto d atTop (𝓝 (-c)) := by
  rw [show d = fun x => -s x+t x from funext eq]
  simpa using hs.neg.add ht

theorem hw_current (k v h u z : ℝ) :
    k*v*u^2-h*(k*u+k*v*z) = 2*k*v*u^2-(k*h*u+k*v*u^2+k*v*h*z) := by ring

theorem hw_derivative (k v : ℝ) (f g : ℝ → ℝ) (z : ℝ)
    (a : HasDerivAt f (g v) v) (b : HasDerivAt g z v) :
    HasDerivAt (fun x => k*x*f x*g x)
      (k*f v*g v + k*v*(g v)^2 + k*v*f v*z) v := by
  convert ((((hasDerivAt_id' v).const_mul k).mul a).mul b) using 1
  simp only [Pi.mul_apply]
  ring

theorem hw_normalization (k v G s : ℝ) :
    (2*k*v*(4*s))/(32*Real.pi*G) = k*v*s/(4*Real.pi*G) := by ring

theorem hw_area_boundary (k v h u : ℝ) :
    k*v*h*u/32=k*v*(2*h*u)/64 := by ring

theorem hw_bulk_rate (k c G : ℝ) (hg : 0<G) :
    k*k*(8*Real.pi*G*c)/(4*Real.pi*G)=2*k^2*c := by
  have hp := Real.pi_pos
  field_simp
  ring

theorem hw_limit (bulk bd : ℝ → ℝ) (k c : ℝ) (hk : k ≠ 0)
    (h : Tendsto (fun v => bulk v/v) atTop (𝓝 (2*k^2*c)))
    (d : Tendsto (fun v => bd v/v) atTop (𝓝 0)) :
    Tendsto (fun v => (bulk v - bd v)/v/(2*k^2)) atTop (𝓝 c) := by
  have hh := (h.sub d).div_const (2*k^2)
  simpa only [sub_div, sub_zero, mul_div_cancel_left₀ _ (show 2*k^2 ≠ 0 by positivity)] using hh

theorem memory (k v u : ℝ) (hk : k ≠ 0) (hv : v ≠ 0) :
    v*(-u/(k*v)) = -u/k := by field_simp

theorem shift_identity (b k E : ℝ) (hb : 0<b) (hk : 0<k) :
    2*Real.pi*k*E/(8*Real.pi^2*b*k^2) = E/(4*Real.pi*b*k) := by
  have hp := Real.pi_pos
  field_simp
  ring

theorem shift_from_slope (b k E c r : ℝ) (hb : 0<b) (hk : 0<k)
    (h : 4*k*(c-r)=E/(Real.pi*b)) :
    r=c-E/(4*Real.pi*b*k) := by
  have hp := Real.pi_pos
  field_simp at h ⊢
  linarith

theorem raw_threshold (c r : ℝ) (hs : r  ≤  c-1.79) (h : c < 1.79) : r < 0 := by linarith
theorem strong_split (c r : ℝ) (hs : r  ≤  c-1.79) (lo : 0.50<c) (hi : c<0.59) :
    r < -1.20 ∧ (-1.20:ℝ)<0 ∧ (0:ℝ)<0.50 ∧ 0.50<c := by
  constructor
  · linarith
  · exact ⟨by norm_num, by norm_num, lo⟩

theorem pole_bounds (c s : ℝ) (h : c ∈ Icc (0.51:ℝ) 0.514)
    (j : s ∈ Icc (1.79275:ℝ) 1.79276) :
    -1.283 < c-s ∧ c-s < -1.278 ∧ 0.5<c ∧ c<1 ∧ c<1.79 := by
  rcases h with ⟨hl,hu⟩
  rcases j with ⟨jl,ju⟩
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith⟩

theorem total_rate (c k : ℝ) (hc : 0<c) (hk : 0<k) :
    -(8*Real.pi*k*c) < 0 := by have := Real.pi_pos; exact neg_neg_of_pos (by positivity)

theorem response_rate (r k : ℝ) (hr : r<0) (hk : 0<k) :
    0 < -(8*Real.pi*k*r) := by
  have := Real.pi_pos
  rw [← mul_neg]
  exact mul_pos (by positivity) (neg_pos.mpr hr)

theorem sign_negative (c s u v : ℝ) (a : c ≤ u) (b : v ≤ s) (d : u < v) :
    c-s<0 := by linarith

theorem sign_positive (c s u v : ℝ) (a : u ≤ c) (b : s ≤ v) (d : v<u) :
    0<c-s := by linarith

theorem crossing (f : ℝ → ℝ) (a b : ℝ) (hab : a<b)
    (cont : ContinuousOn f (Icc a b)) (ha : f a<0) (hb : 0<f b) :
    ∃ x ∈ Ioo a b, f x=0 := by
  obtain ⟨x, ⟨hx,hy⟩, he⟩ := intermediate_value_Icc hab.le cont ⟨ha.le,hb.le⟩
  exact ⟨x, ⟨lt_of_le_of_ne hx (by rintro rfl; linarith),
    lt_of_le_of_ne hy (by rintro rfl; linarith)⟩, he⟩

theorem unique_if_derivative (f : ℝ → ℝ) (a b : ℝ) (hab : a<b)
    (cont : ContinuousOn f (Icc a b)) (ha : f a<0) (hb : 0<f b)
    (pos : ∀ x ∈ interior (Icc a b), 0<deriv f x) :
    ∃! x, x ∈ Ioo a b ∧ f x=0 := by
  obtain ⟨x,hx,he⟩ := crossing f a b hab cont ha hb
  have mono := strictMonoOn_of_deriv_pos (convex_Icc a b) cont pos
  exact ⟨x,⟨hx,he⟩,fun y hy => mono.injOn (Ioo_subset_Icc_self hy.1)
    (Ioo_subset_Icc_self hx) (hy.2.trans he.symm)⟩

noncomputable def L : ℝ := 0.94921177946
noncomputable def U : ℝ := 0.94921177955
noncomputable def centerSpin : ℝ := 0.9492117795

theorem bracket_width : U-L = 9/10^11 := by unfold L U; norm_num

theorem rounding (x : ℝ) (hx : x ∈ Ioo L U) :
    |x-centerSpin| < 1 / (2*10^10) := by
  rcases hx with ⟨hl,hu⟩
  unfold L at hl
  unfold U at hu
  unfold centerSpin
  rw [abs_lt]
  constructor <;> linarith

theorem ten_digit_root (c s : ℝ → ℝ)
    (h : ContinuousOn (raw c s) (Icc L U))
    (hl : raw c s L < -3.2/10^10) (hu : 3.1/10^10 < raw c s U) :
    ∃ x ∈ Ioo L U, c x = s x ∧ |x-centerSpin| < 1/(2*10^10) := by
  have lu : L < U := by unfold L U; norm_num
  obtain ⟨x,hx,h0⟩ := crossing _ L U lu h (by linarith) (by linarith)
  exact ⟨x,hx,sub_eq_zero.mp h0,rounding x hx⟩

theorem secant_bounds (f : ℝ → ℝ)
    (a : f L ∈ Icc (-3.4/10^10 : ℝ) (-3.2/10^10))
    (b : f U ∈ Icc (3.1/10^10 : ℝ) (3.4/10^10)) :
    7 ≤ (f U-f L)/(U-L) ∧ (f U-f L)/(U-L) < 8 := by
  rcases a with ⟨al,au⟩
  rcases b with ⟨bl,bu⟩
  rw [bracket_width, le_div_iff₀ (by norm_num : (0:ℝ) < 9/10^11),
    div_lt_iff₀ (by norm_num : (0:ℝ) < 9/10^11)]
  constructor <;> linarith

theorem discrete_signs (f : ℝ → ℝ)
    (h8 : f 0.8 ∈ Icc (-1.282:ℝ) (-1.280))
    (h9 : f 0.9 ∈ Icc (-0.349:ℝ) (-0.346))
    (h94 : f 0.94 ∈ Icc (-0.066:ℝ) (-0.064))
    (h96 : f 0.96 ∈ Icc (0.082:ℝ) 0.084)
    (h99 : f 0.99 ∈ Icc (0.574:ℝ) 0.587) :
    f 0.8 < -1.20 ∧ f 0.9 < 0 ∧ f 0.94 < 0 ∧ 0 < f 0.96 ∧ 0 < f 0.99 := by
  exact ⟨by linarith [h8.2], by linarith [h9.2], by linarith [h94.2],
    by linarith [h96.1], by linarith [h99.1]⟩

theorem opposite_sign_and_gauge (c s : ℝ)
    (a : c ∈ Icc (0.5114:ℝ) 0.5122)
    (b : s ∈ Icc (1.792755:ℝ) 1.792756) :
    -1.282 < gauge 0 c s ∧ gauge 0 c s < -1.280 ∧ 0.50 < c ∧ c < 1.0 ∧
    gauge 1 c s = 0 ∧ 0.25 < gauge 2 c s := by
  rcases a with ⟨al,au⟩
  rcases b with ⟨bl,bu⟩
  rw [radiation, fermi, reflected]
  exact ⟨by linarith, by linarith, by linarith, by linarith, rfl, by linarith⟩

theorem scaled_gauge_error (C E : ℝ → ℝ) (v : ℝ)
    (h : Tendsto C atTop (𝓝 v)) (hE : Tendsto E atTop (𝓝 0)) :
    Tendsto (fun t => C t - E t) atTop (𝓝 v) := by
  simpa using h.sub hE

theorem tiny_perturbation_preserves_monotonicity (main rem : ℝ → ℝ)
    (h : ∀ a ∈ Icc L U, ∀ b ∈ Icc L U, a < b → 6*(b-a) < main b-main a)
    (r : ∀ a ∈ Icc L U, ∀ b ∈ Icc L U, a < b → |rem b-rem a| ≤ 6*(b-a)) :
    StrictMonoOn (fun a => main a+rem a) (Icc L U) := by
  intro a ha b hb hab
  linarith [h a ha b hb hab, (abs_le.mp (r a ha b hb hab)).1]


noncomputable def rootsOn (f : ℝ → ℝ) : Set ℝ := Icc L U ∩ f ⁻¹' {0}

theorem extreme_zeros (f : ℝ → ℝ) (cont : ContinuousOn f (Icc L U))
    (hl : f L < 0) (hu : 0 < f U) :
    ∃ x y, IsLeast (rootsOn f) x ∧ IsGreatest (rootsOn f) y ∧
      x ∈ Ioo L U ∧ y ∈ Ioo L U ∧ x ≤ y := by
  have lu : L < U := by unfold L U; norm_num
  obtain ⟨z,hz,h0⟩ := crossing f L U lu cont hl hu
  have compact : IsCompact (rootsOn f) :=
    isCompact_Icc.of_isClosed_subset
      (cont.preimage_isClosed_of_isClosed isClosed_Icc (isClosed_singleton (X := ℝ)))
      inter_subset_left
  have ne : (rootsOn f).Nonempty := ⟨z,Ioo_subset_Icc_self hz,h0⟩
  have inner : ∀ t ∈ rootsOn f, t ∈ Ioo L U := by
    rintro t ⟨⟨a,b⟩,eq⟩
    change f t = 0 at eq
    exact ⟨lt_of_le_of_ne a (by rintro rfl; linarith),
      lt_of_le_of_ne b (by rintro rfl; linarith)⟩
  obtain ⟨x,hx⟩ := compact.exists_isLeast ne
  obtain ⟨y,hy⟩ := compact.exists_isGreatest ne
  exact ⟨x,y,hx,hy,inner x hx.1,inner y hy.1,hx.2 hy.1⟩

theorem signs_outside_extremes (f : ℝ → ℝ) (cont : ContinuousOn f (Icc L U))
    (hl : f L < 0) (hu : 0 < f U) (x y : ℝ)
    (hx : IsLeast (rootsOn f) x) (hy : IsGreatest (rootsOn f) y) :
    (∀ z ∈ Ico L x, f z < 0) ∧ (∀ z ∈ Ioc y U, 0 < f z) := by
  constructor
  · rintro z ⟨a,b⟩
    by_contra! h
    have sub : Icc L z ⊆ Icc L U := Icc_subset_Icc le_rfl (b.le.trans hx.1.1.2)
    obtain ⟨w,hw,he⟩ := intermediate_value_Icc a (cont.mono sub) (show (0:ℝ) ∈ Icc (f L) (f z) from ⟨hl.le,h⟩)
    exact b.not_ge ((hx.2 (show w ∈ rootsOn f from ⟨sub hw,he⟩)).trans hw.2)
  · rintro z ⟨a,b⟩
    by_contra! h
    have sub : Icc z U ⊆ Icc L U := Icc_subset_Icc (hy.1.1.1.trans a.le) le_rfl
    obtain ⟨w,hw,he⟩ := intermediate_value_Icc b (cont.mono sub) (show (0:ℝ) ∈ Icc (f z) (f U) from ⟨h,hu.le⟩)
    exact a.not_ge (hw.1.trans (hy.2 (show w ∈ rootsOn f from ⟨sub hw,he⟩)))

theorem derivative_from_curvature (f : ℝ → ℝ)
    (a : f L ∈ Icc (-3.4/10^10 : ℝ) (-3.2/10^10))
    (b : f U ∈ Icc (3.1/10^10 : ℝ) (3.4/10^10))
    (cont : ContinuousOn f (Icc L U)) (diff : DifferentiableOn ℝ f (Ioo L U))
    (smooth : ∀ x ∈ Ioo L U, DifferentiableAt ℝ (deriv f) x)
    (bound : ∀ x ∈ Ioo L U, |deriv (deriv f) x| ≤ 7*10^10) :
    ∀ x ∈ Ioo L U, 0.7 ≤ deriv f x := by
  have lu : L < U := by unfold L U; norm_num
  obtain ⟨c,hc,h⟩ := exists_deriv_eq_slope f lu cont diff
  have d := (secant_bounds f a b).1
  rw [← h] at d
  intro x hx
  have e := (convex_Ioo L U).norm_image_sub_le_of_norm_deriv_le smooth
    (C := (7*10^10 : ℝ)) (by simpa only [Real.norm_eq_abs] using bound) hc hx
  rw [Real.norm_eq_abs, Real.norm_eq_abs] at e
  have t : |x-c| ≤ 9/10^11 := by
    rw [← bracket_width]
    exact abs_le.mpr ⟨by linarith [hc.2,hx.1],by linarith [hc.1,hx.2]⟩
  linarith [(abs_le.mp e).1]

theorem mono_from_curvature (f : ℝ → ℝ)
    (a : f L ∈ Icc (-3.4/10^10 : ℝ) (-3.2/10^10))
    (b : f U ∈ Icc (3.1/10^10 : ℝ) (3.4/10^10))
    (cont : ContinuousOn f (Icc L U)) (diff : DifferentiableOn ℝ f (Ioo L U))
    (smooth : ∀ x ∈ Ioo L U, DifferentiableAt ℝ (deriv f) x)
    (bound : ∀ x ∈ Ioo L U, |deriv (deriv f) x| ≤ 7*10^10) :
    StrictMonoOn f (Icc L U) := by
  refine strictMonoOn_of_deriv_pos (convex_Icc L U) cont ?_
  rw [interior_Icc]
  intro x hx
  exact lt_of_lt_of_le (by norm_num) (derivative_from_curvature f a b cont diff smooth bound x hx)


theorem soft_decreasing (s : ℝ → ℝ)
    (h : ContinuousOn s (Icc L U))
    (ds : ∀ x ∈ Ioo L U, deriv s x < -6.163) :
    StrictAntiOn s (Icc L U) := by
  refine strictAntiOn_of_deriv_neg (convex_Icc L U) h ?_
  rw [interior_Icc]
  intro x hx
  linarith [ds x hx]

theorem mono_from_soft (c s : ℝ → ℝ)
    (cc : ContinuousOn c (Icc L U)) (cs : ContinuousOn s (Icc L U))
    (dc : ∀ x ∈ Ioo L U, -6 ≤ deriv c x)
    (dca : ∀ x ∈ Ioo L U, DifferentiableAt ℝ c x)
    (ds : ∀ x ∈ Ioo L U, deriv s x < -6.163) :
    StrictMonoOn (raw c s) (Icc L U) := by
  change StrictMonoOn (fun x => c x - s x) (Icc L U)
  refine strictMonoOn_of_deriv_pos (convex_Icc L U) (cc.sub cs) ?_
  rw [interior_Icc]
  intro x hx
  have ha : DifferentiableAt ℝ s x := by
    by_contra hn
    linarith [deriv_zero_of_not_differentiableAt hn,ds x hx]
  rw [deriv_fun_sub (dca x hx) ha]
  linarith [dc x hx,ds x hx]

theorem optical_secant (c : ℝ → ℝ)
    (a : c L ∈ Icc (0.38192636891230:ℝ) 0.38192636891370)
    (b : c U ∈ Icc (0.38192636901132:ℝ) 0.38192636901268) :
    1.08 < (c U-c L)/(U-L) ∧ (c U-c L)/(U-L) < 1.12 := by
  rw [bracket_width, lt_div_iff₀ (by norm_num : (0:ℝ) < 9/10^11),
    div_lt_iff₀ (by norm_num : (0:ℝ) < 9/10^11)]
  constructor <;> linarith [a.1,a.2,b.1,b.2]

theorem optical_derivative_if_curvature (c : ℝ → ℝ)
    (a : c L ∈ Icc (0.38192636891230:ℝ) 0.38192636891370)
    (b : c U ∈ Icc (0.38192636901132:ℝ) 0.38192636901268)
    (cont : ContinuousOn c (Icc L U)) (diff : DifferentiableOn ℝ c (Ioo L U))
    (smooth : ∀ x ∈ Ioo L U, DifferentiableAt ℝ (deriv c) x)
    (bound : ∀ x ∈ Ioo L U, |deriv (deriv c) x| ≤ 7*10^10) :
    ∀ x ∈ Ioo L U, -6 ≤ deriv c x := by
  have lu : L < U := by unfold L U; norm_num
  obtain ⟨y,hy,h⟩ := exists_deriv_eq_slope c lu cont diff
  have d := (optical_secant c a b).1
  rw [← h] at d
  intro x hx
  have e := (convex_Ioo L U).norm_image_sub_le_of_norm_deriv_le smooth
    (C := (7*10^10 : ℝ)) (by simpa only [Real.norm_eq_abs] using bound) hy hx
  rw [Real.norm_eq_abs, Real.norm_eq_abs] at e
  have t : |x-y| ≤ 9/10^11 := by
    rw [← bracket_width]
    exact abs_le.mpr ⟨by linarith [hy.2,hx.1],by linarith [hy.1,hx.2]⟩
  linarith [(abs_le.mp e).1]


theorem certified_derivative (c s : ℝ → ℝ)
    (hc : ∀ x ∈ Ioo L U, deriv c x ∈ Icc (0.90:ℝ) 1.30)
    (hs : ∀ x ∈ Ioo L U, deriv s x ∈ Icc (-6.164:ℝ) (-6.163)) :
    ∀ x ∈ Ioo L U, 7.06 < deriv (raw c s) x ∧ deriv (raw c s) x < 7.47 := by
  intro x hx
  obtain ⟨cl,cu⟩ := hc x hx
  obtain ⟨sl,su⟩ := hs x hx
  have c' : DifferentiableAt ℝ c x := by
    by_contra hn
    linarith [deriv_zero_of_not_differentiableAt hn]
  have s' : DifferentiableAt ℝ s x := by
    by_contra hn
    linarith [deriv_zero_of_not_differentiableAt hn]
  unfold raw
  rw [deriv_fun_sub c' s']
  constructor <;> linarith

theorem certified_monotonicity (c s : ℝ → ℝ)
    (cont : ContinuousOn (raw c s) (Icc L U))
    (hc : ∀ x ∈ Ioo L U, deriv c x ∈ Icc (0.90:ℝ) 1.30)
    (hs : ∀ x ∈ Ioo L U, deriv s x ∈ Icc (-6.164:ℝ) (-6.163)) :
    StrictMonoOn (raw c s) (Icc L U) := by
  refine strictMonoOn_of_deriv_pos (convex_Icc L U) cont ?_
  rw [interior_Icc]
  intro x hx
  linarith [(certified_derivative c s hc hs x hx).1]

theorem unique_crossing (c s : ℝ → ℝ)
    (cont : ContinuousOn (raw c s) (Icc L U))
    (hl : raw c s L < 0) (hu : 0 < raw c s U)
    (hc : ∀ x ∈ Ioo L U, deriv c x ∈ Icc (0.90:ℝ) 1.30)
    (hs : ∀ x ∈ Ioo L U, deriv s x ∈ Icc (-6.164:ℝ) (-6.163)) :
    ∃! x, x ∈ Ioo L U ∧ raw c s x = 0 := by
  refine unique_if_derivative _ _ _ (by unfold L U; norm_num) cont hl hu ?_
  rw [interior_Icc]
  intro x hx
  linarith [(certified_derivative c s hc hs x hx).1]

theorem sign_change_at_root (f : ℝ → ℝ) (x : ℝ) (hx : x ∈ Ioo L U)
    (zero : f x = 0) (mono : StrictMonoOn f (Icc L U)) :
    (∀ y ∈ Ico L x, f y < 0) ∧ (∀ y ∈ Ioc x U, 0 < f y) := by
  have xx := Ioo_subset_Icc_self hx
  constructor
  · intro y hy
    exact (mono (show y ∈ Icc L U from ⟨hy.1,hy.2.le.trans xx.2⟩) xx hy.2).trans_eq zero
  · intro y hy
    exact zero.symm.trans_lt (mono xx (show y ∈ Icc L U from ⟨xx.1.trans hy.1.le,hy.2⟩) hy.1)

noncomputable def L12 : ℝ := 0.9492117795055
noncomputable def U12 : ℝ := 0.9492117795065

theorem twelve_digit_root (f : ℝ → ℝ)
    (cont : ContinuousOn f (Icc L U)) (mono : StrictMonoOn f (Icc L U))
    (hl : f L12 < 0) (hu : 0 < f U12) :
    ∃ x ∈ Ioo L U, f x = 0 ∧ |x-0.949211779506| < 1/(2*10^12) ∧
      ∀ y ∈ Icc L U, f y = 0 → y = x := by
  have l : L < L12 := by unfold L L12; norm_num
  have u : U12 < U := by unfold U U12; norm_num
  obtain ⟨x,hx,h0⟩ := crossing f L12 U12 (by unfold L12 U12; norm_num)
    (cont.mono (Icc_subset_Icc l.le u.le)) hl hu
  have mem : x ∈ Ioo L U := ⟨l.trans hx.1,hx.2.trans u⟩
  refine ⟨x,mem,h0,?_,?_⟩
  · rcases hx with ⟨a,b⟩
    unfold L12 at a
    unfold U12 at b
    rw [abs_lt]
    constructor <;> linarith
  · intro y hy ey
    exact mono.injOn hy (Ioo_subset_Icc_self mem) (ey.trans h0.symm)

end KerrScreen
