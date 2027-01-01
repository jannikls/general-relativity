import Mathlib

/-! Conditional analytic and algebraic core of the periodic certificate.
The difference of theta functions uses the heat variable u, i.e. argument 1/u.
All external analytic inputs are explicit arguments. -/
noncomputable section
open Real MeasureTheory Set Filter
namespace Audit
set_option maxHeartbeats 700000
variable {x y z a b u t k d w L B : ℝ}

theorem norm_split (x y p q : ℝ) :
    (p+q*x)^2+(q*y)^2 = p^2+2*p*q*x+q^2*(x^2+y^2) := by ring

theorem norm_positive (hy : 0 < y) (p q : ℝ) (h : p ≠ 0 ∨ q ≠ 0) :
    0 < ((p+q*x)^2+(q*y)^2)/y := by
  apply div_pos _ hy
  by_cases hq : q = 0
  · have hp := h.resolve_right (not_not.mpr hq)
    simpa [hq] using sq_pos_of_ne_zero hp
  · exact add_pos_of_nonneg_of_pos (sq_nonneg _) (sq_pos_of_ne_zero (mul_ne_zero hq hy.ne'))

theorem hex_norm (p q : ℝ) (hy : y^2 = 3/4) :
    (p+q/2)^2+(q*y)^2 = p^2+p*q+q^2 := by rw [mul_pow,hy]; ring

theorem hex_shell_lower (p q : ℝ) : (p^2+q^2)/2 ≤ p^2+p*q+q^2 := by
  nlinarith [sq_nonneg (p+q)]

theorem fundamental_height (hx : x^2 ≤ 1/4) (hr : 1 ≤ x^2+y^2) : 3/4 ≤ y^2 := by linarith

theorem translation (p q n : ℝ) : p+q*(x+n) = (p+n*q)+q*x := by ring

theorem inversion_norm (p q : ℝ) (hy : 0 < y) :
    ((p+q*(-x/(x^2+y^2)))^2+(q*(y/(x^2+y^2)))^2)/(y/(x^2+y^2)) =
    ((-q+p*x)^2+(p*y)^2)/y := by
  have hn : 0 < x^2+y^2 := by positivity
  field_simp
  ring

theorem heat_tangent (a b k : ℝ) :
    exp (-k*a) - k * exp (-k*a) * (b-a) ≤ exp (-k*b) := by
  have h := mul_le_mul_of_nonneg_right (Real.add_one_le_exp (-k*b - -k*a)) (exp_pos (-k*a)).le
  rw [← Real.exp_add,sub_add_cancel] at h
  linarith

theorem heat_decreasing (hk : 0 ≤ k) (h : a ≤ b) : exp (-k*b) ≤ exp (-k*a) := by
  exact exp_le_exp.mpr (mul_le_mul_of_nonpos_left h (by linarith))

theorem heat_strict (hk : 0 < k) (h : a < b) : exp (-k*b) < exp (-k*a) := by
  exact exp_lt_exp.mpr (mul_lt_mul_of_neg_left h (by linarith))

theorem heat_convex (k : ℝ) : ConvexOn ℝ univ (fun s : ℝ => exp (-k*s)) := by
  refine ⟨convex_univ, ?_⟩
  intro x _ y _ a b ha hb hab
  have h := convexOn_exp.2 (mem_univ (-k*x)) (mem_univ (-k*y)) ha hb hab
  simp only [smul_eq_mul] at h ⊢
  convert h using 2 ; ring

variable {ι : Type*}
def weight (s : Finset ι) (n r : ι → ℝ) (c a : ℝ) :=
  (∑ i ∈ s, n i * exp (-(r i)*a)) - c

def decay (s : Finset ι) (n r : ι → ℝ) (a : ℝ) :=
  ∑ i ∈ s, n i * r i * exp (-(r i)*a)

theorem decay_nonneg (s : Finset ι) (n r : ι → ℝ)
    (hn : ∀ i, 0 ≤ n i) (hr : ∀ i, 0 ≤ r i) : 0 ≤ decay s n r a :=
  Finset.sum_nonneg fun i _ => mul_nonneg (mul_nonneg (hn i) (hr i)) (exp_pos _).le

theorem spectrum_tangent (s : Finset ι) (n r : ι → ℝ) (c a b : ℝ)
    (hn : ∀ i, 0 ≤ n i) :
    weight s n r c a - decay s n r a * (b-a) ≤ weight s n r c b := by
  unfold weight decay
  rw [sub_right_comm,Finset.sum_mul,← Finset.sum_sub_distrib]
  refine sub_le_sub ?_ (le_refl c)
  exact Finset.sum_le_sum fun i _ => by
    nlinarith only [mul_le_mul_of_nonneg_left (heat_tangent a b (r i)) (hn i)]

theorem spectrum_decreasing (s : Finset ι) (n r : ι → ℝ) (c : ℝ)
    (hn : ∀ i, 0 ≤ n i) (hr : ∀ i, 0 ≤ r i) : Antitone (weight s n r c) := by
  intro a b hab
  exact sub_le_sub (Finset.sum_le_sum fun i _ =>
    mul_le_mul_of_nonneg_left (heat_decreasing (hr i) hab) (hn i)) (le_refl c)

theorem spectrum_convex (s : Finset ι) (n r : ι → ℝ) (c : ℝ)
    (hn : ∀ i, 0 ≤ n i) : ConvexOn ℝ univ (weight s n r c) := by
  refine ⟨convex_univ, ?_⟩
  intro x _ y _ a b ha hb hab
  simp only [smul_eq_mul]
  have h := mul_le_mul_of_nonneg_left (spectrum_tangent s n r c (a*x+b*y) x hn) ha
  have g := mul_le_mul_of_nonneg_left (spectrum_tangent s n r c (a*x+b*y) y hn) hb
  have e : a*(x-(a*x+b*y))+b*(y-(a*x+b*y)) = 0 := by
    linear_combination -(a*x+b*y)*hab
  linear_combination h + g + decay s n r (a*x+b*y)*e - weight s n r c (a*x+b*y)*hab

def fold (W : ℝ → ℝ) (a u : ℝ) := W (a*u)/u^3 + W (a/u)
def raw (D W : ℝ → ℝ) (a u : ℝ) := D u * W (a*u)/u^3
def unit (u : ℝ) := 1/u^3+1

theorem invert_tail (g : ℝ → ℝ) :
    (∫ x in Ioi (1:ℝ), g x) = ∫ u in Ioo (0:ℝ) 1, (u^2)⁻¹ * g u⁻¹ := by
  have h := integral_comp_rpow_Ioi ((Ioi (1:ℝ)).indicator g) (p := -1) (by norm_num)
  rw [setIntegral_indicator measurableSet_Ioi, inter_eq_right.mpr (Ioi_subset_Ioi (by norm_num : (0:ℝ) ≤ 1))] at h
  rw [← h, ← inter_eq_self_of_subset_right (Ioo_subset_Ioi_self : Ioo (0:ℝ) 1 ⊆ Ioi 0),
    ← setIntegral_indicator measurableSet_Ioo]
  refine setIntegral_congr_fun measurableSet_Ioi ?_
  intro u hu
  have hu' : 0 < u := hu
  dsimp only
  rw [show (-1:ℝ)-1 = -2 by norm_num,rpow_neg hu'.le,rpow_two,rpow_neg_one]
  by_cases hz : u < 1
  · simp [indicator_of_mem,hu',hz,(one_lt_inv₀ hu').mpr hz]
  · simp [indicator_of_notMem,hz,mt (one_lt_inv₀ hu').mp hz]

theorem dual_difference (D E : ℝ → ℝ)
    (hD : D u⁻¹ = (D u+1)/u-1) (hE : E u⁻¹ = (E u+1)/u-1) :
    D u⁻¹ - E u⁻¹ = (D u-E u)/u := by rw [hD,hE]; ring

theorem reciprocal_kernel (D W : ℝ → ℝ) (hu : 0 < u) (hd : D u⁻¹ = D u/u) :
    (u^2)⁻¹ * raw D W a u⁻¹ = D u * W (a/u) := by
  unfold raw
  rw [hd,← div_eq_mul_inv]
  field_simp

theorem folded_tail (D W : ℝ → ℝ) (a : ℝ)
    (hd : ∀ u ∈ Ioo (0:ℝ) 1, D u⁻¹ = D u/u) :
    (∫ u in Ioi (1:ℝ), raw D W a u) = ∫ u in Ioo (0:ℝ) 1, D u * W (a/u) := by
  rw [invert_tail]
  exact setIntegral_congr_fun measurableSet_Ioo fun u hu => reciprocal_kernel D W hu.1 (hd u hu)

theorem folded_integral (D W : ℝ → ℝ) (a : ℝ)
    (hd : ∀ u ∈ Ioo (0:ℝ) 1, D u⁻¹ = D u/u)
    (hr : IntegrableOn (raw D W a) (Ioi 0))
    (ht : IntegrableOn (fun u => D u * W (a/u)) (Ioo 0 1)) :
    (∫ u in Ioi (0:ℝ), raw D W a u) = ∫ u in Ioo (0:ℝ) 1, D u * fold W a u := by
  have hl := hr.mono_set (Ioc_subset_Ioi_self : Ioc (0:ℝ) 1 ⊆ Ioi 0)
  have hh := hr.mono_set (Ioi_subset_Ioi (by norm_num : (0:ℝ) ≤ 1))
  have ds : Disjoint (Ioc (0:ℝ) 1) (Ioi 1) := disjoint_left.mpr fun _ h g => (not_lt.mpr h.2) g
  have un : Ioc (0:ℝ) 1 ∪ Ioi 1 = Ioi 0 := by ext; simp
  have h := setIntegral_union ds measurableSet_Ioi hl hh
  rw [un,folded_tail D W a hd,integral_Ioc_eq_integral_Ioo] at h
  rw [h,← integral_add (hr.mono_set Ioo_subset_Ioi_self) ht]
  apply setIntegral_congr_fun measurableSet_Ioo
  intro u _
  unfold raw fold
  ring

theorem barycentre (hu : 0 < u) :
    (1/(1+u))*(a*u)+(u/(1+u))*(a/u) = a := by field_simp; ring

theorem jensen_pair {W : ℝ → ℝ} (hc : ConvexOn ℝ univ W) (hu : 0 < u) :
    (1+u)*W a ≤ W (a*u)+u*W (a/u) := by
  have h := hc.2 (mem_univ (a*u)) (mem_univ (a/u)) (by positivity : 0 ≤ 1/(1+u))
    (by positivity : 0 ≤ u/(1+u)) (by field_simp)
  simp only [smul_eq_mul,barycentre hu] at h
  field_simp at h
  rw [mul_comm u a] at h
  linarith

theorem folded_gap {W : ℝ → ℝ} (hc : ConvexOn ℝ univ W) (hm : Antitone W)
    (ha : 0 ≤ a) (hu : 0 < u) (hl : u ≤ 1) :
    W a * unit u ≤ fold W a u := by
  have h := jensen_pair (a:=a) hc hu
  have g := hm (show a*u ≤ a by nlinarith)
  have t := mul_nonneg (sub_nonneg.mpr g) (show 0 ≤ 1-u^2 by nlinarith)
  unfold unit fold
  field_simp
  rw [mul_comm u a]
  nlinarith only [t,mul_le_mul_of_nonneg_left h (sq_nonneg u)]

theorem unit_positive (hu : 0 < u) : 0 < unit u := by unfold unit; positivity

theorem folded_nonnegative {W : ℝ → ℝ} (hc : ConvexOn ℝ univ W) (hm : Antitone W)
    (ha : 0 ≤ a) (hw : 0 ≤ W a) (hu : 0 < u) (hl : u ≤ 1) : 0 ≤ fold W a u :=
  (mul_nonneg hw (unit_positive hu).le).trans (folded_gap hc hm ha hu hl)

theorem folded_positive {W : ℝ → ℝ} (hc : ConvexOn ℝ univ W) (hm : Antitone W)
    (ha : 0 ≤ a) (hw : 0 < W a) (hu : 0 < u) (hl : u ≤ 1) : 0 < fold W a u :=
  (mul_pos hw (unit_positive hu)).trans_le (folded_gap hc hm ha hu hl)

theorem integrated_gap (D W : ℝ → ℝ) (hc : ConvexOn ℝ univ W) (hm : Antitone W)
    (ha : 0 ≤ a) (mont : ∀ u ∈ Ioo (0:ℝ) 1, 0 ≤ D u)
    (hi : IntegrableOn (fun u => D u * unit u) (Ioo 0 1))
    (hf : IntegrableOn (fun u => D u * fold W a u) (Ioo 0 1)) :
    W a * (∫ u in Ioo (0:ℝ) 1, D u * unit u) ≤
    ∫ u in Ioo (0:ℝ) 1, D u * fold W a u := by
  rw [← integral_const_mul]
  refine setIntegral_mono_on (hi.const_mul _) hf measurableSet_Ioo ?_
  intro u hu
  simpa only [mul_left_comm (D u) (W a)] using
    mul_le_mul_of_nonneg_left (folded_gap hc hm ha hu.1 hu.2.le) (mont u hu)

theorem epstein_strict (D : ℝ → ℝ) (mont : ∀ u ∈ Ioo (0:ℝ) 1, 0 < D u)
    (hi : IntegrableOn (fun u => D u * unit u) (Ioo 0 1)) :
    0 < ∫ u in Ioo (0:ℝ) 1, D u * unit u := by
  have pos : ∀ u ∈ Ioo (0:ℝ) 1, 0 < D u * unit u := fun u h => mul_pos (mont u h) (unit_positive h.1)
  have hn : 0 ≤ᵐ[volume.restrict (Ioo (0:ℝ) 1)] (fun u => D u * unit u) := by
    filter_upwards [ae_restrict_mem measurableSet_Ioo] with u hu using (pos u hu).le
  rw [integral_pos_iff_support_of_nonneg_ae hn hi]
  have sub : Ioo (0:ℝ) 1 ⊆ Function.support (fun u => D u * unit u) := fun u hu => (pos u hu).ne'
  apply lt_of_lt_of_le _ (measure_mono sub)
  rw [Measure.restrict_apply measurableSet_Ioo,inter_self,Real.volume_Ioo]
  norm_num

theorem unique_hex (D W : ℝ → ℝ) (hc : ConvexOn ℝ univ W) (hm : Antitone W)
    (ha : 0 ≤ a) (hw : 0 < W a)
    (mont : ∀ u ∈ Ioo (0:ℝ) 1, 0 < D u)
    (hd : ∀ u ∈ Ioo (0:ℝ) 1, D u⁻¹ = D u/u)
    (hr : IntegrableOn (raw D W a) (Ioi 0))
    (ht : IntegrableOn (fun u => D u * W (a/u)) (Ioo 0 1))
    (hi : IntegrableOn (fun u => D u * unit u) (Ioo 0 1))
    (hf : IntegrableOn (fun u => D u * fold W a u) (Ioo 0 1)) :
    0 < ∫ u in Ioi (0:ℝ), raw D W a u := by
  rw [folded_integral D W a hd hr ht]
  exact (mul_pos hw (epstein_strict D mont hi)).trans_le
    (integrated_gap D W hc hm ha (fun u hu => (mont u hu).le) hi hf)


theorem strict_boundary {W : ℝ → ℝ} (hc : ConvexOn ℝ univ W) (hm : StrictAnti W)
    (ha : 0 < a) (hw : W a = 0) (hu : 0 < u) (hl : u < 1) : 0 < fold W a u := by
  have h := jensen_pair (a:=a) hc hu
  have g := hm (show a*u < a by nlinarith)
  rw [hw] at h g
  have t := mul_pos g (show 0 < 1-u^2 by nlinarith)
  unfold fold
  field_simp
  nlinarith only [t,mul_le_mul_of_nonneg_left h (sq_nonneg u)]

theorem heat_integral_tangent {μ : Measure ℝ} (r : ℝ → ℝ)
    (ha : Integrable (fun s => exp (-r s*a)) μ)
    (hb : Integrable (fun s => exp (-r s*b)) μ)
    (hk : Integrable (fun s => r s * exp (-r s*a)) μ) :
    (∫ s, exp (-r s*a) ∂μ) - (∫ s, r s * exp (-r s*a) ∂μ) * (b-a) ≤
    ∫ s, exp (-r s*b) ∂μ := by
  rw [← integral_mul_const,← integral_sub ha (hk.mul_const _)]
  exact integral_mono (ha.sub (hk.mul_const _)) hb (fun s => heat_tangent _ _ _)

theorem heat_integral_monotone {μ : Measure ℝ} (r : ℝ → ℝ) (hr : ∀ s, 0 ≤ r s)
    (ha : Integrable (fun s => exp (-r s*a)) μ)
    (hb : Integrable (fun s => exp (-r s*b)) μ) (h : a ≤ b) :
    (∫ s, exp (-r s*b) ∂μ) ≤ ∫ s, exp (-r s*a) ∂μ :=
  integral_mono hb ha (fun s => heat_decreasing (hr s) h)

theorem curvature_transfer (I K : ℝ → ℝ) (c : ℝ)
    (h : I a - K a*(b-a) ≤ I b) :
    (2*L*a^2+I a-c)+(4*L*a-K a)*(b-a)+2*L*(b-a)^2 ≤ 2*L*b^2+I b-c := by
  linarith

theorem square_remainder (h : 0 < L) (g x : ℝ) :
    -(g^2/(8*L)) ≤ g*x+2*L*x^2 := by
  rw [neg_le,le_div_iff₀ (by positivity : 0 < 8*L)] ; nlinarith [sq_nonneg (g+4*L*x)]

theorem global_certificate (h : 0 < L) (v g x F : ℝ)
    (ht : v+g*x+2*L*x^2 ≤ F) (hs : 0 < v-g^2/(8*L)) : 0 < F := by
  linarith [square_remainder h g x]

theorem stationary_uniqueness (h : 0 < L) (ha : a ≠ b) (F : ℝ → ℝ)
    (ht : F a+2*L*(b-a)^2 ≤ F b) : F a < F b := by
  have p := mul_pos (show 0 < 2*L by positivity) (sq_pos_of_ne_zero (sub_ne_zero.mpr ha.symm))
  linarith

theorem derivative_localization (h : 0 < L) (g : ℝ)
    (ht : 4*L*(b-a)^2 ≤ g*(b-a)) : |b-a| ≤ |g|/(4*L) := by
  rw [le_div_iff₀ (by positivity : 0 < 4*L)]
  rcases le_total b a with hba|hab
  · rw [abs_of_nonpos (by linarith : b-a ≤ 0)]
    by_contra! hbad
    have := mul_lt_mul_of_pos_right (show (b-a)*(4*L) < g by linarith [neg_le_abs g])
      (show 0 < a-b by nlinarith [abs_nonneg g])
    nlinarith
  · rw [abs_of_nonneg (by linarith : 0 ≤ b-a)]
    by_contra! hbad
    have := mul_lt_mul_of_pos_right (show g < (b-a)*(4*L) by linarith [le_abs_self g])
      (show 0 < b-a by nlinarith [abs_nonneg g])
    nlinarith

theorem descending_root (h : 0 < L) (F g : ℝ) (hab : a < b)
    (hn : F < 0) (ht : g*(b-a)+2*L*(b-a)^2 ≤ F) : g < 0 := by
  by_contra! hh
  have p := mul_nonneg hh (sub_nonneg.mpr hab.le)
  nlinarith [mul_nonneg h.le (sq_nonneg (b-a))]

theorem root_exists (F : ℝ → ℝ) (h : a ≤ b) (hf : ContinuousOn F (Icc a b))
    (ha : 0 < F a) (hb : F b < 0) : ∃ t ∈ Icc a b, F t = 0 :=
  intermediate_value_Icc' h hf ⟨hb.le,ha.le⟩

theorem root_sign_transfer (_hb : 0 < B) (hf : x = 0)
    (h : 4*B*x+2*B^2*y < 0) : y < 0 := by
  subst x
  by_contra! hn
  nlinarith [mul_nonneg (sq_nonneg B) hn]

theorem first_contact {T : Type*} (F : ℝ → T → ℝ) (hp : 0 < a)
    (hc : ∀ t, ContinuousAt (fun b => F b t) a)
    (h : ∀ b, 0 < b → b < a → ∀ t, 0 < F b t)
    (t₀ : T) (hz : F a t₀ = 0) (t : T) : F a t₀ ≤ F a t := by
  rw [hz]
  have hl : Tendsto (fun b => F b t) (nhdsWithin a (Iio a)) (nhds (F a t)) :=
    (hc t).tendsto.mono_left nhdsWithin_le_nhds
  refine ge_of_tendsto hl ?_
  filter_upwards [Ioo_mem_nhdsLT hp] with b hb using (h b hb.1 hb.2 t).le

theorem strip_intercept (h : w - k*(a-t) ≤ x) : w+k*(t-B)-k*(a-B) ≤ x := by linarith

theorem strip_square (h : 0 < L) (w d k x : ℝ) :
    d*(w-k^2*d/(8*L)) ≤ 2*L*x^2 + d*(w-k*x) := by
  have hs := square_remainder h (-d*k) x
  convert (add_le_add_right hs (d*w)) using 1 <;> ring

theorem strip_margin (h : 0 < L) (hd : d ≤ z) (hp : 0 < w-k^2*z/(8*L)) :
    0 < w-k^2*d/(8*L) := by
  have g := div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hd (sq_nonneg k))
    (show 0 ≤ 8*L by positivity)
  linarith

theorem strict_strip (h : 0 < L) (hd : 0 < d) (hdz : d ≤ z)
    (hp : 0 < w-k^2*z/(8*L)) (hex other W : ℝ)
    (hh : 2*L*(a-B)^2 ≤ hex) (hg : W*d ≤ other-hex)
    (ht : w-k*(a-B) ≤ W) : 0 < other := by
  have p := mul_pos hd (strip_margin h hdz hp)
  linarith [strip_square h w d k (a-B),mul_le_mul_of_nonneg_right ht hd.le]

theorem massless_majorant (S T : ℝ) (h : S ≤ T) : S-x ≤ T-x := by linarith

theorem interval_envelope (F : ℝ → ℝ) (hc : ConvexOn ℝ (Icc a b) F)
    (ha : F a ≤ z) (hb : F b ≤ z) (h : x ∈ Icc a b) : F x ≤ z := by
  have hab := h.1.trans h.2
  rcases hab.eq_or_lt with he|hl
  · have eq : x = a := by linarith [h.1,h.2]
    rwa [eq]
  let r := (b-x)/(b-a)
  have hr : 0 ≤ r := div_nonneg (sub_nonneg.mpr h.2) (by linarith)
  have hr' : r ≤ 1 := (div_le_one (by linarith : 0 < b-a)).mpr (by linarith [h.1])
  have e : r*a+(1-r)*b = x := by unfold r; field_simp; ring
  have p := hc.2 (left_mem_Icc.mpr hab) (right_mem_Icc.mpr hab) hr (sub_nonneg.mpr hr') (by ring)
  simp only [smul_eq_mul,e] at p
  nlinarith [mul_le_mul_of_nonneg_left ha hr,mul_le_mul_of_nonneg_left hb (sub_nonneg.mpr hr')]

theorem deficit_positive (hn : 0 ≤ x) (hb : x ≤ 4) (ht : 0 ≤ t) :
    0 ≤ 4-x*exp (-t) := by
  have h : exp (-t) ≤ 1 := exp_le_one_iff.mpr (by linarith)
  nlinarith

theorem deficit_row (h : 0 ≤ d) (hθ : x ≤ 1) : -(d*1) ≤ -(d*x) := by nlinarith

theorem harmonic_drop (h : 0 ≤ x) (hy : x ≤ y) :
    (1+x)*exp (-x) - (1+y)*exp (-y) ≤ (y^2-x^2)/2*exp (-x) := by
  -- sharpen the linear tangent by integrating t exp(-t)
  let F : ℝ → ℝ := fun t => (1+t)*exp (-t)+t^2/2*exp (-x)
  have mon : MonotoneOn F (Ici x) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ici x) (by unfold F; fun_prop)
      (by unfold F; fun_prop) ?_
    intro t ht
    have ht' : x ≤ t := interior_subset ht
    have hder : HasDerivAt F (-t*exp (-t)+t*exp (-x)) t := by
      unfold F
      convert (((((hasDerivAt_id' t).const_add 1).mul (hasDerivAt_id' t).neg.exp)).add
        ((((hasDerivAt_id' t).pow 2).div_const 2).mul_const (exp (-x)))) using 1
      simp only [Pi.neg_apply]
      ring
    rw [hder.deriv]
    nlinarith [mul_le_mul_of_nonneg_left (exp_le_exp.mpr (neg_le_neg ht')) (h.trans ht')]
  have m := mon (show x ∈ Ici x from le_refl x) (show y ∈ Ici x from hy) hy
  unfold F at m
  linarith

theorem harmonic_multiple (q j : ℕ) (hq : 1 ≤ q) (hj : 1 ≤ j) :
    q+j-1 ≤ q*j := by
  have := Nat.mul_le_mul_right (j-1) hq
  simp only [Nat.mul_sub_left_distrib,one_mul,mul_one] at this
  have hh : q ≤ q*j := by simpa using Nat.mul_le_mul_left q hj
  omega

theorem cusp_global (F V R : ℝ) (h : 0 < L) (v g x : ℝ)
    (hF : V-R ≤ F) (ht : v+g*x+2*L*x^2 ≤ V-R) (hs : 0 < v-g^2/(8*L)) :
    0 < F := (global_certificate h v g x (V-R) ht hs).trans_le hF

theorem full_domain (F : ℝ) (inside : y ≤ z → 0 < F) (outside : z ≤ y → 0 < F) :
    0 < F := (le_total y z).elim inside outside

theorem twist_term (ha : 0 ≤ a) (t : ℝ) : Real.cos t * a ≤ a :=
  mul_le_of_le_one_left ha (Real.cos_le_one t)

theorem twist_sum {f θ : ι → ℝ} (hp : ∀ i, 0 ≤ f i) (hf : Summable f)
    (hg : Summable (fun i => Real.cos (θ i)*f i)) :
    ∑' i, Real.cos (θ i)*f i ≤ ∑' i, f i :=
  hg.tsum_le_tsum (fun i => twist_term (hp i) _) hf

theorem periodic_retained {T : Type*} (bad : T → Prop) (s : Set T)
    (p : T) (hp : p ∈ s) (h : bad p) : ¬ ∀ t ∈ s, ¬ bad t :=
  fun hc => hc p hp h

theorem phase_average (u : ℝ) : (1-30*u^2*(1-u)^2)*12-4 = 8-360*(u*(1-u))^2 := by ring

theorem phase_uv (h : (u*(1-u))^2 < 1/45) :
    0 < 12*(1-30*u^2*(1-u)^2)-4 := by nlinarith [phase_average u]

theorem bf_nonnegative (hB : 0 < B) (h : x < 0) (hz : 0 ≤ z) :
    0 ≤ -2*y^2*z/(B*x) :=
  div_nonneg_of_nonpos (by nlinarith [mul_nonneg (sq_nonneg y) hz])
    (mul_nonpos_of_nonneg_of_nonpos hB.le h.le)

theorem trace_test (hB : B ≠ 0) (hx : x ≠ 0) (h : z = 2*B*x+B^2*y) :
    -2*z/(B*x) = -4-2*B*y/x := by rw [h]; field_simp; ring

theorem io_floor (hy : 0 ≤ y) (hz : 0 ≤ z) (hx : 0 ≤ x)
    (h1 : y^2=x^2+2484) (h2 : z^2=y^2-74.9) : 98.9 < x+y+z := by
  have : 49.83 < y := by nlinarith
  have : 49.08 < z := by nlinarith
  linarith

theorem no_sum (hy : 0 ≤ y) (hz : 0 ≤ z) (hx : 0 ≤ x) (hu : x ≤ 4.144)
    (h1 : y^2=x^2+74.9) (h2 : z^2=x^2+2513) : x+y+z < 64.05 := by
  have : x^2 ≤ 17.173 := by nlinarith
  have : y < 9.596 := by nlinarith
  have : z < 50.301 := by nlinarith
  linarith

theorem mass_monotone (hx : 0 ≤ x) (h : x ≤ y) : x^2+z ≤ y^2+z := by nlinarith

theorem density_monotone (ha : a ≤ b) : 2*a*x^2 ≤ 2*b*x^2 := by
  nlinarith [mul_le_mul_of_nonneg_right ha (sq_nonneg x)]

theorem cpl_peak (hp : 0 < x) (hk : 0 < k) : k*Real.log x + k*(1-x) ≤ 0 := by
  nlinarith [mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos hp) hk.le]

theorem cpl_scale : (1 - (-0.75+1)/(0.8:ℝ)) = 11/16 := by norm_num

theorem eh_coefficient : (2/45:ℚ)*(4/3+7/3)*(1/15)^2 = 22/30375 := by norm_num

theorem well_robust (h : 0 < L) (r e : ℝ) (hr : 9 ≤ r) (he : e ≤ L) :
    L-r*L+e < 0 := by nlinarith

theorem large_area_sign (_hd : 0 < d) (he : x < 4*d) : x-4*d < 0 := by linarith

theorem stationary_flat (h : 0 < B) (hz : x = 0) (hg : 4*B*x+2*B^2*y = 0) : y = 0 := by
  subst x
  have hh : 2*B^2*y = 0 := by linarith
  exact (mul_eq_zero.mp hh).resolve_left (by positivity)

end Audit
#print axioms Audit.norm_split
#print axioms Audit.norm_positive
#print axioms Audit.hex_norm
#print axioms Audit.hex_shell_lower
#print axioms Audit.fundamental_height
#print axioms Audit.translation
#print axioms Audit.inversion_norm
#print axioms Audit.heat_tangent
#print axioms Audit.heat_decreasing
#print axioms Audit.heat_strict
#print axioms Audit.heat_convex
#print axioms Audit.decay_nonneg
#print axioms Audit.spectrum_tangent
#print axioms Audit.spectrum_decreasing
#print axioms Audit.spectrum_convex
#print axioms Audit.invert_tail
#print axioms Audit.dual_difference
#print axioms Audit.reciprocal_kernel
#print axioms Audit.folded_tail
#print axioms Audit.folded_integral
#print axioms Audit.barycentre
#print axioms Audit.jensen_pair
#print axioms Audit.folded_gap
#print axioms Audit.unit_positive
#print axioms Audit.folded_nonnegative
#print axioms Audit.folded_positive
#print axioms Audit.integrated_gap
#print axioms Audit.epstein_strict
#print axioms Audit.unique_hex
#print axioms Audit.strict_boundary
#print axioms Audit.heat_integral_tangent
#print axioms Audit.heat_integral_monotone
#print axioms Audit.curvature_transfer
#print axioms Audit.square_remainder
#print axioms Audit.global_certificate
#print axioms Audit.stationary_uniqueness
#print axioms Audit.derivative_localization
#print axioms Audit.descending_root
#print axioms Audit.root_exists
#print axioms Audit.root_sign_transfer
#print axioms Audit.first_contact
#print axioms Audit.strip_intercept
#print axioms Audit.strip_square
#print axioms Audit.strip_margin
#print axioms Audit.strict_strip
#print axioms Audit.massless_majorant
#print axioms Audit.interval_envelope
#print axioms Audit.deficit_positive
#print axioms Audit.deficit_row
#print axioms Audit.harmonic_drop
#print axioms Audit.harmonic_multiple
#print axioms Audit.cusp_global
#print axioms Audit.full_domain
#print axioms Audit.twist_term
#print axioms Audit.twist_sum
#print axioms Audit.periodic_retained
#print axioms Audit.phase_average
#print axioms Audit.phase_uv
#print axioms Audit.bf_nonnegative
#print axioms Audit.trace_test
#print axioms Audit.io_floor
#print axioms Audit.no_sum
#print axioms Audit.mass_monotone
#print axioms Audit.density_monotone
#print axioms Audit.cpl_peak
#print axioms Audit.cpl_scale
#print axioms Audit.eh_coefficient
#print axioms Audit.well_robust
#print axioms Audit.large_area_sign
#print axioms Audit.stationary_flat
