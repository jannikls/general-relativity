import Mathlib
noncomputable section
namespace Soliton
open Real
set_option maxHeartbeats 1600000
-- x = rho - 1, t = 1 - cos(theta). Regular representatives across the axes.
def F (x t : ℝ) := x*(x+2) + 4*t*(2-t)
def A (x t : ℝ) := F x t + 10*(x+4*(2-t))
def B (x t : ℝ) := F x t + 18*(x+4*t)
def K (x t : ℝ) := x+6*t
def V (x t : ℝ) := A x t + 20*(2-t)
def G (x t : ℝ) := A x t - 18*(x+4*t+4)
def H (x t s : ℝ) := A x t + (A x t-G x t)*s
def HH (x t : ℝ) := H x t (2/3)*H x t (10/3)
def E (x t : ℝ) := (65*A x t*B x t-76*A x t*F x t+20*F x t*G x t)/9
def Z (x t : ℝ) := 13*F x t + 210*x - 600*t + 2160
def N (x t a b : ℝ) := 130*A x t*a^2 + 3120*V x t*a*b - G x t +
  3120*K x t*b + 1560*Z x t*b^2
def six (x t : ℝ) := N x t (3/22) (-1/110) / √(HH x t)
def four (x t : ℝ) := -F x t / √(E x t)
def W (x t : ℝ) := (x+1)^2+100*(x+1)+1443-4*(1-t)^2-320*(1-t)
def Patch (x t : ℝ) := 0 ≤ x ∧ 0 ≤ t ∧ t ≤ 2
theorem angular_chart (θ : ℝ) : 0 ≤ 1 - cos θ ∧ 1 - cos θ ≤ 2 := by
  constructor <;> linarith [cos_le_one θ, neg_one_le_cos θ]
theorem sine_chart (θ : ℝ) : (1-cos θ)*(2-(1-cos θ)) = sin θ ^ 2 := by
  nlinarith [sin_sq_add_cos_sq θ]
theorem regular_G (x t : ℝ) : B x t * G x t = A x t * F x t - 216*(K x t)^2 := by
  unfold G A B K F; ring
theorem shift_V (x t : ℝ) : V x t = F x t + 10*(x+6*(2-t)) := by
  unfold V A; ring
theorem regular_Z (x t : ℝ) : A x t*Z x t = E x t + 12*(V x t)^2 := by
  unfold Z E V G A B F; ring
theorem compact_det (x t : ℝ) : A x t * Z x t - 12*(V x t)^2 = E x t := by
  linarith [regular_Z x t]
theorem time_identity (x t : ℝ) :
  E x t * G x t + 1560*A x t*(K x t)^2 = HH x t * F x t := by
  unfold E HH H G A B K F; ring
theorem boost_product : ((1+2/3)*(1+10/3) : ℚ) = 65/9 := by norm_num
theorem fibre_product : ((2/3)*(10/3)*(27/5) : ℚ) = 12 := by norm_num
theorem radical_C : √216*√(65/9) = √1560 := by
  rw [← Real.sqrt_mul (by norm_num)]; norm_num
theorem radical_scale : √12*√1560 = 12*√130 := by
  rw [← Real.sqrt_mul (by norm_num), show (12*1560:ℝ) = 12^2*130 by norm_num,
      Real.sqrt_mul (by norm_num), Real.sqrt_sq (by norm_num)]
theorem raw_schur (x t : ℝ) (ha : A x t ≠ 0) (hg : G x t ≠ 0) :
  (HH x t*F x t)/(A x t*G x t) - 1560*K x t^2/G x t = E x t/A x t := by
  field_simp
  nlinarith [time_identity x t]
theorem raw_norm (x t a b : ℝ) (ha : A x t ≠ 0) (hg : G x t ≠ 0) :
    130*A x t*(a + 12*V x t*b/A x t)^2 -
    G x t*(1-1560*K x t*b/G x t)^2 +
    1560*b^2*(HH x t*F x t)/(A x t*G x t) = N x t a b := by
  have he := time_identity x t
  have hz := regular_Z x t
  unfold N
  field_simp
  linear_combination -1560*b^2*he - 1560*b^2*G x t*hz
theorem metric_from_D (x t a b : ℝ) (ha : A x t ≠ 0) :
    130*A x t*(a + 12*V x t*b/A x t)^2 - G x t +
    3120*K x t*b + 1560*b^2*E x t/A x t = N x t a b := by
  unfold N
  field_simp
  linear_combination -1560*b^2 * regular_Z x t
theorem F_nonneg {x t : ℝ} (h : Patch x t) : 0 ≤ F x t := by
  obtain ⟨hx,ht,hu⟩ := h
  have : 0 ≤ 2-t := by linarith
  unfold F; positivity
theorem F_zeros {x t : ℝ} (h : Patch x t) : F x t = 0 ↔ x=0 ∧ (t=0 ∨ t=2) := by
  obtain ⟨hx,ht,hu⟩ := h
  have hn := mul_nonneg ht (sub_nonneg.mpr hu)
  unfold F
  constructor
  · intro he
    have e : x = 0 := by nlinarith
    have e' : t*(2-t) = 0 := by rw [e] at he; nlinarith
    exact ⟨e, (mul_eq_zero.mp e').imp_right (by intro h'; linarith)⟩
  · rintro ⟨rfl,rfl|rfl⟩ <;> norm_num
theorem A_nonneg {x t : ℝ} (h : Patch x t) : 0 ≤ A x t := by
  unfold A; linarith [F_nonneg h,h.1,h.2.2]
theorem B_nonneg {x t : ℝ} (h : Patch x t) : 0 ≤ B x t := by
  unfold B; linarith [F_nonneg h,h.1,h.2.1]
theorem warp_gap {x t : ℝ} (h : Patch x t) : 72 ≤ A x t - G x t := by
  unfold G; linarith [h.1,h.2.1]
theorem warp_pos {x t s : ℝ} (h : Patch x t) (hs : 0 < s) : 0 < H x t s := by
  exact add_pos_of_nonneg_of_pos (A_nonneg h) (mul_pos (by linarith [warp_gap h]) hs)
theorem product_pos {x t : ℝ} (h : Patch x t) : 0 < HH x t :=
  mul_pos (warp_pos h (by norm_num)) (warp_pos h (by norm_num))
theorem spatial_Z {x t : ℝ} (h : Patch x t) : 960 ≤ Z x t := by
  unfold Z; linarith [F_nonneg h,h.1,h.2.2]
theorem separation (x t : ℝ) : (x+2)*E x t =
  F x t*((x+2)*W x t+7800) + 15600*x*t*(2-t) := by
  unfold E W G A B F; ring
theorem wave_weight {x t : ℝ} (h : Patch x t) : 1220 ≤ W x t := by
  unfold W
  nlinarith [h.1,h.2.1,mul_nonneg h.2.1 (sub_nonneg.mpr h.2.2)]
theorem det_lower {x t : ℝ} (h : Patch x t) : 1220 * F x t ≤ E x t := by
  have hx := h.1
  have ht := h.2.1
  have hs : 0 ≤ 2-t := sub_nonneg.mpr h.2.2
  have hw := wave_weight h
  have hf := F_nonneg h
  apply le_of_mul_le_mul_left _ (show 0 < x+2 by positivity)
  have hw' : 1220*(x+2) ≤ (x+2)*W x t+7800 := by nlinarith
  linarith [mul_le_mul_of_nonneg_left hw' hf, separation x t, show 0 ≤ 15600*x*t*(2-t) by positivity]
theorem det_pos {x t : ℝ} (h : Patch x t) (hf : 0 < F x t) : 0 < E x t := by
  linarith [det_lower h]
theorem no_ergo_four {x t : ℝ} (h : Patch x t) (hf : 0 < F x t) : four x t < 0 :=
  div_neg_of_neg_of_pos (neg_neg_of_pos hf) (Real.sqrt_pos.2 (det_pos h hf))
theorem four_boundary_control {x t : ℝ} (h : Patch x t) (hf : 0 < F x t) :
    (four x t)^2 ≤ F x t / 1220 := by
  have he := det_pos h hf
  unfold four
  rw [div_pow, neg_sq, Real.sq_sqrt he.le, div_le_div_iff₀ he (by norm_num)]
  nlinarith [mul_le_mul_of_nonneg_left (det_lower h) hf.le]
theorem six_reduction (x t : ℝ) : 1210 * N x t (3/22) (-1/110) =
    -(937*F x t + 9430*x + 200*t + 320) := by
  unfold N Z G V A K F; ring
theorem strict_margin {x t : ℝ} (h : Patch x t) :
    1210 * N x t (3/22) (-1/110) ≤ -320 := by
  linarith [six_reduction x t,F_nonneg h,h.1,h.2.1]
theorem no_ergo_six {x t : ℝ} (h : Patch x t) : six x t < 0 := by
  exact div_neg_of_neg_of_pos (by linarith [strict_margin h]) (Real.sqrt_pos.2 (product_pos h))
theorem entire_patch (ρ θ : ℝ) (h : 1 ≤ ρ) : six (ρ-1) (1-cos θ) < 0 :=
  no_ergo_six ⟨sub_nonneg.mpr h,angular_chart θ⟩
theorem north_values : N 0 0 (3/22) (-1/110) = -32/121 ∧ HH 0 0 = 128*320 := by
  norm_num [N,HH,H,Z,V,G,K,A,F]
theorem south_values : N 0 2 (3/22) (-1/110) = -72/121 ∧ HH 0 2 = 144*720 := by
  norm_num [N,HH,H,Z,V,G,K,A,F]
theorem rest_frame_fails : N 0 2 0 0 = 216 := by norm_num [N,G,A,F]
theorem asymptotic_norm : (130*(3/22-12/110)^2 + 1560/110^2 - 1 : ℚ) = -937/1210 := by norm_num
theorem no_growth (e γ τ : ℝ) (he : 0 < e) (ht : 0 < τ)
    (bound : e * exp (2*γ*τ) ≤ e) : γ ≤ 0 := by
  have he' : exp (2*γ*τ) ≤ exp 0 := by
    rw [Real.exp_zero]
    apply le_of_mul_le_mul_left _ he
    simpa using bound
  have := Real.exp_le_exp.mp he'
  by_contra! h
  exact (not_lt.mpr this) (by positivity)
theorem reflection (a b : ℂ) (ha : a ≠ 0) (flux : ‖b‖^2 - ‖a‖^2 = 0) :
    ‖b/a‖ = 1 := by
  have e : ‖b‖ = ‖a‖ := by nlinarith [norm_nonneg a,norm_nonneg b]
  rw [norm_div,e,div_self (norm_ne_zero_iff.mpr ha)]

-- Family. p>n^2-1, h=p+1-n^2, q=(p+1)(n^2-1)/h.
-- u is orthogonal-frame y speed and -w the z speed. Corner tests
-- use r=sqrt(h/(p n^2)), j=r*q*s/sqrt(p+1), w₀=sqrt(p+1)/(nc+s).
def bestU (j r w : ℝ) := max 0 (j*w-r)
def slack (j r w : ℝ) := 1-w^2-(bestU j r w)^2
def corners (j r w₀ w₁ u w : ℝ) :=
  u^2+w^2 < 1 ∧ |u-j*w| < r ∧ w₀ < w ∧ w < w₁
theorem south_factor (P n c s w : ℝ) :
    (P-n*c*w)^2-s^2*w^2 = (P-(n*c+s)*w)*(P-(n*c-s)*w) := by ring
theorem south_iff (P a b w : ℝ) (hp : 0 < P) (hb : 0 < b) (ha : b < a) :
    (P-a*w)*(P-b*w) < 0 ↔ P/a < w ∧ w < P/b := by
  have ha' : 0 < a := by linarith
  rw [div_lt_iff₀ ha',lt_div_iff₀ hb, mul_neg_iff]
  constructor
  · rintro (⟨h,k⟩|⟨h,k⟩)
    · have hw : 0 < w := pos_of_mul_pos_right (by linarith : 0 < b*w) hb.le
      nlinarith
    · constructor <;> nlinarith
  · rintro ⟨h,k⟩; right; constructor <;> nlinarith
theorem north_factor (p d u j w r : ℝ) :
    4*p*d*((u-j*w)^2-r^2) = 4*p*d*(u-j*w)^2-4*p*d*r^2 := by ring
theorem north_iff (u j w r : ℝ) (hr : 0 < r) :
    (u-j*w)^2-r^2 < 0 ↔ |u-j*w| < r := by
  rw [abs_lt]; constructor
  · intro h; constructor <;> nlinarith
  · rintro ⟨a,b⟩; nlinarith [mul_pos (sub_pos.mpr b) (sub_pos.mpr a)]
theorem min_nonneg (j r w : ℝ) : 0 ≤ bestU j r w := le_max_left _ _
theorem min_strip (j r w : ℝ) (hj : 0 ≤ j) (hw : 0 ≤ w) (hr : 0 < r) :
    -r ≤ bestU j r w - j*w ∧ bestU j r w - j*w ≤ 0 := by
  have h : bestU j r w ≤ j*w := max_le (mul_nonneg hj hw) (by linarith)
  constructor <;> linarith [show j*w-r ≤ bestU j r w from le_max_right _ _]
theorem corner_lower (j r w₀ w₁ u w : ℝ) (hj : 0 ≤ j)
    (ok : corners j r w₀ w₁ u w) : bestU j r w₀ ≤ |u| := by
  obtain ⟨_,h,h',_⟩ := ok
  unfold bestU
  exact max_le (abs_nonneg _) (by nlinarith [(abs_lt.mp h).1, le_abs_self u])
theorem necessary (j r w₀ w₁ u w : ℝ) (hj : 0 ≤ j) (hw : 0 < w₀)
    (ok : corners j r w₀ w₁ u w) : 0 < slack j r w₀ := by
  have hu := corner_lower _ _ _ _ _ _ hj ok
  have h := pow_le_pow_left₀ (min_nonneg _ _ _) hu 2
  rw [sq_abs] at h
  unfold slack
  nlinarith [ok.1,ok.2.2.1]
theorem impossible (j r w₀ w₁ : ℝ) (hj : 0 ≤ j) (hw : 0 < w₀)
    (hs : slack j r w₀ ≤ 0) : ¬∃ u w, corners j r w₀ w₁ u w := by
  rintro ⟨u,w,ok⟩
  exact (not_lt.mpr hs) (necessary _ _ _ _ _ _ hj hw ok)

def slope (p q k l u w : ℝ) := p*(u^2-1)+q*(1-2*k*w+l*w^2)
theorem critical_slope (p q k l u w z y : ℝ)
    (hk : k*w = 1-z) (hl : l*w^2 = y + 1 - 2*z) :
    slope p q k l u w = p*(u^2-1)+q*y := by
  unfold slope; rw [mul_assoc (2:ℝ) k w,hk,hl]; ring
theorem min_square_bound (j r w : ℝ) (hj : 0 ≤ j) (hw : 0 ≤ w) (hr : 0 < r) :
    bestU j r w ^ 2 ≤ (j*w)^2 := by
  exact pow_le_pow_left₀ (min_nonneg _ _ _) (by linarith [(min_strip j r w hj hw hr).2]) 2
theorem slope_bound (p q k l j r w z y D : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hj : 0 ≤ j) (hw : 0 ≤ w) (hr : 0 < r) (hk : k*w = 1-z)
    (hl : l*w^2 = y + 1 - 2*z) (hu : p*(j*w)^2 = D*q*z^2)
    (hy : q*y = D*(1-z)^2-p*q*z^2)
    (hd : 0 ≤ D) (hdp : D < p) (hz : 0 ≤ z) (hz' : z ≤ 1) :
    slope p q k l (bestU j r w) w < 0 := by
  rw [critical_slope p q k l _ w z y hk hl]
  have h1 := mul_le_mul_of_nonneg_left (min_square_bound j r w hj hw hr) hp.le
  have h2 := mul_le_mul_of_nonneg_left (show (1-z)^2 ≤ 1 by nlinarith) hd
  have h3 := mul_le_mul_of_nonneg_right hdp.le (show 0 ≤ q*z^2 by positivity)
  linarith
open Filter Topology
theorem sufficient (p q k l j r w₀ w₁ : ℝ) (hj : 0 ≤ j) (hw : 0 < w₀)
    (hr : 0 < r) (hi : w₀ < w₁) (hs : 0 < slack j r w₀)
    (hl : slope p q k l (bestU j r w₀) w₀ < 0) :
    ∃ u w, corners j r w₀ w₁ u w ∧ slope p q k l u w < 0 := by
  let u := fun δ : ℝ => bestU j r w₀ + (j+1)*δ
  let w := fun δ : ℝ => w₀ + δ
  have ec : ∀ᶠ δ in 𝓝 (0:ℝ), (u δ)^2+(w δ)^2 < 1 := by
    apply ContinuousAt.eventually_lt (by unfold u w; fun_prop) continuousAt_const
    simp [u,w]; unfold slack at hs; linarith
  have el : ∀ᶠ δ in 𝓝 (0:ℝ), slope p q k l (u δ) (w δ) < 0 := by
    apply ContinuousAt.eventually_lt (by unfold slope u w; fun_prop) continuousAt_const
    simpa [u,w] using hl
  have ew : ∀ᶠ δ in 𝓝 (0:ℝ), w δ < w₁ := by
    apply ContinuousAt.eventually_lt (by unfold w; fun_prop) continuousAt_const
    simpa [w] using hi
  have er : ∀ᶠ δ in 𝓝 (0:ℝ), δ < r := gt_mem_nhds hr
  have ev := (((ec.and el).and ew).and er).filter_mono (nhdsWithin_le_nhds (s := Set.Ioi (0:ℝ)))
  obtain ⟨δ,⟨⟨⟨hc,hs'⟩,hi'⟩,hr'⟩,hδ⟩ :=
    (ev.and (self_mem_nhdsWithin : ∀ᶠ δ in 𝓝[>] (0:ℝ), δ ∈ Set.Ioi (0:ℝ))).exists
  change 0 < δ at hδ
  refine ⟨u δ,w δ,⟨hc,?_,by unfold w; linarith,hi'⟩,hs'⟩
  obtain ⟨a,b⟩ := min_strip j r w₀ hj hw.le hr
  rw [abs_lt]; unfold u w; constructor <;> nlinarith
theorem all_latitudes (x t d L inf north south : ℝ) (h : Patch x t)
    (hd : 0 < d) (hl : L < 0) (hi : inf < 0) (hn : north < 0) (hs : south < 0) :
    (x*(x+2)+d*t*(2-t))*inf + 2*x*L + (2-t)/2*north + t/2*south < 0 := by
  obtain ⟨hx,ht,hu⟩ := h
  have h2 : 0 ≤ 2-t := by linarith
  have h3 := mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ x*(x+2)+d*t*(2-t) by positivity) hi.le
  have h4 := mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ 2*x by positivity) hl.le
  have h5 := mul_nonpos_of_nonneg_of_nonpos ht hs.le
  rcases lt_or_eq_of_le hu with h6|h6
  · nlinarith [mul_neg_of_pos_of_neg (sub_pos.mpr h6) hn]
  · subst t; linarith
theorem sample_half : (581:ℚ)/1162 = 1/2 ∧ (580:ℚ)/1162 = 290/581 := by norm_num

-- Separation, recurrence, outgoing asymptotics. i times frequency is denoted j.
theorem azimuthal_split (x s : ℝ) (hx : 0 < x) (hs : 0 < s) :
    -(x*(x+2)+4*s)/(x*(x+2)*s) = -1/s + 2/(x+2)-2/x := by
  field_simp; ring
theorem cross_split (x J w m : ℝ) (hx : 0 < x) :
    -4*J*w*m*x/(x*(x+2)) = -4*J*w*m/(x+2) := by
  field_simp
theorem omega_split (x t : ℝ) (hx : 0 < x) (hf : 0 < F x t) :
    E x t / F x t - 15600*x*t*(2-t)/((x+2)*F x t) = W x t+7800/(x+2) := by
  field_simp
  linarith [separation x t]
theorem inner_residue (J w m : ℝ) (hj : J^2=3900) :
    7800*w^2-4*J*w*m+2*m^2 = 2*(m-J*w)^2 := by
  linear_combination -2*w^2*hj
theorem generic_residue (J w m d : ℝ) (hd : 0 < d) :
    8*J^2*w^2/d-4*J*w*m+d*m^2/2 = d/2*(m-4*J*w/d)^2 := by
  field_simp; ring
theorem bolt_indicial (s m : ℝ) : 2*s*(s-1)+2*s-2*m^2 = 0 ↔ s=m ∨ s= -m := by
  rw [← sub_eq_zero (a := s) (b := m), ← sub_eq_zero (a := s) (b := -m), ← mul_eq_zero]
  constructor <;> intro h <;> nlinarith
theorem bolt_regular (m : ℝ) : (|m|)^2=m^2 ∧ 0 ≤ |m| := ⟨sq_abs m,abs_nonneg m⟩
theorem compactify (r : ℝ) (hr : 1 < r) : 2/(1-(r-1)/(r+1))-1 = r := by
  have hp : 0 < r+1 := by linarith
  rw [show 1-(r-1)/(r+1) = 2/(r+1) by field_simp; ring]
  field_simp; ring
theorem cayley_delta (z : ℝ) (hz : z ≠ 1) :
    ((1+z)/(1-z))^2-1 = 4*z/(1-z)^2 := by
  have hn : 1-z ≠ 0 := sub_ne_zero.mpr (Ne.symm hz)
  field_simp; ring
theorem outgoing_beta (M j : ℂ) : 2*j*(2*M*j-1)+2*j-4*M*j^2=0 := by ring
theorem leading_recurrence (k μ : ℂ) :
    (k+1)*k+(1+2*μ)*(k+1)=(k+1)*(k+1+2*μ) := by ring
theorem central_recurrence (k μ j b f : ℂ) :
    -2*k*(k-1)+(-2+4*j+2*b-4*μ)*k+f=f+k*(4*j+2*b-4*μ-2*k) := by ring
theorem lower_recurrence (k μ b g : ℂ) :
    (k-1)*(k-2)+(1-2*b+2*μ)*(k-1)+(b-μ)^2-g^2 = (k-1+μ-b)^2-g^2 := by ring
theorem fraction_step (α β γ r : ℂ) (h : β+α*r ≠ 0) :
    α*r*(-γ/(β+α*r))+β*(-γ/(β+α*r))+γ=0 := by field_simp; ring
theorem disk_variation (α β γ r s : ℂ) (h : β+α*r ≠ 0) (k : β+α*s ≠ 0) :
    -γ/(β+α*r) - (-γ/(β+α*s)) = γ*α*(r-s)/((β+α*r)*(β+α*s)) := by
  field_simp; ring
theorem damped_amplitude (y t : ℝ) (hy : y < 0) (ht : 0 < t) :
    exp (y*t) < 1 := Real.exp_lt_one_iff.mpr (mul_neg_of_neg_of_pos hy ht)
theorem tau_bracket (y : ℝ) (lo : 33011753/10^11 ≤ y) (hi : y ≤ 33011755/10^11) :
    3029 < 1/y ∧ 1/y < 3030 := by
  have h : 0 < y := by linarith
  rw [lt_div_iff₀ h,div_lt_iff₀ h]; constructor <;> linarith
theorem frequency_ratio (a b : ℝ) (ha : 97789/100000 < a) (ha' : a < 97790/100000)
    (hb : 48395/100000 < b) (hb' : b < 48396/100000) : 2.02 < a/b ∧ a/b < 2.021 := by
  have h : 0 < b := by linarith
  rw [lt_div_iff₀ h,div_lt_iff₀ h]; constructor <;> linarith
theorem decay_ratio (a b : ℝ) (ha : 96684/10^6 < a) (ha' : a < 96685/10^6)
    (hb : 330117/10^9 < b) (hb' : b < 330118/10^9) : 292 < a/b ∧ a/b < 293 := by
  have h : 0 < b := by linarith
  rw [lt_div_iff₀ h,div_lt_iff₀ h]; constructor <;> linarith

-- Rational charge and mass-centering data
theorem smooth_q : ((5+1)*(2^2-1)/(5+1-2^2) : ℚ) = 9 := by norm_num
theorem bare_angular : (5*6*4*3^2/(5-3) : ℚ) = 540 := by norm_num
theorem spin_sq : (540*(1+2/3)*(1+10/3) : ℚ) = 3900 := by norm_num
theorem adm_mass : ((5+9*(1+2/3+10/3))/2 : ℚ) = 25 := by norm_num
theorem mass_dipole : (4*(9*(1+2/3+10/3)-5)/2 : ℚ) = 80 := by norm_num
theorem mass_shift : (80/25 : ℚ) = 16/5 := by norm_num
theorem magnetic : (5*(5^2+3)/(5+9) : ℚ) = 10 := by norm_num
theorem electric : (9*(9^2+3)/(5+9)*(5/3)*(13/3) : ℚ) = 390 := by norm_num
theorem D1_charge : (9^2*(2/3)*(5/3) : ℚ) = 90 := by norm_num
theorem D5_charge : (9^2*(10/3)*(13/3) : ℚ) = 1170 := by norm_num
theorem induced : (9*(9^2+3)/(5+9)*(2/3)*(10/3) : ℚ) = 120 := by norm_num
theorem charge_sq : (10+390+90+1170+120 : ℚ) = 1780 := by norm_num
theorem charge_ratio : (1780/25^2 : ℚ) = 356/125 := by norm_num
theorem rounded_ratio : (2.845:ℚ) < 356/125 ∧ (356/125:ℚ) < 2.855 := by norm_num
theorem charge_monopole (c : ℚ) : -((1440-320*c)-100^2/2)/4=890+80*c := by ring
theorem monopole_even (c : ℚ) : (890+80*c)+(890-80*c) = 1780 := by ring
theorem scalar_sq : (1780-25^2+1-2^2 : ℚ) = 1152 := by norm_num
theorem smooth_invariant : ((25^2+1152-1780)/25^2 : ℚ) = -3/625 := by norm_num
theorem sep_constant : (8*25^2-2*1780+2^2-1 : ℚ) = 1443 := by norm_num
theorem centered_mass2 (d M : ℚ) : 4*M-2*d*(M*d)+M*d^2 = M*(4-d^2) := by ring
theorem quadrupole_match : (4-(16/5)^2 : ℚ) = -3900/625 := by norm_num
theorem kappa_one : (-(4-(16/5)^2)*25^2/3900 : ℚ) = 1 := by norm_num
theorem centered_current2 (J d : ℝ) : -2*d*J = -(2*J*d) := by ring
theorem centered_current3 (J : ℝ) : 4*J+3*(16/5)^2*J = 868/25*J := by ring
theorem kerr_current3 (J : ℝ) (hj : J^2 = 3900) : -J^3/625 = -(156/25)*J := by
  linear_combination (-J/625)*hj
theorem opposite_sign (J : ℝ) (h : 0 < J) : 0 < 868/25*J ∧ -(156/25)*J < 0 := by
  constructor <;> linarith
theorem octupole_ratio (J : ℝ) (h : J ≠ 0) : (868/25*J)/(-(156/25)*J) = -217/39 := by
  field_simp; ring
theorem octupole_difference (J : ℝ) : 868/25*J - (-(156/25)*J) = 1024/25*J := by ring
theorem mass4_translation (d : ℚ) : 16-4*d*(4*d)+6*d^2*4-4*d^3*d+d^4 =
    16+8*d^2-3*d^4 := by ring
theorem mass4_value : (16+8*(16/5)^2-3*(16/5)^4 : ℚ) = -135408/625 := by norm_num
theorem mass4_gap : ((-135408/625-(156/25)^2)/25^4 : ℚ) = -159744/244140625 := by norm_num

-- Flux and PN logic
def transfer (k e f : ℚ) := 40*(e-f)/((k-5)*(k-8))
theorem dipole_sum : (5*(2*1780+1152)/(96*625) : ℚ) = 589/1500 := by norm_num
theorem photon_part : (5*1780/(48*625) : ℚ) = 89/300 := by norm_num
theorem scalar_part : (5*1152/(96*625) : ℚ) = 12/125 := by norm_num
theorem dipole_floor (e s : ℝ) (he : 0 < e) (hs : 0 ≤ s) :
    5/48 < 5/96*(2*(1+s+e)+s) := by linarith
theorem neutral_flux (v : ℝ) (hv : 0 < v) (hh : v^2 ≤ 1/6) :
    589/250 ≤ (589/1500)/v^2 := by
  rw [le_div_iff₀ (by positivity)]; linarith
theorem dipole_breakdown : (589/250:ℚ) > 1 := by norm_num
theorem leading_phase : transfer (-2) 0 (589/1500) = -589/2625 := by norm_num [transfer]
theorem energy_shift : (2*1780/(3*625):ℚ) = 712/375 := by norm_num
theorem octupole_transfer (s : ℚ) : transfer 7 (-18*s) (4*s) = 440*s := by
  unfold transfer; ring
theorem octupole_band (J : ℝ) (h : J^2 = 3900) (hi : 0 < J) :
    2.88 < 440*J*1024/25^5 ∧ 440*J*1024/25^5 < 2.89 := by
  have lo : 62.44 < J := by nlinarith
  have up : J < 62.46 := by nlinarith
  constructor <;> linarith
theorem heating_shape (a L : ℝ) : a*L=a*(1+3*L)/3-a/3 := by ring
theorem love22 : (-(87616/(3*25^5)) : ℚ) = -87616/29296875 := by norm_num
theorem love_sign (x : ℝ) (hx : 0 ≤ x) :
    (4+33*x)*(-87616/(3*25^5))+11*x*(45457776/(4075*3*25^5)) < 0 := by linarith
theorem fifth_order_degeneracy (v a b : ℝ) : a*v^5+b*v^5=(a+b)*v^5 := by ring
theorem twins (q s e : ℝ) (h : q=1+s+e) (he : 0 < e) : 1+s-q < 0 := by linarith
theorem attraction {U V : Type*} [NormedAddCommGroup U] [InnerProductSpace ℝ U]
    [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    (q q' : U) (s s' : V) (e f : ℝ)
    (h : ‖q‖^2=1+‖s‖^2+e) (k : ‖q'‖^2=1+‖s'‖^2+f)
    (he : 0 < e) (hf : 0 < f) :
    2*(1+inner ℝ s s'-inner ℝ q q') < ‖q-q'‖^2 := by
  have hn := sq_nonneg ‖s-s'‖
  rw [norm_sub_sq_real] at hn ⊢
  linarith
theorem dipole_speedup (v b : ℝ) (hv : 0 < v) (hb : 0 < b) :
    0 < 1/(1+b/v^2) ∧ 1/(1+b/v^2) < 1 := by
  have h : 0 < b/v^2 := by positivity
  constructor
  · positivity
  · rw [div_lt_iff₀ (by positivity)]; linarith
theorem primitive_step (y b p : ℝ) (hb : 0 < b) :
    (p-p/(1+b*y^2))/b = y^2*p/(1+b*y^2) := by field_simp; ring
theorem amplitude_cap {ι : Type*} [Fintype ι] (z : ι → ℂ) :
    ‖∑ i, z i‖ ≤ ∑ i, ‖z i‖ := norm_sum_le _ _
theorem least_distance (s f : ℝ) : 1-f^2 ≤ 1-2*s*f+s^2 := by nlinarith [sq_nonneg (s-f)]
theorem best_distance (f : ℝ) : 1-2*f*f+f^2=1-f^2 := by ring
theorem snr_monotone (a b : ℝ) (ha : 0 ≤ a) (hab : a ≤ b) (hb : b < 1) :
    3/√(1-a^2) ≤ 3/√(1-b^2) := by
  have hh : 0 < 1-b^2 := by nlinarith
  exact div_le_div_of_nonneg_left (by norm_num) (Real.sqrt_pos.mpr hh)
    (Real.sqrt_le_sqrt (by nlinarith))
theorem snr_window (f : ℝ) (lo : 0.945 ≤ f) (hi : f ≤ 0.9979595) :
    9 < 3/√(1-f^2) ∧ 3/√(1-f^2) < 47 := by
  have h : 0 < 1-f^2 := by nlinarith
  have hp := Real.sqrt_pos.mpr h
  rw [lt_div_iff₀ hp,div_lt_iff₀ hp]
  constructor <;> nlinarith [Real.sq_sqrt h.le]

-- Bridge from the critical velocity to the sign computation in the census.
theorem weighted_cost (p d q h z : ℝ) 
    (hq : h*q = (d-1)*(p+1)) :
    h*q^2*z^2/d = ((d-1)*(p+1)/d)*q*z^2 := by rw [← hq]; ring
theorem slope_gap (d p : ℝ) (hd : 0 < d) (hp : d-1 < p) :
    (d-1)*(p+1)/d < p := by
  rw [div_lt_iff₀ hd]; nlinarith
theorem radical_test (a b k : ℝ) (hb : 0 < b) (hk : 0 < k) :
    0 < a+b*√k ↔ (max 0 (-a))^2 < b^2*k := by
  have hp := mul_pos hb (Real.sqrt_pos.mpr hk)
  rw [← Real.sq_sqrt hk.le, Real.sqrt_sq (Real.sqrt_nonneg k), ← mul_pow]
  have h : 0 ≤ max 0 (-a) := le_max_left _ _
  have g : (max 0 (-a))^2 < (b*√k)^2 ↔ max 0 (-a) < b*√k := by
    constructor <;> intro he <;> nlinarith
  rw [g,max_lt_iff]; constructor
  · intro he; exact ⟨hp,by linarith⟩
  · intro he; linarith [he.2]
theorem active_branch (g H v : ℝ) (hg : 0 ≤ g) (hh : 0 < H) (hv : 0 ≤ v) :
    0 < g*v-H ↔ H^2 < g^2*v^2 := by
  rw [← mul_pow]; constructor <;> intro h <;> nlinarith [mul_nonneg hg hv]
theorem rescale_slack (r q v w : ℝ) (hv : 0 ≤ v) (hr : 0 < r) :
    (1+v)^2*(1-w^2-(max 0 (r*(q*v/(1+v)-1)))^2) =
    (1+v)^2-(1+v)^2*w^2-r^2*(max 0 ((q-1)*v-1))^2 := by
  have hp : 0 < 1+v := by positivity
  have e : r*(q*v/(1+v)-1) = r/(1+v)*((q-1)*v-1) := by field_simp; ring
  rw [e,show max 0 (r/(1+v)*((q-1)*v-1)) = r/(1+v)*max 0 ((q-1)*v-1) by
        rw [mul_max_of_nonneg _ _ (by positivity : 0 ≤ r/(1+v)), mul_zero]]
  field_simp
theorem no_zero_denominator (x t : ℝ) (h : Patch x t) (hf : 0 < F x t) :
    0 < A x t ∧ 0 < B x t := by
  unfold A B; constructor <;> linarith [h.1,h.2.1,h.2.2]
theorem determinant_coeff (x t d p h : ℝ) (hh : h=p+1-d) :
    p*(x+d*t)*(x+d*(2-t))-h*(x*(x+2)+d*t*(2-t)) =
    (d-1)*x^2 + (d-1)*(p+1)*(2*x+d*t*(2-t)) := by rw [hh]; ring
theorem determinant_coeff_nonneg (x t d p : ℝ) (h : Patch x t)
    (hd : 1 < d) (hp : 0 < p) :
    0 ≤ (d-1)*x^2 + (d-1)*(p+1)*(2*x+d*t*(2-t)) := by
  obtain ⟨hx,ht,hu⟩ := h
  have : 0 ≤ 2-t := by linarith
  have h1 : 0 < d-1 := by linarith
  have h2 : 0 < d := by linarith
  positivity
theorem family_det (A B q a b x d t U : ℝ) (ha : 0 < A) (hb : 0 < B)
    (hq : 0 < q) (h1 : 0 ≤ a) (h5 : 0 ≤ b) (hx : 0 ≤ x)
    (hd : 0 < d) (ht : 0 ≤ t) (hu : 0 ≤ U) :
    0 < A*B + 2*q*(a+b)*A*(x+d*t) + 4*q*a*b*U := by positivity
theorem family_four_sign (F E : ℝ) (hf : 0 < F) (he : 0 < E) :
    -F/√E < 0 := div_neg_of_neg_of_pos (neg_neg_of_pos hf) (Real.sqrt_pos.mpr he)
theorem sample_mismatch : (15230396/10^8:ℚ)^2 + (98842022/10^8:ℚ)^2 > 1 := by norm_num
#print axioms angular_chart
#print axioms sine_chart
#print axioms regular_G
#print axioms shift_V
#print axioms regular_Z
#print axioms compact_det
#print axioms time_identity
#print axioms boost_product
#print axioms fibre_product
#print axioms radical_C
#print axioms radical_scale
#print axioms raw_schur
#print axioms raw_norm
#print axioms metric_from_D
#print axioms F_nonneg
#print axioms F_zeros
#print axioms A_nonneg
#print axioms B_nonneg
#print axioms warp_gap
#print axioms warp_pos
#print axioms product_pos
#print axioms spatial_Z
#print axioms separation
#print axioms wave_weight
#print axioms det_lower
#print axioms det_pos
#print axioms no_ergo_four
#print axioms four_boundary_control
#print axioms six_reduction
#print axioms strict_margin
#print axioms no_ergo_six
#print axioms entire_patch
#print axioms north_values
#print axioms south_values
#print axioms rest_frame_fails
#print axioms asymptotic_norm
#print axioms no_growth
#print axioms reflection
#print axioms south_factor
#print axioms south_iff
#print axioms north_factor
#print axioms north_iff
#print axioms min_nonneg
#print axioms min_strip
#print axioms corner_lower
#print axioms necessary
#print axioms impossible
#print axioms critical_slope
#print axioms min_square_bound
#print axioms slope_bound
#print axioms sufficient
#print axioms all_latitudes
#print axioms sample_half
#print axioms azimuthal_split
#print axioms cross_split
#print axioms omega_split
#print axioms inner_residue
#print axioms generic_residue
#print axioms bolt_indicial
#print axioms bolt_regular
#print axioms compactify
#print axioms cayley_delta
#print axioms outgoing_beta
#print axioms leading_recurrence
#print axioms central_recurrence
#print axioms lower_recurrence
#print axioms fraction_step
#print axioms disk_variation
#print axioms damped_amplitude
#print axioms tau_bracket
#print axioms frequency_ratio
#print axioms decay_ratio
#print axioms smooth_q
#print axioms bare_angular
#print axioms spin_sq
#print axioms adm_mass
#print axioms mass_dipole
#print axioms mass_shift
#print axioms magnetic
#print axioms electric
#print axioms D1_charge
#print axioms D5_charge
#print axioms induced
#print axioms charge_sq
#print axioms charge_ratio
#print axioms rounded_ratio
#print axioms charge_monopole
#print axioms monopole_even
#print axioms scalar_sq
#print axioms smooth_invariant
#print axioms sep_constant
#print axioms centered_mass2
#print axioms quadrupole_match
#print axioms kappa_one
#print axioms centered_current2
#print axioms centered_current3
#print axioms kerr_current3
#print axioms opposite_sign
#print axioms octupole_ratio
#print axioms octupole_difference
#print axioms mass4_translation
#print axioms mass4_value
#print axioms mass4_gap
#print axioms dipole_sum
#print axioms photon_part
#print axioms scalar_part
#print axioms dipole_floor
#print axioms neutral_flux
#print axioms dipole_breakdown
#print axioms leading_phase
#print axioms energy_shift
#print axioms octupole_transfer
#print axioms octupole_band
#print axioms heating_shape
#print axioms love22
#print axioms love_sign
#print axioms fifth_order_degeneracy
#print axioms twins
#print axioms attraction
#print axioms dipole_speedup
#print axioms primitive_step
#print axioms amplitude_cap
#print axioms least_distance
#print axioms best_distance
#print axioms snr_monotone
#print axioms snr_window
#print axioms weighted_cost
#print axioms slope_gap
#print axioms radical_test
#print axioms active_branch
#print axioms rescale_slack
#print axioms no_zero_denominator
#print axioms determinant_coeff
#print axioms determinant_coeff_nonneg
#print axioms family_det
#print axioms family_four_sign
#print axioms sample_mismatch
end Soliton
