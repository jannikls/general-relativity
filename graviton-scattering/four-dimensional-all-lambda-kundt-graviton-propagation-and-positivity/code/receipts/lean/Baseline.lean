import Mathlib
open Finset Filter Topology
namespace Cert
set_option maxHeartbeats 800000
noncomputable section

section Geometry
variable (q s a b L x y : ℝ)
--! 3 * L => 4 * L
theorem ricci_trace : 4 * (3 * L) = 12 * L := by ring

--! L * q^2 => L * q^3
theorem kappa_ratio (hq : q ≠ 0) (hs : s ≠ 0) :
    (L * q^2 + (a^2+b^2)/s^2)/q^2 = L + (a/(q*s))^2 + (b/(q*s))^2 := by
  field_simp
  ring

theorem kappa_ds (h : 0 < L) (hq : q ≠ 0) :
    0 < L*q^2 + (a^2+b^2)/s^2 := by positivity

theorem siklos_condition (h : L + a^2 + b^2 = 0) : L ≤ 0 := by nlinarith [sq_nonneg a, sq_nonneg b]

theorem flat_parallel (h : a^2 + b^2 = 0) : a = 0 ∧ b = 0 := by
  constructor <;> nlinarith [sq_nonneg a, sq_nonneg b]

--! (q^2-1)^2 => (q^2+1)^2
theorem polar_tau (h : L*s^2 = 1-q^2) :
    L*q^2*s^2 + (q^2-1)^2 = L*s^2 := by linear_combination (q^2-1)*h

theorem polar_kappa (h : L*s^2 = 1-q^2) (hs : s ≠ 0) :
    L*q^2 + ((1-q^2)/s)^2 = L := by
  field_simp
  linear_combination (q^2-1)*h

theorem ds_no_siklos (h : 0 < L) : 0 < L + a^2 + b^2 := by positivity

theorem polar_patch (h : L*s^2 = 1-q^2) (hL : 0 < L) (hs : s ≠ 0) :
    q^2 < 1 := by
  have : 0 < L*s^2 := by positivity
  linarith

theorem ads_patch (h : L*s^2 = 1-q^2) (hL : L < 0) (hs : s ≠ 0) :
    1 < q^2 := by nlinarith [mul_neg_of_neg_of_pos hL (sq_pos_of_ne_zero hs)]

--! 5*q => 6*q
theorem spin_raising (f g k : ℝ) :
    (k + (1-q^2)*f - 2*q*g) - 3*q*(g-2*q*f) = k - 5*q*g + (1+5*q^2)*f := by ring

--! 5*q^2 => 4*q^2
theorem polar_D : -2*q*(2*q) - (q^2-1) = 1-5*q^2 := by ring

theorem principal_nilpotent (A : Matrix (Fin 2) (Fin 2) ℝ) :
    (Matrix.fromBlocks 0 A 0 0 : Matrix (Fin 2 ⊕ Fin 2) (Fin 2 ⊕ Fin 2) ℝ)^2 = 0 := by
  rw [pow_two, Matrix.fromBlocks_multiply]
  simp

theorem boost_hessian (n : ℤ) (hn : 5 ≤ n) : -2*(n-2) + 2+2 < 0 := by omega

theorem boost_first (n : ℤ) (hn : 3 ≤ n) : -2*(n-1)+2 < 0 := by omega

theorem boost_borderline (n : ℤ) (hn : 4 ≤ n) (h : 0 ≤ -2*(n-2)+4) : n=4 := by omega

theorem boost_perturbation (n k : ℤ) (h : 0 ≤ -2*(n-k)+2*k) : n ≤ 2*k := by omega

theorem inverse_p_recursion (n j : ℤ) : (-1-j)*(n-j) = (j+1)*(j-n) := by ring

theorem triangular_trace (p t : ℝ) (hp : p ≠ 0) (h : p^2*t=0) : t=0 :=
  (mul_eq_zero.mp h).resolve_left (pow_ne_zero _ hp)

theorem right_division (e f g r : ℝ) (h : e = f + r*g) : e-r*g=f := by linarith

--! - 3/8 => - 1/8
theorem plain_contact (w z : ℝ) : - 3/8 * (w+4*L*z) = -3*w/8 - 3*L*z/2 := by ring

end Geometry
section Wave
variable (x y u v a b r t : ℝ)
def iso (x y u v : ℝ) := x^2+y^2+(u^2+v^2)/4
def re (x y u v : ℝ) := x*u-y*v
def im (x y u v : ℝ) := x*v+y*u
def ma (x y u v : ℝ) := iso x y u v - re x y u v
def mb (x y u v : ℝ) := iso x y u v + re x y u v

--! x^2+y^2 => x^2-y^2
theorem product_norm : re x y u v ^ 2 + im x y u v ^ 2 = (x^2+y^2)*(u^2+v^2) := by
  unfold re im
  ring

--! x-u/2 => x+u/2
theorem ma_squares : ma x y u v = (x-u/2)^2+(y+v/2)^2 := by unfold ma iso re; ring

--! y-v/2 => y+v/2
theorem mb_squares : mb x y u v = (x+u/2)^2+(y-v/2)^2 := by unfold mb iso re; ring

theorem ma_nonneg : 0 ≤ ma x y u v := by rw [ma_squares]; positivity

theorem mb_nonneg : 0 ≤ mb x y u v := by rw [mb_squares]; positivity

--! 2*(x^2+y^2) => 3*(x^2+y^2)
theorem trace_M : ma x y u v + mb x y u v = 2*(x^2+y^2)+(u^2+v^2)/2 := by
  unfold ma mb iso
  ring

--! (u^2+v^2)/4 => (u^2+v^2)/2
theorem determinant_M :
    ma x y u v*mb x y u v - im x y u v^2 = (x^2+y^2-(u^2+v^2)/4)^2 := by
  unfold ma mb iso re im
  ring

theorem singular_iff :
    ma x y u v*mb x y u v - im x y u v^2 = 0 ↔ x^2+y^2=(u^2+v^2)/4 := by
  rw [determinant_M, sq_eq_zero_iff, sub_eq_zero]

--! - 2*im => + 2*im
theorem gram :
    ma x y u v*r^2 - 2*im x y u v*r*t + mb x y u v*t^2 =
    ((x-u/2)*r+(y-v/2)*t)^2 + ((y+v/2)*r-(x+u/2)*t)^2 := by
  unfold ma mb iso re im
  ring

theorem semidefinite :
    0 ≤ ma x y u v*r^2 - 2*im x y u v*r*t + mb x y u v*t^2 := by
  rw [gram]
  positivity

theorem characteristic (z : ℝ) :
    (ma x y u v-z)*(mb x y u v-z)-im x y u v^2 =
    (iso x y u v-z)^2-(x^2+y^2)*(u^2+v^2) := by
  unfold ma mb iso im re
  ring

--! (a-b/2)^2 => (a-b)^2
theorem eigen_factor (z : ℝ) (ha : x^2+y^2=a^2) (hb : u^2+v^2=b^2) :
    (ma x y u v-z)*(mb x y u v-z)-im x y u v^2 =
    ((a-b/2)^2-z)*((a+b/2)^2-z) := by
  rw [characteristic]
  unfold iso
  rw [ha,hb]
  ring

theorem eigen_order (ha : 0 ≤ a) (hb : 0 ≤ b) : (a-b/2)^2 ≤ (a+b/2)^2 := by
  nlinarith [mul_nonneg ha hb]

theorem zero_trace (h : ma x y u v + mb x y u v = 0) : x=0 ∧ y=0 ∧ u=0 ∧ v=0 := by
  rw [trace_M] at h
  have hh : x^2+y^2+u^2+v^2=0 := by nlinarith [sq_nonneg x,sq_nonneg y,sq_nonneg u,sq_nonneg v]
  refine ⟨?_,?_,?_,?_⟩ <;> nlinarith [sq_nonneg x,sq_nonneg y,sq_nonneg u,sq_nonneg v]

--! (a^2+b^2)^2 => (a^2-b^2)^2
theorem spin_double : (a^2-b^2)^2+(2*a*b)^2=(a^2+b^2)^2 := by ring

--! a*r+b*t => a*r-b*t
theorem rotation_norm : (a*r+b*t)^2 + (-b*r+a*t)^2 = (a^2+b^2)*(r^2+t^2) := by ring

theorem rotated_trace (m n k : ℝ) :
    (a^2*m-2*a*b*k+b^2*n)+(b^2*m+2*a*b*k+a^2*n) = (a^2+b^2)*(m+n) := by ring

--! 2*a*b => 3*a*b
theorem rotation_anisotropy (z w : ℝ) :
    a^2*(r-z)+2*a*b*w+b^2*(r+z)=(a^2+b^2)*r-((a^2-b^2)*z-2*a*b*w) := by ring

theorem rotated_det (m n k : ℝ) :
    (a^2*m-2*a*b*k+b^2*n)*(b^2*m+2*a*b*k+a^2*n) -
      (a*b*(m-n)+(a^2-b^2)*k)^2=(a^2+b^2)^2*(m*n-k^2) := by ring

theorem obstruction (h : 0 < ma x y u v + mb x y u v)
    (hz : (a^2+b^2)*(ma x y u v + mb x y u v)=0) : a=0 ∧ b=0 :=
  flat_parallel a b ((mul_eq_zero.mp hz).resolve_right (ne_of_gt h))

theorem flat_isotropic : ma x y 0 0=x^2+y^2 ∧ mb x y 0 0=x^2+y^2 ∧ im x y 0 0=0 := by
  unfold ma mb iso re im
  constructor
  · ring
  constructor <;> ring

--! 32*b => 31*b
theorem dual_witness :
    (32*b+2*r) - (32*b+r-t) - (r+t-72*(x^2+y^2)) = 72*(x^2+y^2) := by ring

theorem no_cancellation (h₁ : 32*b+2*r=0) (h₂ : 32*b+r-t=0)
    (h₃ : r+t-72*(x^2+y^2)=0) : x=0 ∧ y=0 := by
  have z := dual_witness x y b r t
  exact flat_parallel x y (by linarith)

theorem fixed_curvature_witness (q s : ℝ) (hq : q ≠ 0) (hs : s ≠ 0)
    (h : 72*(x^2+y^2)/(q^4*s^6)=0) : x=0 ∧ y=0 := by
  field_simp at h
  exact flat_parallel x y (by linarith)

end Wave

section Quartic
variable (a b c x y r t : ℝ)
--! -y*r+x*t => y*r+x*t
theorem dual_basis : (x*r+y*t)^2 + (-y*r+x*t)^2=(x^2+y^2)*(r^2+t^2) := by ring

--! (a+b)*(x^2 => (a-b)*(x^2
theorem quartic_trace :
    a*x^2+b*y^2-c*x*y + (a*y^2+b*x^2+c*x*y)=(a+b)*(x^2+y^2) := by ring

--! c^2/4 => c^2/2
theorem quartic_det :
    (a*x^2+b*y^2-c*x*y)*(a*y^2+b*x^2+c*x*y) -
      ((a-b)*x*y+c*(x^2-y^2)/2)^2 = (a*b-c^2/4)*(x^2+y^2)^2 := by ring

theorem quartic_form :
    (a*x^2+b*y^2-c*x*y)*r^2 + 2*((a-b)*x*y+c*(x^2-y^2)/2)*r*t +
    (a*y^2+b*x^2+c*x*y)*t^2 = a*(x*r+y*t)^2 + b*(-y*r+x*t)^2 + c*(x*r+y*t)*(-y*r+x*t) := by ring

theorem mixed_square : (a+b)^2-((a-b)^2+c^2)=4*a*b-c^2 := by ring

theorem quartic_psd (ha : 0 ≤ a) (hb : 0 ≤ b) (h : c^2 ≤ 4*a*b) :
    0 ≤ a*r^2+b*t^2+c*r*t := by
  have ht : 0 ≤ a*r^2+b*t^2 := by positivity
  have hh : (c*r*t)^2 ≤ (a*r^2+b*t^2)^2 := by
    nlinarith only [sq_nonneg (a*r^2-b*t^2),mul_le_mul_of_nonneg_right h (sq_nonneg (r*t))]
  nlinarith

theorem quartic_necessary (h : ∀ u v : ℝ, 0 ≤ a*u^2+b*v^2+c*u*v) :
    0 ≤ a ∧ 0 ≤ b ∧ c^2 ≤ 4*a*b := by
  have ha := h 1 0
  have hb := h 0 1
  norm_num at ha hb
  refine ⟨ha,hb,?_⟩
  rcases ha.eq_or_lt with e|e
  · subst a
    have hh := h (-(b+1)/c) 1
    by_cases hc : c = 0
    · simp [hc]
    simp only [zero_mul,zero_add,one_pow,mul_one] at hh
    rw [mul_div_cancel₀ _ hc] at hh
    linarith
  · have hh := h (-c) (2*a)
    apply le_of_mul_le_mul_left _ e
    nlinarith

theorem amplitude_iff :
    ((a-b)^2+c^2 ≤ (a+b)^2 ∧ 0 ≤ a+b) ↔ (0 ≤ a ∧ 0 ≤ b ∧ c^2 ≤ 4*a*b) := by
  constructor
  · rintro ⟨h,h'⟩
    have h₀ : a*b ≥ 0 := by nlinarith [sq_nonneg c]
    refine ⟨?_,?_,by nlinarith⟩
    · nlinarith [mul_nonneg (show 0 ≤ a+b from h') (show 0 ≤ a+b from h')]
    · nlinarith
  · rintro ⟨ha,hb,hc⟩
    constructor <;> nlinarith

--! (a+b-x)/2 => (a+b-x)/3
theorem small_root (h : x^2=(a-b)^2+c^2) :
    (a-(a+b-x)/2)*(b-(a+b-x)/2)=c^2/4 := by linear_combination h/4

theorem root_lower (h : x^2=(a-b)^2+c^2) (hx : 0 ≤ x) :
    (a+b-x)/2 ≤ a ∧ (a+b-x)/2 ≤ b := by constructor <;> nlinarith [sq_nonneg c]

--! 9/8 => 8/9
theorem coupling_normalization (m : ℝ) :
    ((6*a)^2+(6*b)^2)*m^2/4 ≤ 8*x ↔ 9/8*(a^2+b^2)*m^2 ≤ x := by
  constructor <;> intro <;> linarith

theorem combined_shift (h : 9/8*a ≤ b) (hx : 0 ≤ x) (ht : 4*t ≤ x) (ha : 0 ≤ a) :
    0 ≤ 16*b*x - 72*a*t := by
  nlinarith [mul_le_mul_of_nonneg_right h hx,mul_le_mul_of_nonneg_left ht ha]

theorem averaged_coefficient : (16*a+16*b)/2=8*(a+b) := by ring

end Quartic
section Shock
variable (c x A w : ℝ)
--! c^2-1 => c^2+1
theorem shock_x : (c^2-1)*x-c = x*c^2-x-c := by ring

theorem shock_first (y : ℝ → ℝ) (hy : HasDerivAt y (y x ^ 2 - 1) x) :
    HasDerivAt (fun z => A*(-z*y z-1)) (A*(-y x-x*(y x^2-1))) x := by
  have h := ((((hasDerivAt_id x).neg).mul hy).sub_const 1).const_mul A
  exact h.congr_deriv (by simp; ring_nf; simp)

theorem shock_ode (y : ℝ → ℝ) (hy : HasDerivAt y (y x ^ 2 - 1) x) :
    HasDerivAt (fun z => A*(-y z-z*(y z^2-1))) (-2*(1-y x^2)*(A*(-x*y x-1))) x := by
  have h := (hy.neg.sub ((hasDerivAt_id x).mul ((hy.pow 2).sub_const 1))).const_mul A
  exact h.congr_deriv (by simp; ring)

--! = A := => = 2*A :=
theorem constant_F : -(c*(A*(-c-x*(c^2-1)))+(1-c^2)*(A*(-x*c-1))) = A := by ring

theorem dipole_F : -(c*(c^2-1)+(1-c^2)*c)=0 := by ring

theorem dipole_shift (hc : c ≠ 0) : (A*c+w)/c=w/c+A := by field_simp; ring

--! 24*(1+5*c^2) => 24*(1+4*c^2)
theorem normalized_shift (hc : c ≠ 0) (hw : w ≠ 0) :
    (-2*c)*(-12*(1+5*c^2)*A/(c*w^4))=24*(1+5*c^2)*A/w^4 := by
  field_simp
  ring

--! 24 ≤ => 25 ≤
theorem shock_low : 24 ≤ 24*(1+5*c^2) := by nlinarith [sq_nonneg c]

theorem shock_high (h : c^2 ≤ 1) : 24*(1+5*c^2) ≤ 144 := by linarith

--! 120 => 100
theorem areal_split : 24*(1+5*c^2) = 144 - 120*(1-c^2) := by ring

--! -2*c^2 => -3*c^2
theorem shock_gap : (1-5*c^2)/2+(c^2-1)/2 = -2*c^2 := by ring

--! (3*c^2-1)^2 => (3*c^2+1)^2
theorem shock_eigen :
    ((1-5*c^2)/2+(c^2-1)/2)^2=4*c^4 ∧
    ((1-5*c^2)/2-(c^2-1)/2)^2=(3*c^2-1)^2 := by constructor <;> ring

theorem shock_zero (hc : c^2=1/3) : (3*c^2-1)^2=0 ∧ 0 < 4*c^4 := by
  rw [hc,show c^4=(c^2)^2 by ring,hc]
  norm_num

theorem shock_trace : 0 < 4*c^4+(3*c^2-1)^2 := by
  by_cases h : c=0
  · subst c; norm_num
  positivity

--! 48*w => 49*w
theorem flat_normalization : 3*(48*w) = 24*(1+5*(1:ℝ)^2)*w := by ring

theorem flat_advance (hx : 0 < x) : A-144*w/x^4 < 0 ↔ x^4*A < 144*w := by
  rw [sub_neg,lt_div_iff₀ (by positivity)]
  ring_nf

theorem flat_coefficient :
    Tendsto (fun z : ℝ => 24*(1+5*Real.cos z^2)) (𝓝 0) (𝓝 144) := by
  have h : Continuous (fun z : ℝ => 24*(1+5*Real.cos z^2)) := by fun_prop
  convert h.tendsto 0 using 2
  norm_num

theorem remainder_log :
    Tendsto (fun z : ℝ => Real.log ((1+Real.cos z)/2)) (𝓝 0) (𝓝 0) := by
  have h : ContinuousAt (fun z : ℝ => Real.log ((1+Real.cos z)/2)) 0 :=
    ContinuousAt.log (by fun_prop) (by norm_num)
  simpa [ContinuousAt] using h

end Shock
section Arc
open Real

theorem arc_sinc :
    Tendsto (fun z : ℝ => sin z/z) (𝓝[>] 0) (𝓝 1) :=
  tendsto_sin_div_nhdsNE_zero.mono_left (nhdsGT_le_nhdsNE 0)

theorem arc_split :
    Tendsto (fun z : ℝ => 24*(1+5*cos z^2)/(sin z/z)^4) (𝓝[>] 0) (𝓝 144) := by
  have h := (flat_coefficient.mono_left (nhdsWithin_le_nhds (s := Set.Ioi 0))).div
    (arc_sinc.pow 4) (by norm_num)
  rw [one_pow, div_one] at h
  exact h

theorem arc_log_loss :
    Tendsto (fun z : ℝ => (cos z - 1)*log z) (𝓝[>] 0) (𝓝 0) := by
  have h : Tendsto (fun z : ℝ => log z*z) (𝓝[>] 0) (𝓝 0) := by
    simpa using tendsto_log_mul_rpow_nhdsGT_zero (show (0:ℝ)<1 by norm_num)
  have k : Tendsto (fun z : ℝ => z⁻¹*(cos z-1)) (𝓝[>] 0) (𝓝 0) := by
    simpa using (hasDerivAt_cos 0).tendsto_slope_zero_right
  have v := h.mul k
  rw [zero_mul] at v
  apply v.congr'
  filter_upwards [self_mem_nhdsWithin] with z hz
  have hn : z ≠ 0 := ne_of_gt (show z > 0 from hz)
  field_simp

theorem arc_GR :
    Tendsto (fun z : ℝ => cos z * log ((1+cos z)/sin z) - 1 - (log (2/z)-1))
      (𝓝[>] 0) (𝓝 0) := by
  have hc : Tendsto cos (𝓝[>] 0) (𝓝 1) := by
    simpa using (continuous_cos.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Set.Ioi 0))
  have ha := (tendsto_const_nhds (x := (1:ℝ))).add hc
  have hb := hc.mul ((ha.log (by norm_num)).sub (arc_sinc.log one_ne_zero))
  have h := (hb.sub arc_log_loss).sub (tendsto_const_nhds (x := log 2))
  rw [log_one,sub_zero,one_mul,sub_zero,show (1:ℝ)+1=2 by norm_num,sub_self] at h
  apply h.congr'
  filter_upwards [self_mem_nhdsWithin, ha.eventually_ne (by norm_num : (1:ℝ)+1 ≠ 0),
    arc_sinc.eventually_ne one_ne_zero] with z hz hz1 hz2
  have hn : z ≠ 0 := ne_of_gt (show z > 0 from hz)
  have hs : sin z ≠ 0 := fun e => hz2 (by simp [e])
  dsimp at hz1 ⊢
  rw [log_div hz1 hs,log_div hs hn,log_div (by norm_num : (2:ℝ) ≠ 0) hn]
  ring

theorem hubble_scale (ell b : ℝ) (hl : 0 < ell) (hb : 0 < b) :
    log (2/(b/ell))-1 = log ((2*ell/exp 1)/b) := by
  rw [div_div_eq_mul_div, div_right_comm, log_div (by positivity : 2*ell/b ≠ 0) (exp_ne_zero 1), log_exp]

theorem arc_both (k : ℝ) :
    Tendsto (fun z : ℝ => cos z * log ((1+cos z)/sin z) - 1 +
      k*(24*(1+5*cos z^2)/(sin z/z)^4) - (log (2/z)-1+k*144)) (𝓝[>] 0) (𝓝 0) := by
  have h := arc_GR.add (tendsto_const_nhds (x := k) |>.mul (arc_split.sub (tendsto_const_nhds (x := 144))))
  rw [sub_self,mul_zero,add_zero] at h
  apply h.congr'
  filter_upwards with z
  ring
end Arc

section Dispersion
variable (j m M X G g h z a b : ℝ)
--! -2*j => -3*j
theorem jacobi_coeff : (j-20)*(j-30) = j^2-2*j*25+600 := by ring

--! 21-j => 22-j
theorem eliminate_g5 (h₁ : 2*X+g=(1-2*j)*a+(41-2*j)*b) (h₂ : g=a-b) :
    X=(21-j)*b-j*a := by linarith

theorem spin_floor (hj : 4 ≤ j) : 20 ≤ j*(j+1) := by nlinarith

--! ≤ 1 := => ≤ 0 :=
theorem spin_bound (hj : 4 ≤ j) : 21-j*(j+1) ≤ 1 := by nlinarith

--! 21- => 22-
theorem spin_four : 21-(4:ℝ)*(4+1)=1 := by norm_num

theorem negative_spin (hj : 5 ≤ j) : 21-j*(j+1) ≤ -9 := by nlinarith

theorem even_kernel (hj : 0 ≤ j) (ha : 0 ≤ a) : 0 ≤ j*(j+1)*a := by positivity

theorem next_spin_four : ((20:ℝ)-20)*(20-30)/4=0 := by norm_num

theorem next_spin_five : ((30:ℝ)-20)*(30-30)/4=0 := by norm_num

theorem equality_excluded (ha : 0 < a) (h₁ : X=a) (h₂ : X=(20-20)*(20-30)*a/4) : False := by
  linarith

theorem gap_kernel (hj : 4 ≤ j) (hm : M^2 ≤ m^2) (hb : 0 ≤ b) :
    M^2*((21-j*(j+1))*b) ≤ m^2*b := by
  rw [← mul_assoc]
  apply mul_le_mul_of_nonneg_right _ hb
  nlinarith [mul_le_mul_of_nonneg_left (spin_bound j hj) (sq_nonneg M)]

theorem phase_square (w : ℂ) : ‖w^2‖=‖w‖^2 := by rw [norm_pow]

theorem same_helicity {ι : Type} (S : Finset ι) (w : ι → ℂ) :
    ‖∑ i ∈ S, (w i)^2‖ ≤ ∑ i ∈ S, ‖w i‖^2 := by
  refine (norm_sum_le S (fun i => (w i)^2)).trans (le_of_eq ?_)
  apply Finset.sum_congr rfl
  intro i _
  exact phase_square (w i)

theorem opposite_helicity {ι : Type} (S : Finset ι) (spin mass weight : ι → ℝ)
    (hj : ∀ i ∈ S, 4 ≤ spin i) (hm : ∀ i ∈ S, M^2 ≤ (mass i)^2)
    (hw : ∀ i ∈ S, 0 ≤ weight i) :
    M^2*(∑ i ∈ S, (21-spin i*(spin i+1))*weight i) ≤
    ∑ i ∈ S, mass i ^ 2 * weight i := by
  rw [Finset.mul_sum]
  exact sum_le_sum fun i hi => gap_kernel _ _ _ _ (hj i hi) (hm i hi) (hw i hi)

theorem subtracted_bound (h₁ : M^2*X ≤ b) (h₂ : z ≤ a) (h₃ : g=a+b) :
    M^2*X ≤ g-z := by linarith

theorem finite_spectral {ι κ : Type} (S : Finset ι) (T : Finset κ)
    (spin mass weight : ι → ℝ) (w : κ → ℂ) (loss : κ → ℝ)
    (hj : ∀ i ∈ S, 4 ≤ spin i) (hm : ∀ i ∈ S, M^2 ≤ mass i^2)
    (hw : ∀ i ∈ S, 0 ≤ weight i) (hl : ∀ i ∈ T, 0 ≤ loss i)
    (hx : X = (∑ i ∈ S, (21-spin i*(spin i+1))*weight i) - ∑ i ∈ T, loss i)
    (hg : g = (∑ i ∈ T, ‖w i‖^2) + ∑ i ∈ S, mass i^2*weight i) :
    M^2*X ≤ g-‖∑ i ∈ T, (w i)^2‖ := by
  have hh := opposite_helicity M S spin mass weight hj hm hw
  have hz : 0 ≤ M^2*(∑ i ∈ T, loss i) := mul_nonneg (sq_nonneg M) (sum_nonneg hl)
  have ht := same_helicity T w
  rw [hx,mul_sub,hg]
  linarith

--! M^2/4 ≤ => M^2/3 ≤
theorem physical_bound (hG : 0 < G) (hh : M^2*(2*Real.pi*G*z^2) ≤ g-h) :
    z^2*M^2/4 ≤ (g-h)/(8*Real.pi*G) := by
  rw [le_div_iff₀ (by positivity)]
  linarith

theorem bern_follows (hh : M^2*X ≤ g-|h|) : M^2*X ≤ g := by linarith [abs_nonneg h]

theorem strict_gain (hh : h ≠ 0) : g-|h| < g := by linarith [abs_pos.mpr hh]

theorem zero_margin (hm : 0 < M) (hx : 0 ≤ X) (hh : M^2*X ≤ g-g) : X=0 := by
  by_contra hn
  have hpos : 0 < X := lt_of_le_of_ne hx (Ne.symm hn)
  have : 0 < M^2*X := by positivity
  linarith

theorem pass_to_limit (u v : ℕ → ℝ) (hu : Tendsto u atTop (𝓝 X)) (hv : Tendsto v atTop (𝓝 g))
    (h : ∀ n, M^2*u n ≤ v n) : M^2*X ≤ g :=
  le_of_tendsto_of_tendsto' (tendsto_const_nhds.mul hu) hv h

end Dispersion
section Strings
variable (i j n a b k x : ℝ)
--! 4*i*j => 3*i*j
theorem euler_partial : (i+j)^2*(i+j)=(i^2+j^2)*(i+j)+4*i*j*(i+j)/2 := by ring

theorem triangle_shuffle (s t u : ℝ) (h₁ : s=2*t+4*u) (h₂ : s=2*t+x) : x=4*u := by linarith

theorem telescoping_A (h₀ : n ≠ 0) (h₁ : n-1 ≠ 0) (h₂ : n+1 ≠ 0) :
    2/(n*(n-1)*(n+1))=1/((n-1)*n)-1/(n*(n+1)) := by field_simp; ring

--! 4*a*x => 2*a*x
theorem product_step :
    (2*a^2-b)+4*a*x+x^2=2*(a+x)^2-(b+x^2) := by ring

--! k*(k-1)/2 => k*(k+1)/2
theorem power_jet :
    k*b+k*(k-1)/2*a^2+k*a^2+b=(k+1)*b+(k+1)*k/2*a^2 := by ring

theorem heterotic_tail : (1:ℝ)-1/2-1/2=0 := by norm_num

theorem bosonic_tail : (3:ℝ)-2/2-2/2=1 := by norm_num

theorem box_telescoping (h₁ : n-1 ≠ 0) (h₂ : n+1 ≠ 0) :
    1/(n-1)^2-1/(n+1)^2=4*n/((n-1)^2*(n+1)^2) := by field_simp; ring

--! -1/n+ => +1/n+
theorem harmonic_tail (h : n ≠ 0) (hp : n+1 ≠ 0) :
    1/(n^2*(n+1))=1/n^2-1/n+1/(n+1) := by field_simp; ring

--! x-3/2 => x-5/2
theorem second_sum : 2*(x-1)-(x-1)-(x-3/2)=1/2 := by ring

theorem second_binomial : (1:ℝ)+1/4-1/4=1 := by norm_num

theorem super_margin (h : 0 < x) : 0 < 2*x-|(0:ℝ)| := by rw [abs_zero]; linarith

theorem heterotic_margin (h : 0 < x) : 0 < 2*x+1-|(0:ℝ)| := by rw [abs_zero]; linarith

theorem bosonic_margin (h : 0 < x) : 1 < 2*x+3-|(1:ℝ)| := by rw [abs_one]; linarith

end Strings
end
end Cert
#print axioms Cert.ricci_trace
#print axioms Cert.kappa_ratio
#print axioms Cert.kappa_ds
#print axioms Cert.siklos_condition
#print axioms Cert.flat_parallel
#print axioms Cert.polar_tau
#print axioms Cert.polar_kappa
#print axioms Cert.ds_no_siklos
#print axioms Cert.polar_patch
#print axioms Cert.ads_patch
#print axioms Cert.spin_raising
#print axioms Cert.polar_D
#print axioms Cert.principal_nilpotent
#print axioms Cert.boost_hessian
#print axioms Cert.boost_first
#print axioms Cert.boost_borderline
#print axioms Cert.boost_perturbation
#print axioms Cert.inverse_p_recursion
#print axioms Cert.triangular_trace
#print axioms Cert.right_division
#print axioms Cert.plain_contact
#print axioms Cert.product_norm
#print axioms Cert.ma_squares
#print axioms Cert.mb_squares
#print axioms Cert.ma_nonneg
#print axioms Cert.mb_nonneg
#print axioms Cert.trace_M
#print axioms Cert.determinant_M
#print axioms Cert.singular_iff
#print axioms Cert.gram
#print axioms Cert.semidefinite
#print axioms Cert.characteristic
#print axioms Cert.eigen_factor
#print axioms Cert.eigen_order
#print axioms Cert.zero_trace
#print axioms Cert.spin_double
#print axioms Cert.rotation_norm
#print axioms Cert.rotated_trace
#print axioms Cert.rotation_anisotropy
#print axioms Cert.rotated_det
#print axioms Cert.obstruction
#print axioms Cert.flat_isotropic
#print axioms Cert.dual_witness
#print axioms Cert.no_cancellation
#print axioms Cert.fixed_curvature_witness
#print axioms Cert.dual_basis
#print axioms Cert.quartic_trace
#print axioms Cert.quartic_det
#print axioms Cert.quartic_form
#print axioms Cert.mixed_square
#print axioms Cert.quartic_psd
#print axioms Cert.quartic_necessary
#print axioms Cert.amplitude_iff
#print axioms Cert.small_root
#print axioms Cert.root_lower
#print axioms Cert.coupling_normalization
#print axioms Cert.combined_shift
#print axioms Cert.averaged_coefficient
#print axioms Cert.shock_x
#print axioms Cert.shock_first
#print axioms Cert.shock_ode
#print axioms Cert.constant_F
#print axioms Cert.dipole_F
#print axioms Cert.dipole_shift
#print axioms Cert.normalized_shift
#print axioms Cert.shock_low
#print axioms Cert.shock_high
#print axioms Cert.areal_split
#print axioms Cert.shock_gap
#print axioms Cert.shock_eigen
#print axioms Cert.shock_zero
#print axioms Cert.shock_trace
#print axioms Cert.flat_normalization
#print axioms Cert.flat_advance
#print axioms Cert.flat_coefficient
#print axioms Cert.remainder_log
#print axioms Cert.arc_sinc
#print axioms Cert.arc_split
#print axioms Cert.arc_log_loss
#print axioms Cert.arc_GR
#print axioms Cert.hubble_scale
#print axioms Cert.arc_both
#print axioms Cert.jacobi_coeff
#print axioms Cert.eliminate_g5
#print axioms Cert.spin_floor
#print axioms Cert.spin_bound
#print axioms Cert.spin_four
#print axioms Cert.negative_spin
#print axioms Cert.even_kernel
#print axioms Cert.next_spin_four
#print axioms Cert.next_spin_five
#print axioms Cert.equality_excluded
#print axioms Cert.gap_kernel
#print axioms Cert.phase_square
#print axioms Cert.same_helicity
#print axioms Cert.opposite_helicity
#print axioms Cert.subtracted_bound
#print axioms Cert.finite_spectral
#print axioms Cert.physical_bound
#print axioms Cert.bern_follows
#print axioms Cert.strict_gain
#print axioms Cert.zero_margin
#print axioms Cert.pass_to_limit
#print axioms Cert.euler_partial
#print axioms Cert.triangle_shuffle
#print axioms Cert.telescoping_A
#print axioms Cert.product_step
#print axioms Cert.power_jet
#print axioms Cert.heterotic_tail
#print axioms Cert.bosonic_tail
#print axioms Cert.box_telescoping
#print axioms Cert.harmonic_tail
#print axioms Cert.second_sum
#print axioms Cert.second_binomial
#print axioms Cert.super_margin
#print axioms Cert.heterotic_margin
#print axioms Cert.bosonic_margin
