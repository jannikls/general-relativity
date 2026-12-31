import Spectral
namespace Axis
open Real
theorem transmission {q v : ℝ} (hq : 1 ≤ q) (hv : 0 < v) :
    (q-1)/(q+v) ≤ q/v := by
  rw [div_le_div_iff₀ (by linarith) hv]
  nlinarith [sq_nonneg q]
theorem weak_vertical {v q : ℝ} (hv : 0 < v) (hw : v ≤ 1) (hq : 1 ≤ q) :
    1 ≤ q/v := by rw [le_div_iff₀ hv]; linarith
theorem current_sign {x y g b : ℝ} (h : x=g*(b-y)) (hg : 0 ≤ g) (hb : 0 ≤ b) :
    -x ≤ g*y := by nlinarith
theorem sigma (w t : ℝ) : 2*(4*w+t)-(2*w+t)=6*w+t := by ring
theorem loss_exponent (w t : ℝ) :
    2*(4*w+t)-(2*w+t)-|t| ≤ 6*w := by linarith [le_abs_self t]
theorem heat_exponent {a s w d E : ℝ} (ha : 0 < a) (hw : 0 < w) :
    a*s/(2*w)*(E*w*d/a + 2-15/4+8*w^2/a) =
    s*(E*d/2+4*w-7*a/(8*w)) := by field_simp; ring
theorem band_upper {q u a b : ℝ} (hq : 2 ≤ q) (ha : a ≤ b) :
    a*(q-2)-6*u ≤ b*(q-2)-6*u := by nlinarith
theorem scale_jacobian {a d r : ℝ} (ha : 0 < a) (hd : 0 < d) (hr : 0 < r) :
    a^3/(8*π^2*r*(d/(2*r)))/a^2=a/(4*π^2*d) := by field_simp; norm_num
theorem weight_identity {a u S : ℝ} (ha : 0 < a) (hu : 0 < u) :
    u*(S^2/(2*(u/a)))=a*S^2/2 := by field_simp
theorem vertical_remainder {s c h y z σ : ℝ} (hs : s^2=4) (hc : h^2+c^2=1) :
    8+(σ^2-15/4+4*y^2)*c^2+2*s*σ*c*h+z^2-2*s*z =
    (σ*c+s*h)^2+(z-s)^2+(1/4+4*y^2)*c^2 := by
  linear_combination -(1+h^2)*hs - 4*hc
theorem slope {b z s : ℝ} (hs : s^2=4) : b^2-4 ≤ b^2+z^2+2*s*z := by
  nlinarith [sq_nonneg (z+s)]
theorem frame_positive {F G : ℝ} : 0 < 1+F^2+G^2-2*G^2/(1+F^2+G^2) := by
  rw [sub_pos, div_lt_iff₀ (by positivity)]
  nlinarith [sq_nonneg (F^2+G^2),sq_nonneg F]
theorem frame_identity (F G : ℝ) :
    (1+F^2+G^2)^2-2*G^2=(1+F^2)^2+2*F^2*G^2+G^4 := by ring
theorem sqrt_tangent {x g : ℝ} (hp : 0 < g) (hx : 0 ≤ x) :
    √x ≤ 2*g + (x-4*g^2)/(4*g) := by
  rw [← sub_le_iff_le_add',le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (√x-2*g),Real.sq_sqrt hx]
theorem signed_average (x y z : ℝ) : ((x+y)^2+z+(x-y)^2+z)/2=x^2+y^2+z := by ring
theorem strip_debit {d w t : ℝ} (ht : 0 ≤ t) (hw : t ≤ w) :
    min (d*w) 0 ≤ d*t := by
  rcases le_total d 0 with h|h
  · exact (min_le_left _ _).trans (mul_le_mul_of_nonpos_left hw h)
  · exact (min_le_right _ _).trans (mul_nonneg h ht)
theorem tau_bound {d t m : ℝ} (hd : 0 ≤ d) (h : d ≤ 1) (hm : m ≤ 24/37) :
    d*t+m ≤ max t 0+24/37 := by
  rcases le_total t 0 with ht|ht
  · rw [max_eq_right ht]; nlinarith
  · rw [max_eq_left ht]; nlinarith
theorem horizon_lower {t w : ℝ} (ht : -(24/35) ≤ t) (hw : 3.04 ≤ w) :
    36 < Real.pi*(4*w+t) := by nlinarith [Real.pi_gt_d2]
theorem check_min_w : (8/25:ℝ)/(12/37)^2>3.04 := by norm_num
theorem hot_bound {t s : ℝ} (ht : t ≤ 3) (hs : s ≤ 1/Real.pi) :
    (t+s)/2 ≤ 2 := by
  have h : 1/Real.pi ≤ 1 := by rw [div_le_iff₀ Real.pi_pos]; linarith [Real.pi_gt_three]
  linarith
theorem gain_cost {x y r u : ℝ} (hx : 0 ≤ x) (hy : y ≤ 2) (hu : u ≤ 1)
    (hr : 1-u ≤ r) : x-r*(x+2) ≤ u*x-(1-u)*y := by
  nlinarith [mul_le_mul_of_nonneg_left hy (sub_nonneg.mpr hu),mul_le_mul_of_nonneg_right hr (show 0 ≤ x+2 by linarith)]
theorem high_energy {z w : ℝ} (hw : 0 ≤ w) (hz : 130 ≤ z) (h : w ≤ 133/1000*z) :
    (9/10*z)^2 ≤ z^2-23/4-4*w-8*w^2 := by
  nlinarith [mul_self_le_mul_self hw h, mul_nonneg (show 0 ≤ z-130 by linarith) (show 0 ≤ z by linarith)]
theorem ratio_cut : 37/(8*35:ℝ) < 133/1000 := by norm_num
theorem large_u {u t : ℝ} (hu : 30 ≤ u) (ht : u-24/35 ≤ t) : 0.97*u ≤ t := by linarith
theorem old_slope_cut : (37:ℝ)/35 < 1.0573 := by norm_num
end Axis

namespace Axis
open Real Set MeasureTheory
theorem old_tail_constant : (35/37:ℝ)/(12/37)^2 < 9 := by norm_num
theorem new_tail_constant : (8.99:ℝ)< (35/37:ℝ)/(12/37)^2 := by norm_num
theorem laplace_zero {l : ℝ} (h : 0 < l) :
    (∫ x : ℝ in Ioi 0, exp (-l*x))=1/l := by
  rw [integral_exp_mul_Ioi (neg_lt_zero.mpr h)]
  simp
theorem laplace_one {l : ℝ} (h : 0 < l) :
    (∫ x : ℝ in Ioi 0, x * exp (-l*x))=1/l^2 := by
  have g := integral_rpow_mul_exp_neg_mul_rpow (p:=1) (q:=1) (by norm_num) (by norm_num) h
  rw [show -((1:ℝ)+1)/1 = -(2:ℝ) by norm_num,Real.rpow_neg h.le,
      show ((1:ℝ)+1)/1 = 2 by norm_num] at g
  simpa [Real.rpow_two,Real.Gamma_two,one_div] using g

noncomputable def envelope (l x : ℝ) :=
  (exp (-l*x)+(4732/10000)*(x*exp (-l*x)))/2
theorem laplace_integrable {l : ℝ} (h : 0 < l) :
    IntegrableOn (fun x : ℝ => exp (-l*x)) (Ioi 0) ∧
    IntegrableOn (fun x : ℝ => x*exp (-l*x)) (Ioi 0) := by
  constructor
  · simpa using integrableOn_rpow_mul_exp_neg_mul_rpow (p:=1) (s:=0) (by norm_num) (by norm_num) h
  · simpa using integrableOn_rpow_mul_exp_neg_mul_rpow (p:=1) (s:=1) (by norm_num) (by norm_num) h
theorem laplace_bound {l : ℝ} (h : 0 < l) :
    (∫ x in Ioi 0, envelope l x)=(1/l+(4732/10000)/l^2)/2 := by
  obtain ⟨h0,h1⟩ := laplace_integrable h
  unfold envelope
  rw [integral_div,integral_add h0 (h1.const_mul _),integral_const_mul,laplace_zero h,laplace_one h]
  ring
theorem heat_to_graph {l c : ℝ} {K : ℝ → ℝ} (hl : 0 < l)
    (dom : ∀ t : ℝ, 0 < t →
      K t ≤ exp (-(4-8*c)*t)*(exp (t/4)*(1/t+4732/10000)/2))
    (hi : IntegrableOn (fun t => t*exp (-(l+8*c-15/4)*t)*K t) (Ioi 0)) :
    (∫ t in Ioi 0, t*exp (-(l+8*c-15/4)*t)*K t) ≤ (1/l+(4732/10000)/l^2)/2 := by
  rw [← laplace_bound hl]
  obtain ⟨h0,h1⟩ := laplace_integrable hl
  have he : IntegrableOn (envelope l) (Ioi 0) := by
    exact (h0.add (h1.const_mul (4732/10000:ℝ))).div_const 2
  apply integral_mono_ae hi he
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
  change 0 < t at ht
  refine (mul_le_mul_of_nonneg_left (dom t ht) (show 0 ≤ t*exp (-(l+8*c-15/4)*t) by positivity)).trans ?_
  unfold envelope
  rw [← graph_integrand t l ht]
  apply le_of_eq
  rw [show -l*t= -(l+8*c-15/4)*t+ -(4-8*c)*t+t/4 by ring,exp_add,exp_add]
  ring

theorem lemma_A {ι : Type*} (s : Finset ι) (coef p eigs : ι → ℝ) {l c : ℝ} {K : ℝ → ℝ}
    (hl : 0 < l) (hn : ∀ i ∈ s, eigs i ≠ 0)
    (dom : ∀ t : ℝ, 0 < t →
      K t ≤ exp (-(4-8*c)*t)*(exp (t/4)*(1/t+4732/10000)/2))
    (hi : IntegrableOn (fun t => t*exp (-(l+8*c-15/4)*t)*K t) (Ioi 0))
    (spec : (∑ i ∈ s, (p i / eigs i)^2) ≤ ∫ t in Ioi 0, t*exp (-(l+8*c-15/4)*t)*K t) :
    (∑ i ∈ s, coef i*p i)^2 ≤ (1/l+4732/10000/l^2)/2*∑ i ∈ s,(eigs i*coef i)^2 :=
  graph_finite s coef p eigs hn (spec.trans (heat_to_graph hl dom hi))
end Axis
