import Spectrum
import Boundary
import HalfLine
noncomputable section
open Set MeasureTheory Filter Topology
open scoped FourierTransform SchwartzMap
set_option maxHeartbeats 6000000
namespace Separation
section
theorem RGoodhorizon_factor (xi : ℂ) :
    (1 - Complex.I*xi)*(-(Complex.I*xi))*(-1 - Complex.I*xi) = Complex.I*xi*(1+xi^2) := by
  have h := Complex.I_sq
  linear_combination (-(Complex.I*xi^3))*h
end
end Separation
namespace Separation
section
theorem RGoodX_det (r a q s c : ℝ) (hsc : s^2 + c^2 = 1) :
    q*((r^2-2*r+a^2+q) - a^2*s^2) - ((r^2+a^2*c^2) - 2*q*r + q^2) = (q-1)*(r^2+a^2*c^2) := by
  have hc : c^2 = 1 - s^2 := by linarith
  rw [hc]; ring
end
end Separation
namespace Separation
section
theorem RGoodcrossing_radius (r a q k : ℝ) :
    (r^2-2*r+a^2+q)*2^2 - 2*(r^2+a^2)*2 + k = 0 ↔ 8*r = k + 4*q := by
  constructor <;> intro h <;> linarith
end
end Separation
namespace Coupled
section
variable (x l k u : ℝ)
theorem RGoodreflection (p v : ℝ) :
    (act x l (-k) (-u) p (-v)) = ((act x l k u p v).1,-(act x l k u p v).2) := by
  simp only [act, a, h, j, s, F, G, Y]
  apply Prod.ext <;> dsimp <;> ring
end
end Coupled
namespace Coupled
section
variable {x l k u : ℝ} {p v : ℝ → ℝ}
theorem RGoodds (u : ℝ) : HasDerivAt s (-2*u) u := by
  exact (((hasDerivAt_id' u).fun_pow 2).const_sub 1).congr_deriv (by norm_num)
end
end Coupled
namespace Coupled
section
variable {x l k u : ℝ} {p v : ℝ → ℝ}
theorem RGooden_deriv (hx : 0 < x) (H : reg x l k p v) (hu : u ∈ Ioo (-1:ℝ) 1) :
    HasDerivAt (en p v)
    ((1+x)*k*(p u^2-s u*v u^2)+2*((3/2-l)/x+(3/2+l)+(1+x)*k*u)*p u*v u+6*u*v u^2) u := by
  obtain ⟨d,e,hd,he,h1,h2⟩ := H.2.2 u hu
  apply ((hd.fun_pow 2).add ((ds u).fun_mul (he.fun_pow 2))).congr_deriv
  unfold A at h1
  unfold B at h2
  norm_num
  have h : x ≠ 0 := hx.ne'
  field_simp
  ring_nf at *
  grind
end
end Coupled
namespace Coupled
section
variable (x d k E z w : ℝ)
theorem RGoodrationalized (he : 0 ≤ 9/4+x*E) :
    3/2+x*shift E x = Real.sqrt (9/4+x*E) := by
  unfold shift
  have hh : Real.sqrt (9/4+x*E)+3/2 ≠ 0 := by positivity
  rw [← mul_div_assoc, ← eq_sub_iff_add_eq', div_eq_iff hh]
  nlinarith [Real.sq_sqrt he]
end
end Coupled
namespace Coupled
section
variable {x l k u : ℝ} {p v : ℝ → ℝ}
theorem RGoodderiv_a (x l k u : ℝ) : HasDerivAt (a x l k) (da x l k u) u := by
  have du := hasDerivAt_id' u
  have t := ((du.mul_const (G x l k)).const_add (F x l k)).sub
    ((((ds u).mul_const (k^2)).mul_const x).mul_const ((1-x)^2) |>.fun_mul
       (((du.mul_const k).mul_const x).const_add (l-3/2)))
  exact t.congr_deriv (by unfold da; ring)
end
end Coupled
namespace Coupled
section
variable {x l k u : ℝ} {p v : ℝ → ℝ}
theorem RGoodstatic_gap (hx : 0 < x) (H : reg x l 0 p v) (hp : p 1 ≠ 0) :
    l ≤ -3/2 ∨ 3/2 < l := by
  by_contra! h
  let f := fun u => s u^2*p u*v u
  have diff : ∀ u ∈ Ioo (-1:ℝ) 1, ∃ d, HasDerivAt f d u ∧ 0 ≤ d ∧ (d = 0 → p u = 0) := by
    intro u hu
    obtain ⟨d,e,hd,he,h1,h2⟩ := H.2.2 u hu
    have hs := s_pos hu
    have hi := (((ds u).fun_pow 2).fun_mul hd).fun_mul he
    have hid : HasDerivAt f (s u^2*((3/2-l)/x)*v u^2+s u*(3/2+l)*p u^2) u := by
      apply hi.congr_deriv
      simp only [A,B,mul_zero,zero_mul,zero_div,add_zero,zero_add,sub_zero] at h1 h2
      norm_num
      apply mul_left_cancel₀ hx.ne'
      field_simp
      ring_nf at *
      grind
    have h1' : 0 ≤ s u^2*((3/2-l)/x)*v u^2 := by
      have : 0 ≤ 3/2-l := by linarith [h.2]
      positivity
    have h2' : 0 < s u*(3/2+l) := mul_pos hs (by linarith [h.1])
    refine ⟨_,hid,add_nonneg h1' (mul_nonneg h2'.le (sq_nonneg _)),?_⟩
    intro hz
    by_contra he'
    linarith [mul_pos h2' (sq_pos_of_ne_zero he')]
  have hpc := H.1
  have hvc := H.2.1
  have mono : MonotoneOn f (Icc (-1:ℝ) 1) := by
    apply mono_aux (by unfold f s; fun_prop)
    intro u hu
    obtain ⟨d,hd,hn,_⟩ := diff u hu
    exact ⟨d,hd,hn⟩
  have flat : EqOn f (fun _ => 0) (Ioo (-1:ℝ) 1) := by
    intro u hu
    have h1 := mono (left_mem_Icc.mpr (by norm_num)) (Ioo_subset_Icc_self hu) hu.1.le
    have h2 := mono (Ioo_subset_Icc_self hu) (right_mem_Icc.mpr (by norm_num)) hu.2.le
    have hl : f (-1) = 0 := by simp [f,s]
    have hr : f 1 = 0 := by simp [f,s]
    exact le_antisymm (h2.trans_eq hr) (hl.symm.trans_le h1)
  have hz : EqOn p (fun _ => 0) (Ioo (-1:ℝ) 1) := by
    intro u hu
    obtain ⟨d,hd,_,hzero⟩ := diff u hu
    apply hzero
    have h0 := (hasDerivAt_const u (0:ℝ)).congr_of_eventuallyEq
      (show f =ᶠ[nhds u] (fun _ => 0) from Filter.eventually_of_mem (isOpen_Ioo.mem_nhds hu) (fun _ ht => flat ht))
    exact hd.unique h0
  have hh := hz.closure hpc continuous_const
  rw [closure_Ioo (by norm_num : (-1:ℝ) ≠ 1)] at hh
  exact hp (hh (right_mem_Icc.mpr (by norm_num)))
end
end Coupled
namespace HalfLine
section
theorem RGoodshift (f : ℝ → ℂ) (t y : ℝ) : 𝓕 (packet f t) y = 𝓕 f (y+t) := by
  simp only [Real.fourier_real_eq_integral_exp_smul, smul_eq_mul, packet]
  apply integral_congr_ae
  filter_upwards with r
  rw [← mul_assoc, ← Complex.exp_add]
  push_cast
  ring_nf
end
end HalfLine
namespace HalfLine
section
theorem RGoodsharp_turn (M : ℝ) (h : 0 < M) :
    (4*M)^2/((4*M)^2-2*M*(4*M)) = 2 := by
  have hp : (4*M)^2-2*M*(4*M) ≠ 0 := by nlinarith [sq_pos_of_pos h]
  rw [div_eq_iff hp]
  ring
end
end HalfLine
namespace Boundary
section
variable (w s B D x k R d r b : ℝ)
theorem RGoodglobal_skew_factor (hb : (b+2)*x=b) :
    (2*(r-1)*(R+b*d)+(2*r+2*b*(r-1))*d-3*(b+2)*(r-x)*d)*(R+b*d)
      - b*(b+2)*(r-x)*d^2 = -(2*r*d-(r-1)*R)*(2*R+3*b*d) := by
  linear_combination (3*R*d+4*b*d^2)*hb
end
end Boundary
namespace Boundary
section
variable (w s B D x k R d r b : ℝ)
theorem RGoodcorner_estimate (p q : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hB : 0 < B) (h : 4*s*q = B*p) :
    0 < (1-Real.exp (-p))/(1-Real.exp (-q)) ∧
    (1-Real.exp (-p))/(1-Real.exp (-q)) ≤ p + 4*s/B := by
  have hp' : Real.exp (-p) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  have hq' : Real.exp (-q) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
  have hh : p/q = 4*s/B := by field_simp; linarith
  exact ⟨div_pos (by linarith) (by linarith),by rw [← hh]; exact bose_bound _ _ hp hq⟩
end
end Boundary
end
