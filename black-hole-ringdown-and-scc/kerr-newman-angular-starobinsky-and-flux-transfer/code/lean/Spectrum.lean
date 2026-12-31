import Regular
import Limits
namespace Coupled
noncomputable section
open Set
set_option maxHeartbeats 3000000
variable {x l k u : ℝ} {p v : ℝ → ℝ}
theorem deriv_a (x l k u : ℝ) : HasDerivAt (a x l k) (da x l k u) u := by
  have du := hasDerivAt_id' u
  have t := ((du.mul_const (G x l k)).const_add (F x l k)).sub
    ((((ds u).mul_const (k^2)).mul_const x).mul_const ((1-x)^2) |>.fun_mul
       (((du.mul_const k).mul_const x).const_add (l-3/2)))
  exact t.congr_deriv (by unfold da; ring)

theorem deriv_h (x l k u : ℝ) : HasDerivAt (h x l k) (dh x k u) u := by
  have t := ((((((hasDerivAt_id' u).fun_pow 2).mul_const (x^2)).mul_const ((1-x)^2)).const_sub
      (x^4)).const_mul (k^3)).const_add (k*((1-2*x)*l^2+(4*x-3)*l-3*x/2+9/4))
  exact t.congr_deriv (by unfold dh; ring)

theorem deriv_j (x l k u : ℝ) : HasDerivAt (j x l k) (dh x k u) u := by
  have t := (((((hasDerivAt_id' u).fun_pow 2).mul_const ((1-x)^2)).const_sub 1).const_mul
      (k^3*x^2)).const_add (k*((x^2-2*x)*l^2+l*x^2-15*x^2/4+9*x/2))
  exact t.congr_deriv (by unfold dh; ring)

theorem transport (hx : 0 < x) (H : reg x l k p v) :
    reg x l (-k) (fun u => (act x l k u (p u) (v u)).1)
      (fun u => (act x l k u (p u) (v u)).2) := by
  obtain ⟨hp,hv,ht⟩ := H
  refine ⟨?_,?_,?_⟩
  · simp only [act,a,s,h]
    fun_prop
  · simp only [act,a,s,j]
    fun_prop
  intro u hu
  obtain ⟨d,e,hd,he,h1,h2⟩ := ht u hu
  refine ⟨_,_,((deriv_a x l k u).fun_mul hd).add (((ds u).fun_mul (deriv_h x l k u)).fun_mul he),
    ((deriv_j x l k u).fun_mul hd).add ((deriv_a x l (-k) u).fun_mul he),?_,?_⟩
  · simp only [act]
    linear_combination a x l k u*h1 + x*h x l k u*h2 + p u*map_pp x l k u + v u*map_pv x l k u
  · simp only [act]
    apply mul_left_cancel₀ hx.ne'
    linear_combination s u*j x l k u*h1 + x*a x l (-k) u*h2 +
      x*p u*map_vp x l k u + s u*v u*map_vv x l k u

theorem endpoints (hx : 0 < x) (H : reg x l k p v) (hu : u ∈ Ioo (-1:ℝ) 1)
    (hne : p u ≠ 0 ∨ v u ≠ 0) : p 1 ≠ 0 ∧ p (-1) ≠ 0 := by
  constructor
  · intro hn
    obtain ⟨h1,h2⟩ := pole_unique hx H hn
    exact hne.elim (fun h => h (h1 (Ioo_subset_Icc_self hu))) (fun h => h (h2 (Ioo_subset_Icc_self hu)))
  · intro hs
    obtain ⟨h1,h2⟩ := pole_unique hx (reflect_reg H) hs
    have hu' : -u ∈ Icc (-1:ℝ) 1 := ⟨by linarith [hu.2],by linarith [hu.1]⟩
    have hp : p (- -u) = 0 := h1 hu'
    have hv : -v (- -u) = 0 := h2 hu'
    simp only [neg_neg,neg_eq_zero] at hp hv
    exact hne.elim (fun h => h hp) (fun h => h hv)

theorem spectral_moving (hx : 0 < x) (hx1 : x < 1) (hk : k ≠ 0)
    (H : reg x l k p v) (hp : p 1 ≠ 0) (hm : p (-1) ≠ 0) : 0 < N x l k := by
  let c := (F x l k + G x l k)*p 1 / p (-1)
  have hn : (F x l k+G x l k)*p 1 = c*p (-1) := (div_mul_cancel₀ _ hm).symm
  have H' := sub_reg (transport hx H) (reflect_reg H) c
  have h := pole_unique hx H' (by rw [north,hn,sub_self])
  have hs := h.1 (left_mem_Icc.mpr (by norm_num : (-1:ℝ) ≤ 1))
  dsimp only at hs
  rw [south,neg_neg] at hs
  exact strict_spectral x l k _ _ c hx hx1 hk hp hm hn (sub_eq_zero.mp hs)

theorem static_gap (hx : 0 < x) (H : reg x l 0 p v) (hp : p 1 ≠ 0) :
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

theorem spectral_positive (hx : 0 < x) (hx1 : x < 1) (H : reg x l k p v)
    (hu : u ∈ Ioo (-1:ℝ) 1) (hne : p u ≠ 0 ∨ v u ≠ 0) : 0 < N x l k := by
  obtain ⟨hn,hs⟩ := endpoints hx H hu hne
  by_cases hk : k = 0
  · subst k
    rcases static_gap hx H hn with h | h <;> apply static_strict x l hx <;> nlinarith
  · exact spectral_moving hx hx1 hk H hn hs

theorem coupled_constant (Q lam w z : ℝ) (hq : Q ≠ 0) (hd : Q^2 < 1)
    (H : reg (Q^2) (Q*lam) (freq z (Q^2)) p v)
    (hu : u ∈ Ioo (-1:ℝ) 1) (hne : p u ≠ 0 ∨ v u ≠ 0) :
    0 < raw Q lam (Q*freq z (Q^2)) ∧ 0 < 2*Q^2*w^2+raw Q lam (Q*freq z (Q^2))/8 := by
  have hh := spectral_positive (sq_pos_of_ne_zero hq) hd H hu hne
  rw [← scaling Q lam _ hq] at hh
  have hn := pos_of_mul_pos_right hh (by positivity)
  exact ⟨hn,by positivity⟩

end
end Coupled
