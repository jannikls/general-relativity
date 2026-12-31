import Angular
namespace Coupled
noncomputable section
open Set
set_option maxHeartbeats 2500000
def reg (x l k : ℝ) (p v : ℝ → ℝ) : Prop :=
  Continuous p ∧ Continuous v ∧ ∀ u ∈ Ioo (-1:ℝ) 1, ∃ d e : ℝ,
  HasDerivAt p d u ∧ HasDerivAt v e u ∧
  x*d = x*((1+x)*k/2)*p u+A x l k u*v u ∧
  s u*e = B x l k u*p u+(4*u-s u*((1+x)*k/2))*v u
variable {x l k u : ℝ} {p v : ℝ → ℝ}

theorem s_pos (hu : u ∈ Ioo (-1:ℝ) 1) : 0 < s u := by
  unfold s
  nlinarith [hu.1,hu.2]

theorem ds (u : ℝ) : HasDerivAt s (-2*u) u := by
  exact (((hasDerivAt_id' u).fun_pow 2).const_sub 1).congr_deriv (by norm_num)

theorem reflect_reg (H : reg x l k p v) :
    reg x l (-k) (fun u => p (-u)) (fun u => -v (-u)) := by
  obtain ⟨hp,hv,h⟩ := H
  refine ⟨by fun_prop, by fun_prop, ?_⟩
  intro u hu
  obtain ⟨d,e,hd,he,hp',hv'⟩ := h (-u) ⟨by linarith [hu.2],by linarith [hu.1]⟩
  have hn := (hasDerivAt_id' u).neg
  refine ⟨d*(-1),-(e*(-1)),hd.comp u hn,(he.comp u hn).neg,?_,?_⟩
  · unfold A at *
    linear_combination -hp'
  · unfold B s at *
    linear_combination hv'

theorem sub_reg {q w : ℝ → ℝ} (H : reg x l k p v) (K : reg x l k q w) (c : ℝ) :
    reg x l k (fun u => p u - c*q u) (fun u => v u - c*w u) := by
  obtain ⟨hp,hv,h⟩ := H
  obtain ⟨hq,hw,g⟩ := K
  refine ⟨by fun_prop,by fun_prop,?_⟩
  intro u hu
  obtain ⟨d,e,hd,he,h1,h2⟩ := h u hu
  obtain ⟨a,b,ha,hb,h3,h4⟩ := g u hu
  refine ⟨_,_,hd.sub (ha.const_mul c),he.sub (hb.const_mul c),?_,?_⟩
  · linear_combination h1 - c*h3
  · linear_combination h2 - c*h4

def en (p v : ℝ → ℝ) (u : ℝ) := p u^2+s u*v u^2

theorem en_deriv (hx : 0 < x) (H : reg x l k p v) (hu : u ∈ Ioo (-1:ℝ) 1) :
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

theorem slope_bound (p v b c n : ℝ) (hu : u ∈ Ioo (-1:ℝ) 1)
    (hn : 2*|b| + 4*(c^2+b^2)+7 ≤ n) :
    0 ≤ n*(p^2+s u*v^2)+(1+u)*(b*(p^2-s u*v^2)+2*(c+b*u)*p*v+6*u*v^2) := by
  have hS := s_pos hu
  have hu1 : 0 < 1+u := by linarith [hu.1]
  have hc : (c+b*u)^2 ≤ 2*(c^2+b^2) := by
    unfold s at hS
    nlinarith [sq_nonneg (c-b*u),mul_nonneg hS.le (sq_nonneg b)]
  have hp : 0 ≤ n+(1+u)*b-(1+u)*(c+b*u)^2 := by
    nlinarith [mul_nonneg hu1.le (show 0 ≤ |b|+b by linarith [neg_le_abs b]),
      mul_nonneg (show 0 ≤ 1-u by linarith [hu.2]) (abs_nonneg b),
      mul_nonneg (show 0 ≤ 1-u by linarith [hu.2]) (sq_nonneg (c+b*u))]
  have hv : 0 ≤ n-7-(1+u)*b := by
    nlinarith [mul_nonneg hu1.le (sub_nonneg.mpr (le_abs_self b)),
      mul_nonneg (show 0 ≤ 1-u by linarith [hu.2]) (abs_nonneg b),sq_nonneg c,sq_nonneg b]
  have hv' : 0 ≤ 7*s u+(1+u)*(6*u-1) := by
    unfold s
    nlinarith [mul_nonneg hu1.le (show 0 ≤ 6-u by linarith [hu.2])]
  linear_combination p^2*hp + (s u*v^2)*hv + v^2*hv' +
    (1+u)*(sq_nonneg ((c+b*u)*p+v))

theorem mono_aux {f : ℝ → ℝ} (hf : Continuous f)
    (h : ∀ u ∈ Ioo (-1:ℝ) 1, ∃ d, HasDerivAt f d u ∧ 0 ≤ d) :
    MonotoneOn f (Icc (-1:ℝ) 1) := by
  apply monotoneOn_of_deriv_nonneg (convex_Icc _ _) hf.continuousOn
  · rw [interior_Icc]
    intro u hu
    obtain ⟨_,hd,_⟩ := h u hu
    exact hd.differentiableAt.differentiableWithinAt
  · rw [interior_Icc]
    intro u hu
    obtain ⟨_,hd,hp⟩ := h u hu
    rwa [hd.deriv]

theorem pole_unique (hx : 0 < x) (H : reg x l k p v) (hn : p 1 = 0) :
    EqOn p (fun _ => 0) (Icc (-1:ℝ) 1) ∧ EqOn v (fun _ => 0) (Icc (-1:ℝ) 1) := by
  obtain ⟨n,hn'⟩ := exists_nat_gt (2*|(1+x)*k| + 4*(((3/2-l)/x+(3/2+l))^2+((1+x)*k)^2)+7)
  let f := fun u => (1+u)^(n+1)*en p v u
  have hp := H.1
  have hv := H.2.1
  have hf : Continuous f := by unfold f en s; fun_prop
  have hm : MonotoneOn f (Icc (-1:ℝ) 1) := by
    apply mono_aux hf
    intro u hu
    refine ⟨_,(((hasDerivAt_id' u).const_add 1).fun_pow (n+1)).fun_mul (en_deriv hx H hu),?_⟩
    have hu1 : 0 < 1+u := by linarith [hu.1]
    have h := slope_bound (p u) (v u) ((1+x)*k) ((3/2-l)/x+(3/2+l)) (↑(n+1:ℕ)) hu
      (by push_cast; linarith)
    simp only [Nat.add_sub_cancel, pow_succ, en, mul_one]
    convert mul_nonneg (pow_nonneg hu1.le n) h using 1
    ring
  have both : ∀ u ∈ Ioo (-1:ℝ) 1, p u = 0 ∧ v u = 0 := by
    intro u hu
    have hh := hm (Ioo_subset_Icc_self hu) (right_mem_Icc.mpr (by norm_num)) hu.2.le
    have hh1 : f 1 = 0 := by simp [f,en,s,hn]
    rw [hh1] at hh
    have hu1 : 0 < 1+u := by linarith [hu.1]
    have hE : en p v u ≤ 0 := nonpos_of_mul_nonpos_right hh (pow_pos hu1 _)
    have hs := s_pos hu
    unfold en at hE
    constructor
    · nlinarith [mul_nonneg hs.le (sq_nonneg (v u))]
    · by_contra he
      nlinarith [mul_pos hs (sq_pos_of_ne_zero he),sq_nonneg (p u)]
  rw [← closure_Ioo (by norm_num : (-1:ℝ) ≠ 1)]
  exact ⟨EqOn.closure (fun _ hu => (both _ hu).1) hp continuous_const,
    EqOn.closure (fun _ hu => (both _ hu).2) hv continuous_const⟩

end
end Coupled
