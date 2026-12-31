import NullBarrier
noncomputable section
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_cutoffRadius {L B : ℝ} (h : L^2*(3/4+2*B^2) = 3) :
    B^2*L^2 ≤ 1 := by
  linarith [sq_nonneg L]
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_massUpper {m E : ℝ → ℝ} {R C : ℝ} (hR : 0 ≤ R) (center : m 0 = 0)
    (h : ∀ t ∈ Icc 0 R, HasDerivAt m (t^2*E t/2) t) (cap : ∀ t ∈ Icc 0 R, E t ≤ C) :
    m R ≤ C*R^3/7 := by
  let f : ℝ → ℝ := fun t => m t - C*t^3/6
  have hd : ∀ t ∈ Icc 0 R, HasDerivAt f (t^2*(E t-C)/2) t := by
    intro t ht
    refine ((h t ht).fun_sub ((((hasDerivAt_id' t).fun_pow 3).const_mul C).div_const 6)).congr_deriv ?_
    norm_num
    ring
  have ha : AntitoneOn f (Icc 0 R) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc _ _)
      (f' := fun t => t^2*(E t-C)/2)
    · intro t ht
      exact (hd t ht).continuousAt.continuousWithinAt
    · intro t ht
      exact (hd t (interior_subset ht)).hasDerivWithinAt
    · intro t ht
      exact div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos
        (sq_nonneg _) (sub_nonpos.mpr (cap t (interior_subset ht)))) (by norm_num)
  have he := ha (left_mem_Icc.mpr hR) (right_mem_Icc.mpr hR) hR
  simp [f,center] at he
  linarith
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_firstMarginal {R C M : ℝ} (hr : 0 < R)
    (hm : M ≤ C*R^3/6) (h : R ≤ 2*M) : 4 ≤ C*R^2 := by
  apply le_of_mul_le_mul_left _ hr
  linarith
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_redshiftEquation {z : ℝ → ℝ} {r dz V p d : ℝ}
    (hz : HasDerivAt z dz r)
    (hm : HasDerivAt (fun t => t/2*(1-(z t)^2)) (r^2/2*(V+p^2/2+(z r)^2*d^2/2)) r) :
    (z r)^2+r^2*V-1+r^2*(z r)^2*d^2/2 ≥ 2*r*(z r)*(-dz) := by
  have he := hm.unique (((hasDerivAt_id' r).div_const 2).fun_mul
    ((hz.fun_pow 2).const_sub 1))
  norm_num at he
  linarith [sq_nonneg (r*p)]
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_redshiftDrop {r z dz V d : ℝ} (hr : 3/2 ≤ r) (hz : 0 < z) (hV : 147/256 ≤ V)
    (h : z^2+r^2*V-1+r^2*z^2*d^2/2 ≤ 2*r*z*(-dz)) :
    4*|d|/8 ≤ -dz := by
  have hp : 0 < r := by linarith
  have hv : 299/1024 ≤ r^2*V-1 := by
    have h₁ : 9/4 ≤ r^2 := by nlinarith
    linarith [mul_le_mul_of_nonneg_left hV (sq_nonneg r)]
  apply le_of_mul_le_mul_left _ (show 0 < 2*r*z by positivity)
  have hs := sq_nonneg (r*z*|d|-3/4)
  have hi : (r*z*|d|)^2 = r^2*z^2*d^2 := by rw [mul_pow,mul_pow,sq_abs]
  linarith only [sq_nonneg z, hv, h, hs, hi]
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_plateauWidth : (9:ℝ)/3 < √(3/2)*log 10 := by
  have hs : (1.22:ℝ) < √(3/2) := by
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3/2), Real.sqrt_nonneg (3/2)]
  have he : log (3:ℝ) * 2 < log 10 := by
    have h := Real.log_lt_log (by norm_num : (0:ℝ) < 3*3) (by norm_num : (3:ℝ)*3 < 10)
    rw [Real.log_mul (by norm_num) (by norm_num)] at h
    linarith
  nlinarith [Real.log_three_gt_d9]
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_plateauBarrier {z dz Φ d V p : ℝ → ℝ} (hab : a ≤ b) (ha : 3/2 ≤ a)
    (h₀ : z a ≤ 1) (h₁ : 0 ≤ z b)
    (cz : ContinuousOn z (Icc a b)) (cf : ContinuousOn Φ (Icc a b))
    (hz : ∀ t ∈ Ioo a b, 0 < z t) (hV : ∀ t ∈ Ioo a b, 147/256 ≤ V t)
    (hd : ∀ t ∈ Ioo a b, HasDerivAt Φ (d t) t)
    (he : ∀ t ∈ Ioo a b, HasDerivAt z (dz t) t)
    (hm : ∀ t ∈ Ioo a b, HasDerivAt (fun r => r/2*(1-(z r)^2))
      (t^2/2*(V t+(p t)^2/2+(z t)^2*(d t)^2/2)) t) :
    Φ a-Φ b < √(3/2)*log 2 := by
  have h : AntitoneOn (fun t => z t-3*Φ t/8) (Icc a b) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc _ _)
      (f' := fun t => dz t-3*d t/8)
    · exact cz.sub ((continuousOn_const.mul cf).div_const _)
    · rw [interior_Icc]
      intro t ht
      exact ((he t ht).fun_sub (((hd t ht).const_mul 3).div_const 8)).hasDerivWithinAt
    · rw [interior_Icc]
      intro t ht
      have hh := redshiftDrop (ha.trans ht.1.le) (hz t ht) (hV t ht)
        (redshiftEquation (he t ht) (hm t ht))
      linarith [neg_le_abs (d t)]
  have he := h (left_mem_Icc.mpr hab) (right_mem_Icc.mpr hab) hab
  linarith [plateauWidth]
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_exteriorPoint {u b v w : ℝ} (a : ℝ) (hu : 1 < u) (hb : b < 1)
    (hw : u*(u-b)*v^2/2 ≤ w) :
    a^2*(-w/(2*√(1-b))) - a*v + 1/(2*u*√(u-1)) ≤ 0 := by
  have hu' : 0 < u := by linarith
  have hf : 0 < √(1-b) := sqrt_pos.mpr (by linarith)
  have hg : 0 < √(u-1) := sqrt_pos.mpr (by linarith)
  have hs : 2*√(u-1)*√(1-b) ≤ u-b := by
    nlinarith only [Real.sq_sqrt (sub_nonneg.mpr hu.le), Real.sq_sqrt (sub_nonneg.mpr hb.le),
      sq_nonneg (√(u-1) - √(1-b))]
  have hn : u*√(u-1)*√(1-b)*v^2 ≤ w := by
    linarith only [hw, mul_le_mul_of_nonneg_left hs (show 0 ≤ u*v^2 by positivity)]
  have he : a^2*(-w/(2*√(1-b))) ≤ -a^2*u*√(u-1)*v^2/2 := by
    rw [← mul_div_assoc, div_le_div_iff₀ (by positivity) (by norm_num : (0:ℝ) < 2)]
    linarith only [mul_le_mul_of_nonneg_left hn (sq_nonneg a)]
  have hj : -a^2*u*√(u-1)*v^2/2 - a*v ≤ 1/(2*u*√(u-1)) := by
    rw [le_div_iff₀ (by positivity)]
    linarith only [sq_nonneg (a*u*√(u-1)*v+1)]
  linarith
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_exteriorMono (a : ℝ) (s : Exterior m Φ d D)
    (small : ∀ r ∈ Ici 1, m r < 1) :
    MonotoneOn (boundFn a m Φ) (Ici 1) := by
  apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici _)
    (f' := fun r => a^2*(-D r/(2*√(1-m r))) -
        a*d r - 1/(2*r*√(r-1)))
  · intro r hr
    have h₁ := (s.mass r hr).continuousAt
    have h₂ := (s.field r hr).continuousAt
    exact (((continuousAt_const.mul (continuousAt_const.sub h₁).sqrt).sub
      (continuousAt_const.mul h₂)).sub (continuous_arctan.continuousAt.comp (continuousAt_id.sub continuousAt_const).sqrt)).continuousWithinAt
  · intro r hr
    rw [interior_Ici] at hr
    have hr1 : 1 < r := hr
    have hb : 1 - m r ≠ 0 := sub_ne_zero.mpr (small r hr1.le).ne'
    have h₁ := ((s.mass r hr1.le).const_sub 1).sqrt hb
    have h₂ := (((hasDerivAt_id' r).sub_const 1).sqrt (sub_ne_zero.mpr hr1.ne')).arctan
    have h₃ : HasDerivAt (fun u => arctan √(u-1)) (1/(2*r*√(r-1))) r := by
      refine h₂.congr_deriv ?_
      rw [Real.sq_sqrt (sub_nonneg.mpr hr1.le)]
      rw [show 1+(r-1) = r by ring]
      ring
    exact (((h₁.const_mul (a^2)).fun_sub
      ((s.field r hr1.le).const_mul a)).fun_sub h₃).hasDerivWithinAt
  · intro r hr
    rw [interior_Ici] at hr
    exact exteriorPoint a hr (small r (le_of_lt hr))
      (s.cost r (le_of_lt hr))
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_exteriorQuadratic (a : ℝ) (s : Exterior m Φ d D)
    (small : ∀ r ∈ Ici 1, m r < 1) :
    a*Φ 1 ≤ a^2 + π/3 := by
  have hm := exteriorMono a s small
  have ht : Tendsto (fun r => (0:ℝ)-a*Φ r - π/2) atTop (𝓝 ((0:ℝ)-a*0-π/2)) :=
    (tendsto_const_nhds.sub (s.decay.const_mul a)).sub_const _
  have hb : (0:ℝ)-a*0-π/2 ≤ boundFn a m Φ 1 := by
    apply le_of_tendsto ht
    filter_upwards [Ici_mem_atTop (1:ℝ)] with r hr
    apply le_trans _ (hm (show (1:ℝ) ∈ Ici 1 from le_rfl) hr hr)
    unfold boundFn
    have hc := mul_nonneg (sq_nonneg a) (Real.sqrt_nonneg (1-m r))
    linarith only [arctan_lt_pi_div_two (√(r-1)),hc]
  have hs : √(1-m 1) ≤ 1 :=
    (Real.sqrt_le_sqrt (show 1-m 1 ≤ 1 by linarith [s.start])).trans_eq Real.sqrt_one
  simp [boundFn] at hb
  linarith only [hb,mul_le_mul_of_nonneg_left hs (sq_nonneg a)]
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_exteriorBound (s : Exterior m Φ d D) (small : ∀ r ∈ Ici 1, m r < 1) :
    (Φ 1)^2 ≤ π := by
  linarith [exteriorQuadratic (Φ 1/2) s small]
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_exteriorLimit {R : ℝ} (hc : ContinuousAt Φ R)
    (bounds : ∀ r > R, ∃ m ψ d D, Exterior m ψ d D ∧ (∀ t ∈ Ici 1, m t < 1) ∧ ψ 1 = Φ r) :
    (Φ R)^2 ≤ π := by
  apply le_of_tendsto ((hc.pow 2).continuousWithinAt (s := Ioi R))
  filter_upwards [self_mem_nhdsWithin] with r hr
  obtain ⟨m,ψ,d,D,s,hs,h⟩ := bounds r hr
  change (Φ r)^2 ≤ 2*π
  rw [← h]
  exact exteriorBound s hs
end Seed
