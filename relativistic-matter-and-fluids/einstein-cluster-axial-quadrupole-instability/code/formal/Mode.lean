import Mathlib

/-! Independent complex zero test by a Cauchy estimate and a contraction. -/
namespace ModeAux
noncomputable section
open Metric Set Filter Topology
open scoped NNReal
set_option maxHeartbeats 800000

def R : ℝ := 1/10^6
def d : ℝ := 1/10^22
def r : ℝ := 1/10^25
def slope (f : ℂ → ℂ) (c h : ℂ) := (f (c+h)-f c)/h

theorem curvature (f : ℂ → ℂ) (c : ℂ)
    (hf : DifferentiableOn ℂ f (ball c R))
    (hM : ∀ z ∈ ball c R, ‖f z‖ ≤ 10^10) :
    ∀ x ∈ closedBall c d, ‖deriv (deriv f) x‖ ≤ 3*10^22 := by
  intro x hx
  let ρ : ℝ := 9/10^7
  have h : closedBall x ρ ⊆ ball c R := by
    apply closedBall_subset_ball'
    apply lt_of_le_of_lt (add_le_add_right (mem_closedBall.mp hx) ρ)
    norm_num [R,d,ρ]
  have h₂ := Complex.norm_iteratedDeriv_le_of_forall_mem_sphere_norm_le
    2 (show 0 < ρ by unfold ρ; positivity) (hf.diffContOnCl_ball h)
    (fun z hz => hM z (h (sphere_subset_closedBall hz)))
  rw [show 2 = 1+1 from rfl, iteratedDeriv_succ, iteratedDeriv_one] at h₂
  apply h₂.trans
  norm_num [ρ, Nat.factorial]

theorem derivative_window (f : ℂ → ℂ) (c h : ℂ) (hh : ‖h‖ = d)
    (hf : DifferentiableOn ℂ f (ball c R))
    (hM : ∀ z ∈ ball c R, ‖f z‖ ≤ 10^10) :
    ∀ x ∈ closedBall c r, ‖deriv f x-slope f c h‖ ≤ 5 := by
  intro x hx
  have hd : 0 < d := by norm_num [d]
  have hs : closedBall c d ⊆ ball c R := closedBall_subset_ball (by norm_num [d,R])
  have hr : r ≤ d := by norm_num [r,d]
  have h₁ (y : ℂ) (hy : y ∈ closedBall c d) : DifferentiableAt ℂ f y :=
    hf.differentiableAt (isOpen_ball.mem_nhds (hs hy))
  have h₂ (y : ℂ) (hy : y ∈ closedBall c d) : DifferentiableAt ℂ (deriv f) y :=
    (hf.deriv isOpen_ball).differentiableAt (isOpen_ball.mem_nhds (hs hy))
  have hb (y : ℂ) (hy : y ∈ closedBall c d) : ‖deriv f x - deriv f y‖ ≤ 5 := by
    have hu := (convex_closedBall c d).norm_image_sub_le_of_norm_deriv_le
      h₂ (curvature f c hf hM) hy (closedBall_subset_closedBall hr hx)
    apply hu.trans
    have hh' : ‖x-y‖ ≤ r+d := by
      rw [← dist_eq_norm]
      exact (dist_triangle_right x y c).trans
        (add_le_add (mem_closedBall.mp hx) (mem_closedBall.mp hy))
    apply le_trans (mul_le_mul_of_nonneg_left hh' (by norm_num : (0:ℝ) ≤ 3*10^22))
    norm_num [r,d]
  have hm (y : ℂ) (hy : y ∈ closedBall c d) :
      HasDerivWithinAt (fun z => deriv f x * z - f z)
        (deriv f x - deriv f y) (closedBall c d) y := by
    simpa only [mul_one] using (((hasDerivAt_id' y).const_mul (deriv f x)).fun_sub
      (h₁ y hy).hasDerivAt).hasDerivWithinAt (s := closedBall c d)
  have hc : c+h ∈ closedBall c d := by rw [mem_closedBall, dist_self_add_left, hh]
  have hv := (convex_closedBall c d).norm_image_sub_le_of_norm_hasDerivWithin_le
    (f' := fun y => deriv f x - deriv f y) hm hb (mem_closedBall_self hd.le) hc
  have hp : h ≠ 0 := norm_ne_zero_iff.mp (hh.trans_ne hd.ne')
  rw [add_sub_cancel_left] at hv
  rw [show deriv f x-slope f c h =
      (deriv f x*(c+h)-f (c+h)-(deriv f x*c-f c))/h by unfold slope; field_simp; ring,
    norm_div, div_le_iff₀ (norm_pos_iff.mpr hp)]
  exact hv

theorem contraction (g : ℂ → ℂ) (c : ℂ) (s : ℝ) (hs : 0 < s)
    (hb : dist (g c) c < s/2)
    (hl : ∀ x ∈ closedBall c s, ∀ y ∈ closedBall c s,
      dist (g x) (g y) ≤ (1/2)*dist x y) :
    ∃ x ∈ ball c s, g x = x ∧ ∀ y ∈ closedBall c s, g y = y → y = x := by
  have hc : c ∈ closedBall c s := mem_closedBall_self hs.le
  have hi : MapsTo g (closedBall c s) (ball c s) := by
    intro x hx
    apply mem_ball.mpr
    apply (dist_triangle (g x) (g c) c).trans_lt
    linarith [hl x hx c hc, mem_closedBall.mp hx]
  have ht := hi.mono_right ball_subset_closedBall
  have hK : ContractingWith (1/2 : ℝ≥0) (ht.restrict g _ _) := by
    refine ⟨by norm_num, LipschitzWith.of_dist_le_mul ?_⟩
    intro x y
    simp only [NNReal.coe_div, NNReal.coe_one, NNReal.coe_ofNat]
    exact hl x x.property y y.property
  obtain ⟨x,hx,hgx,_⟩ := ContractingWith.exists_fixedPoint' isClosed_closedBall.isComplete
    ht hK hc (edist_ne_top _ _)
  have hfx : g x = x := hgx
  refine ⟨x, hfx ▸ hi hx, hfx, ?_⟩
  intro y hy he
  have h := hl y hy x hx
  rw [hfx,he] at h
  exact dist_eq_zero.mp (by linarith [dist_nonneg (x := y) (y := x)])

theorem simple_zero (f : ℂ → ℂ) (c m : ℂ)
    (hf : ∀ z ∈ closedBall c r, DifferentiableAt ℂ f z)
    (hm : 46000 ≤ ‖m‖) (hc : ‖f c‖ ≤ 1/10^31)
    (hd : ∀ z ∈ closedBall c r, ‖deriv f z-m‖ ≤ 5) :
    ∃ x ∈ ball c r, f x = 0 ∧ deriv f x ≠ 0 ∧
      ∀ y ∈ closedBall c r, f y = 0 → y = x := by
  let g := fun z => z-f z/m
  have hmp : 0 < ‖m‖ := by linarith
  have hn := norm_pos_iff.mp hmp
  have hb : dist (g c) c < r/2 := by
    rw [dist_eq_norm, show g c-c = -(f c/m) by unfold g; ring, norm_neg, norm_div,
      div_lt_iff₀ hmp]
    unfold r
    linarith
  have h₁ (z : ℂ) (hz : z ∈ closedBall c r) :
      HasDerivWithinAt g (1-deriv f z/m) (closedBall c r) z :=
    ((hasDerivAt_id' z).fun_sub ((hf z hz).hasDerivAt.div_const m)).hasDerivWithinAt
  have h₂ (z : ℂ) (hz : z ∈ closedBall c r) : ‖1-deriv f z/m‖ ≤ 1/2 := by
    rw [show 1-deriv f z/m = (m-deriv f z)/m by field_simp, norm_div,
      norm_sub_rev, div_le_iff₀ hmp]
    linarith [hd z hz]
  have hl (x : ℂ) (hx : x ∈ closedBall c r) (y : ℂ) (hy : y ∈ closedBall c r) :
      dist (g x) (g y) ≤ (1/2)*dist x y := by
    rw [dist_eq_norm, dist_eq_norm]
    exact (convex_closedBall c r).norm_image_sub_le_of_norm_hasDerivWithin_le
      (f' := fun z => 1-deriv f z/m) h₁ h₂ hy hx
  obtain ⟨x,hx,he,hu⟩ := contraction g c r (by norm_num [r]) hb hl
  have hz (x : ℂ) : g x = x ↔ f x = 0 := by
    simp [g, sub_eq_self, div_eq_zero_iff, hn]
  refine ⟨x,hx,(hz x).mp he,?_,fun y hy hf₀ => hu y hy ((hz y).mpr hf₀)⟩
  intro hv
  have h := hd x (ball_subset_closedBall hx)
  rw [hv, zero_sub, norm_neg] at h
  linarith

theorem mode_test (f : ℂ → ℂ) (c h : ℂ) (hh : ‖h‖ = d)
    (hf : DifferentiableOn ℂ f (ball c R))
    (hM : ∀ z ∈ ball c R, ‖f z‖ ≤ 10^10)
    (hm : 46000 ≤ ‖slope f c h‖) (hc : ‖f c‖ ≤ 1/10^31) :
    ∃ x ∈ ball c r, f x = 0 ∧ deriv f x ≠ 0 ∧
      ∀ y ∈ closedBall c r, f y = 0 → y = x := by
  have hs : closedBall c r ⊆ ball c R := closedBall_subset_ball (by norm_num [r,R])
  exact simple_zero f c _ (fun z hz => hf.differentiableAt (isOpen_ball.mem_nhds (hs hz)))
    hm hc (derivative_window f c h hh hf hM)

end
end ModeAux
