import Mathlib
noncomputable section
namespace Exterior
set_option autoImplicit false
set_option maxHeartbeats 2400000
open Set MeasureTheory

def M (q : ℝ) := 1/(1+q)^2
def L (q : ℝ) := 1+q/(2*(1+q))
def scale (r : ℝ) := 1000*r^3/12
def F (r q : ℝ) := 2*r*(M q - scale r*q) + (L q*(scale r*q))^2
def cutoff (r : ℝ) := 2/(scale r+4)
def slope (r q : ℝ) :=
  -4*r/(1+q)^3 - 2*scale r*(r-L q*(scale r*q)*(L q+q/(2*(1+q)^2)))

theorem profile_bounds (q : ℝ) (h : 0 ≤ q) (b : q ≤ 1/100) :
    98/100 ≤ M q ∧ M q ≤ 1-19/10*q ∧ 1 ≤ L q ∧ L q ≤ 1+q/2 ∧
    L q+q/(2*(1+q)^2) ≤ 1+q := by
  have P : 0 < 1+q := by linarith
  have Lb : L q ≤ 1+q/2 := by
    unfold L
    gcongr
    nlinarith
  refine ⟨?_,?_,?_,Lb,?_⟩
  · rw [M,le_div_iff₀ (by positivity)]
    nlinarith
  · rw [M,div_le_iff₀ (by positivity)]
    nlinarith [mul_nonneg (show 0 ≤ 1/100-q by linarith) (sq_nonneg q)]
  · unfold L
    exact le_add_of_nonneg_right (by positivity)
  · have t : q/(2*(1+q)^2) ≤ q/2 := by
      gcongr
      nlinarith
    linarith

theorem interval_bounds (r : ℝ) (hr : 2 ≤ r) :
    666 ≤ scale r ∧ 0 < cutoff r ∧ cutoff r ≤ 3/1000 ∧
    scale r*cutoff r = 2-4*cutoff r := by
  have A : 666 ≤ scale r := by
    unfold scale
    linarith [show (2:ℝ)^3 ≤ r^3 by gcongr]
  have B : 0 < scale r+4 := by linarith
  unfold cutoff
  refine ⟨A,by positivity,?_,?_⟩
  · rw [div_le_iff₀ B]
    linarith
  · field_simp
    ring

theorem cap (r q : ℝ) (hr : 2 ≤ r) (hq : q ∈ Icc 0 (cutoff r)) :
    0 ≤ scale r*q ∧ scale r*q ≤ 2-4*q ∧
    0 ≤ L q*(scale r*q) ∧ L q*(scale r*q) ≤ 2-3*q := by
  obtain ⟨A,_,C,D⟩ := interval_bounds r hr
  obtain ⟨P,Q⟩ := hq
  have S : 0 < scale r := by linarith
  have B : scale r*q ≤ 2-4*q := by nlinarith
  obtain ⟨_,_,u,v,_⟩ := profile_bounds q P (by linarith)
  refine ⟨by positivity,B,by positivity,?_⟩
  calc
    _ ≤ (1+q/2)*(2-4*q) := by gcongr
    _ ≤ 2-3*q := by nlinarith

theorem endpoint (r : ℝ) (hr : 2 ≤ r) : F r (cutoff r) < 0 := by
  obtain ⟨_,b,c,d⟩ := interval_bounds r hr
  obtain ⟨_,m,_,_,_⟩ := profile_bounds _ b.le (by linarith)
  obtain ⟨_,_,l,h⟩ := cap r _ hr ⟨b.le,le_rfl⟩
  have e : M (cutoff r) - scale r * cutoff r < 0 := by linarith
  unfold F
  nlinarith [mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hr) e.le]

theorem derivative (r q : ℝ) (hr : 2 ≤ r) (hq : q ∈ Icc 0 (cutoff r)) :
    HasDerivAt (F r) (slope r q) q ∧ slope r q < 0 := by
  obtain ⟨A,_,C,_⟩ := interval_bounds r hr
  obtain ⟨_,_,l,h⟩ := cap r _ hr hq
  obtain ⟨a,b⟩ := hq
  have P : 0 < 1+q := by linarith
  constructor
  · have D := (hasDerivAt_id' q).const_add 1
    have dM : HasDerivAt M (-2/(1+q)^3) q := by
      convert (hasDerivAt_const q (1:ℝ)).div (D.pow 2) (by exact pow_ne_zero 2 P.ne') using 1
      · rfl
      · simp only [Pi.pow_apply]
        field_simp
        ring
    have dL : HasDerivAt L (1/(2*(1+q)^2)) q := by
      convert ((hasDerivAt_id' q).div (D.const_mul 2) (by dsimp; positivity)).const_add 1 using 1
      · rfl
      · field_simp
        ring
    have dX := (hasDerivAt_id' q).const_mul (scale r)
    convert ((dM.sub dX).const_mul (2*r)).add ((dL.mul dX).pow 2) using 1
    · rfl
    · simp only [Pi.mul_apply]
      unfold slope
      ring
  · obtain ⟨_,_,_,_,v⟩ := profile_bounds q a (by linarith)
    have S : 0 < scale r := by linarith
    have t : L q*(scale r*q)*(L q+q/(2*(1+q)^2)) ≤ r := by
      calc
        _ ≤ L q*(scale r*q)*(1+q) := by gcongr
        _ ≤ r := by nlinarith
    unfold slope
    exact sub_neg.mpr (lt_of_lt_of_le (div_neg_of_neg_of_pos (by linarith) (by positivity))
      (mul_nonneg (by positivity) (sub_nonneg.mpr t)))

theorem global_fold (r : ℝ) (hr : 2 ≤ r) :
    ∃ q ∈ Ioo 0 (cutoff r), F r q = 0 ∧ slope r q < 0 ∧
      (∀ u ∈ Icc 0 (cutoff r), F r u = 0 → u=q) ∧
      (∀ u ∈ Ico 0 q, 0 < F r u) := by
  obtain ⟨_,b,_,_⟩ := interval_bounds r hr
  have z : 0 < F r 0 := by norm_num [F,M,L]; linarith
  have t := endpoint r hr
  have C : ContinuousOn (F r) (Icc 0 (cutoff r)) :=
    fun u hu => (derivative r u hr hu).1.continuousAt.continuousWithinAt
  have H : StrictAntiOn (F r) (Icc 0 (cutoff r)) := by
    apply strictAntiOn_of_hasDerivWithinAt_neg (convex_Icc _ _) C (f' := slope r)
    · intro u hu
      exact (derivative r u hr (interior_subset hu)).1.hasDerivWithinAt
    · intro u hu
      exact (derivative r u hr (interior_subset hu)).2
  obtain ⟨q,hq,E⟩ := intermediate_value_Icc' b.le C (show (0:ℝ) ∈ Icc _ _ from ⟨t.le,z.le⟩)
  have w : 0 < q := lt_of_le_of_ne hq.1 (by intro a; rw [← a] at E; rw [E] at z; exact lt_irrefl _ z)
  have v : q < cutoff r := lt_of_le_of_ne hq.2 (by intro a; rw [← a,E] at t; exact lt_irrefl _ t)
  refine ⟨q,⟨w,v⟩,E,(derivative r q hr hq).2,fun u hu e => H.injOn hu hq (e.trans E.symm),?_⟩
  intro u hu
  rw [← E]
  exact H ⟨hu.1,hu.2.le.trans hq.2⟩ hq hu.2

theorem mass_decay (q x : ℝ) (a : 0 ≤ q) (b : q ≤ 1/100)
    (u : 0 ≤ x) (v : x ≤ 2) :
    0 ≤ 1-(M q+q*x/(2*(1+q))) ∧ 1-(M q+q*x/(2*(1+q))) ≤ 2*q := by
  obtain ⟨_,m,_,_,_⟩ := profile_bounds q a b
  have s : 0 < 1+q := by linarith
  have t : q*x/(2*(1+q)) ≤ q := by
    rw [div_le_iff₀ (by positivity)]
    nlinarith
  have w : 1-2*q ≤ M q := by
    rw [M,le_div_iff₀ (by positivity)]
    nlinarith [show 0 ≤ q^3 by positivity]
  constructor <;> linarith [show 0 ≤ q*x/(2*(1+q)) by positivity]

theorem no_unbounded_leaf (p r : ℝ) (a : 0 < p) (hr : 2 ≤ r)
    (b : p/1000 ∈ Icc 0 (cutoff r)) : r^3 ≤ 24/p := by
  have t := (cap r _ hr b).2.1
  unfold scale at t
  rw [le_div_iff₀ a]
  linarith

end Exterior
