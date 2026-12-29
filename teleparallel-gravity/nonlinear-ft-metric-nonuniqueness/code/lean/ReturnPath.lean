import Turn
import Joined

noncomputable section
namespace ReturnPath
set_option autoImplicit false
set_option maxHeartbeats 1300000
open Exterior Front Joined Set Filter Topology

structure Leaf where
  p : ℝ
  R : ℝ
  pos : 0 < p
  radius : 2 ≤ R
  capq : p/1000 ∈ Icc 0 (cutoff R)
  root : F R (p/1000) = 0

def a (l : Leaf) := d l.p^2*l.R^5/(2*M (l.p/1000))
def A (l : Leaf) :=
  d l.p*y l.p*l.R^6*Real.sqrt l.R / (Real.sqrt (2*M (l.p/1000)))^3
def b (l : Leaf) := 1/(1000*l.p*Real.log (4/l.p)^2)
def E (l : Leaf) := b l-2*A l*(∫ v in (0:ℝ)..1, Turn.weight (a l) v)/3
def B (l : Leaf) (r : ℝ) := 2*E l-(b l+integral l.p (Real.sqrt r))

theorem leaf_at (R : ℝ) (h : 2 ≤ R) : ∃ l : Leaf, l.R = R := by
  obtain ⟨q,hq,e,_⟩ := global_fold R h
  have P := hq.1
  refine ⟨⟨1000*q,R,by positivity,h,?_,?_⟩,rfl⟩
  · rw [mul_div_cancel_left₀ _ (by norm_num : (1000:ℝ) ≠ 0)]
    exact ⟨hq.1.le,hq.2.le⟩
  · simpa using e

theorem numbers (l : Leaf) :
    l.p ≤ 3 ∧ 98/100 ≤ M (l.p/1000) ∧ M (l.p/1000) ≤ 1 ∧
    11 ≤ l.p*l.R^3 ∧ a l ∈ Icc 0 (11/10) := by
  have h := l.radius
  have P := l.pos
  have Q := l.capq
  have D := l.root
  have hi := (interval_bounds l.R h).2.2.1
  obtain ⟨m,n,_,_,_⟩ := profile_bounds _ Q.1 (by linarith [Q.2])
  obtain ⟨_,_,u,v⟩ := cap l.R _ h Q
  have C : d l.p*l.R^3 = L (l.p/1000)*(scale l.R*(l.p/1000)) := by unfold d scale; ring
  have R : 0 < l.R := by linarith
  have Z : 0 < M (l.p/1000) := by linarith
  have k : M (l.p/1000) ≤ scale l.R*(l.p/1000) := by
    unfold F at D
    nlinarith [sq_nonneg (L (l.p/1000)*(scale l.R*(l.p/1000)))]
  unfold scale at k
  refine ⟨by linarith [Q.2],m,by linarith,by linarith,by unfold a; positivity,?_⟩
  have H : (d l.p*l.R^3)^2 ≤ 4 := by rw [C]; nlinarith
  rw [a,div_le_iff₀ (by positivity)]
  apply le_of_mul_le_mul_left _ R
  nlinarith [mul_le_mul_of_nonneg_left m R.le]

theorem scale_lower (l : Leaf) : Real.sqrt l.R/4 ≤ l.p*A l := by
  obtain ⟨_,m,n,x,_⟩ := numbers l
  have h := l.radius
  have R : 0 < l.R := by linarith
  have P := l.pos
  have Z : 0 < M (l.p/1000) := by linarith
  have S := Real.sqrt_pos.mpr (show 0 < 2*M (l.p/1000) by positivity)
  have D : Real.sqrt (2*M (l.p/1000))^3 ≤ 3 := by
    have H := Real.sq_sqrt (show 0 ≤ 2*M (l.p/1000) by positivity)
    have V : Real.sqrt (2*M (l.p/1000)) ≤ 3/2 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_left (show Real.sqrt (2*M (l.p/1000))^2 ≤ 2 by linarith) S.le]
  have F : l.p/12 ≤ d l.p := by
    unfold d L
    nlinarith [show 0 ≤ l.p*(l.p/1000/(2*(1+l.p/1000))) by positivity]
  have Y : 1/12 ≤ y l.p := by unfold y; linarith [show 0 ≤ 2*(l.p/1000)/(1+l.p/1000) by positivity]
  have T : 3/4 ≤ l.p * (d l.p * y l.p) * l.R^6 := by
    calc
      _ ≤ l.p * (l.p/12 * (1/12)) * l.R^6 := by nlinarith [show 11^2 ≤ (l.p*l.R^3)^2 by gcongr]
      _ ≤ _ := by gcongr; linarith
  unfold A
  rw [← mul_div_assoc,le_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right T (Real.sqrt_nonneg l.R),
    mul_le_mul_of_nonneg_right D (Real.sqrt_nonneg l.R)]

theorem signed_lapse (l : Leaf) (r : ℝ) :
    l.p*E l < -Real.sqrt l.R/8 ∧ B l r < 0 := by
  obtain ⟨u,_,_,_,ha⟩ := numbers l
  have P := l.pos
  have t : 1/4 ≤ Real.log (4/l.p) := by
    rw [show 4/l.p = (l.p/4)⁻¹ by ring,Real.log_inv]
    linarith [Real.log_le_sub_one_of_pos (show 0 < l.p/4 by positivity)]
  have t' : 0 < Real.log (4/l.p) := by linarith
  have z : l.p*b l ≤ 16/1000 := by
    rw [b,← mul_div_assoc,div_le_iff₀ (by positivity)]
    nlinarith [mul_le_mul_of_nonneg_left (show (1/4:ℝ)^2 ≤ Real.log (4/l.p)^2 by gcongr) P.le]
  have i : 0 ≤ integral l.p (Real.sqrt r) := by
    apply intervalIntegral.integral_nonneg (Real.sqrt_nonneg _)
    intro x _
    unfold integrand y d L
    positivity
  have w : 0 < b l := by unfold b; positivity
  apply Turn.return_sign _ _ _ _ _ _ P _ (scale_lower l) z (Turn.finite_part _ ha) (add_pos_of_pos_of_nonneg w i)
  exact Real.one_le_sqrt.mpr (by linarith [l.radius])

theorem profile (l : Leaf) (x : ℝ) :
    H l.p (l.R*x) = 2*M (l.p/1000)*(1-(1+a l)*x^3+a l*x^5) := by
  have m := (numbers l).2.1
  have Z : 0 < M (l.p/1000) := by linarith
  have H0 : H l.p l.R = 0 := by
    have Q := F_formula l.p l.R
    rw [l.root] at Q
    exact (mul_eq_zero.mp Q).resolve_left (by linarith [l.radius])
  unfold H at H0
  unfold H a
  field_simp
  ring_nf at H0 ⊢
  linear_combination 6*x^3*H0

theorem regular (l : Leaf) (r : ℝ) (hr : 2 ≤ r) (below : r < l.R) :
    ∀ x ∈ Icc 0 (Real.sqrt r), 0 < H l.p (x^2) := by
  obtain ⟨_,m,_,_,ha⟩ := numbers l
  have R : 0 < l.R := by linarith
  intro u hu
  have k := pow_le_pow_left₀ hu.1 hu.2 2
  rw [Real.sq_sqrt (by linarith : 0 ≤ r)] at k
  have j := Turn.first_root (a l) (u^2/l.R) ha
    ⟨by positivity, (div_lt_one R).mpr (by linarith)⟩
  have h := profile l (u^2/l.R)
  rw [mul_div_cancel₀ _ R.ne'] at h
  rw [h]
  exact mul_pos (by linarith) j.1

theorem reflected (l : Leaf) (r : ℝ) (hr : 2 ≤ r) (below : r < l.R) :
    ∃ D : Data, D.p = l.p ∧ D.r = r ∧ D.A = B l ∧ 0 < D.J ∧ D.A r < 0 ∧
      Warped.Solved (chart D) ∧ 0 < Warped.ricciSquare (chart D) ∧
      D.v = 1 / B l r := by
  have p := l.pos
  have R : 0 < r := by linarith
  have T := regular l r hr below
  have h : 0 < H l.p r := by simpa [Real.sq_sqrt R.le] using T _ ⟨Real.sqrt_nonneg _,le_rfl⟩
  have j : 0 < -rad l.p r := by unfold rad; rw [neg_neg]; positivity
  have yb := (signed_lapse l r).2
  have N := yb.ne
  have S : (-rad l.p r)^2 = r*H l.p r := by
    unfold rad
    rw [neg_neg,Real.sq_sqrt (by positivity)]
  have DL : HasDerivAt (B l) (B l r * (-r*boost l.p r*rate l.p r (1/B l r)/(-rad l.p r)^3)) r := by
    have G := ((radial_integral l.p r R T).const_add (b l)).const_sub (2*E l)
    convert G using 1
    · rfl
    unfold boost rate
    field_simp
  let D : Data := ⟨l.p,r,-rad l.p r,1/B l r,B l,fun x => l.p+x/B l r,p.le,R,j.ne',N,S,
    by simp,((hasDerivAt_id' (0:ℝ)).div_const (B l r)).const_add l.p,DL⟩
  have V := joined D
  exact ⟨D,rfl,rfl,rfl,j,yb,V.1,V.2.2.2.2 p, rfl⟩

theorem uniform_mass (r p : ℝ) (hr : 2 ≤ r) (h : p/1000 ∈ Icc 0 (cutoff r)) :
    0 ≤ 1-mass p r ∧ 1-mass p r ≤ 48/(1000*r^3) := by
  obtain ⟨K,_,q,_⟩ := interval_bounds _ hr
  obtain ⟨X,Y,_⟩ := cap _ _ hr h
  have P := h.1
  have R : 0 < r := by linarith
  have m := mass_decay (p/1000) (scale r*(p/1000)) P (by linarith [h.2]) X (by linarith)
  have e : mass p r = M (p/1000)+(p/1000)*(scale r*(p/1000))/(2*(1+p/1000)) := by
    unfold mass phi scale
    have z : 0 < 1+p/1000 := by linarith
    field_simp
    ring
  rw [e]
  refine ⟨m.1,le_trans m.2 ?_⟩
  rw [le_div_iff₀ (by positivity)]
  unfold scale at Y
  linarith

theorem af_mass (p : ℝ → ℝ) (hp : ∀ r, 2 ≤ r → p r/1000 ∈ Icc 0 (cutoff r)) :
    Tendsto (fun r => mass (p r) r) atTop (𝓝 1) := by
  have D : Tendsto (fun r : ℝ => 1000*r^3) atTop atTop :=
    (tendsto_pow_atTop (by decide : (3:ℕ) ≠ 0)).const_mul_atTop (by norm_num)
  have W := D.const_div_atTop (48:ℝ)
  have F : Tendsto (fun r : ℝ => 1-48/(1000*r^3)) atTop (𝓝 1) := by
    simpa using (tendsto_const_nhds (x := (1:ℝ))).sub W
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' F tendsto_const_nhds ?_ ?_
  · filter_upwards [eventually_ge_atTop (2:ℝ)] with r hr
    linarith [(uniform_mass r _ hr (hp r hr)).2]
  · filter_upwards [eventually_ge_atTop (2:ℝ)] with r hr
    linarith [(uniform_mass r _ hr (hp r hr)).1]

theorem both_sheets (R : ℝ) (h : 2 < R) :
    ∃ l : Leaf, l.R = R ∧
    (∀ s : ℝ, P s < l.p → ∃ w : Regular s R,
      Realized (outgoing s R (by linarith) w) s) ∧
    (∀ r : ℝ, 2 ≤ r → r < R →
      ∃ D : Data, D.p = l.p ∧ D.r = r ∧ D.A = B l ∧ 0 < D.J ∧ D.A r < 0 ∧
      Warped.Solved (chart D) ∧ 0 < Warped.ricciSquare (chart D) ∧
      D.v = 1 / B l r) := by
  obtain ⟨l,rfl⟩ := leaf_at R h.le
  obtain ⟨a,_,_,_,uniq,_⟩ := global_fold l.R h.le
  have z := uniq _ l.capq l.root
  obtain ⟨u,hu,eu,_,Q⟩ := full_branch l.R h.le
  have w := uniq _ ⟨hu.1.le,hu.2.le⟩ eu
  exact ⟨l,rfl,fun s hs => Q s (by linarith), reflected l⟩

end ReturnPath
