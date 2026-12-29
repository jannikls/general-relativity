import Reflection
import Junction

noncomputable section
namespace Joint
set_option autoImplicit false
set_option maxHeartbeats 1500000
open Exterior Front Set Filter Topology ReturnPath Turn MeasureTheory Reflection
open scoped ContDiff

abbrev Base := ℝ × ℝ
def span : Set Base := Iio (6/5) ×ˢ Ioo (-6/5) (6/5)

theorem safe (b v : ℝ) (hb : b < 6/5) (hv : v ∈ Ioo (-6/5:ℝ) (6/5)) :
    0 < t b v ∧ 0 < u v := by
  have zz : -1 < z v := by unfold z; nlinarith [hv.1,hv.2]
  have z1 : z v ≤ 1 := by unfold z; nlinarith
  have x0 : 0 ≤ x v := sq_nonneg _
  have x1 : x v ≤ 1 := by unfold x; nlinarith
  have P : 0 ≤ g (x v) := by unfold g; positivity
  have Q : g (x v) ≤ 2/3 := by
    rw [g,div_le_iff₀ (by positivity)]
    nlinarith [mul_nonneg (sub_nonneg.mpr x1)
      (show 0 ≤ 2+4*x v+6*x v^2+3*x v^3 by positivity)]
  exact ⟨by unfold t; nlinarith,by unfold u; exact mul_pos (by linarith) (by positivity)⟩

theorem smooth_g : ContDiff ℝ ∞ g ∧ ContDiff ℝ ∞ gp := by
  constructor
  · unfold g
    fun_prop (disch := intro v; nlinarith [sq_nonneg (v+1/2)])
  · unfold gp
    fun_prop (disch := intro v; exact pow_ne_zero 2 (show 1+v+v^2 ≠ 0 by nlinarith [sq_nonneg (v+1/2)]))

theorem smooth_elements :
    ContDiff ℝ ∞ z ∧ ContDiff ℝ ∞ x ∧ ContDiff ℝ ∞ u ∧
    ContDiff ℝ ∞ (fun w : Base => t w.1 w.2) := by
  have G := smooth_g.1
  unfold t u x z
  exact ⟨by fun_prop,by fun_prop,by fun_prop,by fun_prop⟩

theorem smooth_weight (w : Base) (hw : w ∈ span) :
    ContDiffAt ℝ ∞ (fun y : Base => weight y.1 y.2) w := by
  obtain ⟨Z,X,U,T⟩ := smooth_elements
  have GP := smooth_g.2
  obtain ⟨q,r⟩ := safe _ _ hw.1 hw.2
  have N : ContDiffAt ℝ ∞ (fun y : Base => n y.1 y.2) w :=
    T.contDiffAt.sqrt q.ne'
  have P : ContDiffAt ℝ ∞ (fun y : Base => Real.sqrt (u y.2)) w :=
    (U.comp contDiff_snd).contDiffAt.sqrt r.ne'
  have T' : ContDiffAt ℝ ∞ (fun y : Base => t y.1 y.2) w := T.contDiffAt
  have n0 : 0 < n w.1 w.2 := Real.sqrt_pos.mpr q
  have u0 := Real.sqrt_pos.mpr r
  change ContDiffAt ℝ ∞ (fun y : Base =>
      4*z y.2*(z y.2^5*(7*t y.1 y.2+3*x y.2*y.1*gp (x y.2))/
      (2*t y.1 y.2^2*n y.1 y.2))/Real.sqrt (u y.2)) w
  fun_prop (disch := positivity)

theorem smooth_tail (w : Base) (hw : w ∈ span) :
    ContDiffAt ℝ ∞ (fun y : Base => tail y.1 y.2) w := by
  have op : IsOpen span := isOpen_Iio.prod isOpen_Ioo
  let f (y : Base) (v : ℝ) := weight y.1 (y.2*v)
  have S : ContDiffOn ℝ ∞ (Function.uncurry f) (span ×ˢ Icc (0:ℝ) 1) := by
    intro b hb
    let m (c : Base × ℝ) : Base := (c.1.1,c.1.2*c.2)
    have h : m b ∈ span := by
      have h' : b.1.2 ∈ Ioo (-6/5:ℝ) (6/5) := hb.1.2
      exact ⟨hb.1.1,by dsimp [m]; nlinarith [h'.1,h'.2,hb.2.1,hb.2.2],
        by dsimp [m]; nlinarith [h'.1,h'.2,hb.2.1,hb.2.2]⟩
    exact ((smooth_weight (m b) h).comp b (show ContDiffAt ℝ ∞ m b by unfold m; fun_prop)).contDiffWithinAt
  have K := ContDiffOn.parametric_integral (f := f) op isCompact_Icc
    Ioc_subset_Icc_self S (by simp : volume (Ioc (0:ℝ) 1) ≠ ⊤)
  have Q : ContDiffOn ℝ ∞ (fun y : Base => tail y.1 y.2) span := by
    apply (contDiffOn_snd.mul K).congr
    intro y _
    simp only [f,tail,← intervalIntegral.integral_of_le zero_le_one]
    by_cases v : y.2 = 0
    · simp [v]
    rw [intervalIntegral.integral_comp_mul_left _ v,mul_zero,mul_one,smul_eq_mul,
      mul_inv_cancel_left₀ v]
  exact Q.contDiffAt (op.mem_nhds hw)

theorem smooth_profiles (l : Leaf) (hr : 2 < l.R) :
    ContDiffAt ℝ ∞ alpha l.p ∧ ContDiffAt ℝ ∞ coeff l.p ∧ ContDiffAt ℝ ∞ finite l.p := by
  have R := Inverse.smooth_inverse l hr
  have h : 0 < Inverse.radius l.p := by rw [Inverse.inverse]; linarith
  obtain ⟨pp,m,_,_,ha⟩ := numbers l
  have hp := l.pos
  have h1 : 0 < 1+l.p/1000 := by positivity
  have h2 : 0 < M (l.p/1000) := by linarith
  have m' : 0 < 2*M (l.p/1000) := by positivity
  have f : ContDiffAt ℝ ∞ (fun p : ℝ => M (p/1000)) l.p := by
    unfold M
    fun_prop (disch := positivity)
  have D : ContDiffAt ℝ ∞ d l.p := by unfold d L; fun_prop (disch := positivity)
  have Y : ContDiffAt ℝ ∞ y l.p := by unfold y; fun_prop (disch := positivity)
  have S : ContDiffAt ℝ ∞ alpha l.p := by unfold alpha; fun_prop (disch := positivity)
  have T : ContDiffAt ℝ ∞ coeff l.p := by unfold coeff; fun_prop (disch := positivity)
  have g : (alpha l.p,1) ∈ span := ⟨by change alpha l.p < 6/5; rw [(identify l).1]; linarith [ha.2],by norm_num⟩
  have Q : ContDiffAt ℝ ∞ (fun p => tail (alpha p) 1) l.p :=
    (smooth_tail _ g).comp (f := fun p => (alpha p,(1:ℝ))) l.p (S.prodMk contDiffAt_const)
  have a0 := Real.log_pos (show 1 < 4/l.p by rw [lt_div_iff₀ hp]; linarith)
  refine ⟨S,T,?_⟩
  unfold finite
  fun_prop (disch := positivity)

theorem smooth_signed (l : Leaf) (hr : 2 < l.R) :
    ContDiffAt ℝ ∞ (fun w : Base => r w.1 w.2) (l.p,0) ∧
    ContDiffAt ℝ ∞ (fun w : Base => Real.sqrt (u w.2)*K w.1 w.2) (l.p,0) ∧
    ContDiffAt ℝ ∞ (fun w : Base => J w.1 w.2) (l.p,0) ∧
    ContDiffAt ℝ ∞ (fun w : Base => C w.1 w.2) (l.p,0) ∧
    0 < Real.sqrt (u 0)*K l.p 0 := by
  obtain ⟨S,T,Q⟩ := smooth_profiles l hr
  obtain ⟨Z,X,U,Ty⟩ := smooth_elements
  have R := Inverse.smooth_inverse l hr
  obtain ⟨_,m,_,_,ha⟩ := numbers l
  have hp := l.pos
  have m' : 0 < M (l.p/1000) := by linarith
  have f : ContDiffAt ℝ ∞ (fun p : ℝ => M (p/1000)) l.p := by
    unfold M
    fun_prop (disch := positivity)
  have g : (alpha l.p,0) ∈ span :=
    ⟨by change alpha l.p < 6/5; rw [(identify l).1]; linarith [ha.2],by norm_num⟩
  have ht := safe _ _ g.1 g.2
  have St : ContDiffAt ℝ ∞ (fun w : Base => (alpha w.1,w.2)) (l.p,0) :=
    (S.comp (f := Prod.fst) ((l.p,0) : Base) contDiffAt_fst).prodMk contDiffAt_snd
  have A := (smooth_tail _ g).comp (f := fun w : Base => (alpha w.1,w.2)) (l.p,0) St
  have B := Ty.contDiffAt.comp _ St
  have W : ContDiffAt ℝ ∞ (fun w : Base => n (alpha w.1) w.2) (l.p,0) := B.sqrt ht.1.ne'
  have Ws : 0 < n (alpha l.p) 0 := Real.sqrt_pos.mpr ht.1
  have H : ContDiffAt ℝ ∞ (fun w : Base => h (alpha w.1) w.2) (l.p,0) :=
    ((Z.comp contDiff_snd).contDiffAt.pow 7).div (W.pow 3) (pow_ne_zero 3 Ws.ne')
  have sr : ContDiffAt ℝ ∞ (fun w : Base => r w.1 w.2) (l.p,0) := by
    unfold r
    fun_prop
  have P : 0 < r l.p 0 := by simp [r,Inverse.inverse,x,z]; linarith
  have k : 0 < r l.p 0 * (2*M (l.p/1000)*t (alpha l.p) 0) :=
    mul_pos P (mul_pos (by positivity) ht.1)
  have M' : ContDiffAt ℝ ∞ (fun w : Base => M (w.1/1000)) (l.p,0) :=
    f.comp (f := Prod.fst) ((l.p,0) : Base) contDiffAt_fst
  have two : ContDiffAt ℝ ∞ (fun _ : Base => (2:ℝ)) (l.p,0) := contDiffAt_const
  have kh : ContDiffAt ℝ ∞ (fun w : Base => K w.1 w.2) (l.p,0) :=
    (sr.mul ((two.mul M').mul B)).sqrt k.ne'
  have su : ContDiffAt ℝ ∞ (fun w : Base => Real.sqrt (u w.2)) (l.p,0) :=
    (U.comp contDiff_snd).contDiffAt.sqrt ht.2.ne'
  have j : ContDiffAt ℝ ∞ (fun w : Base => J w.1 w.2) (l.p,0) :=
    (contDiffAt_snd.mul su).mul kh
  refine ⟨sr,su.mul kh,j,?_,mul_pos (Real.sqrt_pos.mpr ht.2) (Real.sqrt_pos.mpr k)⟩
  exact (j.mul (Q.comp (f := Prod.fst) ((l.p,0) : Base) contDiffAt_fst)).sub
    (((two.mul (T.comp (f := Prod.fst) ((l.p,0) : Base) contDiffAt_fst)).div_const 3).mul
      ((kh.mul H).add (j.mul A)))

theorem signed_inverse (l : Leaf) (hr : 2 < l.R) :
    ∃ V : Base → ℝ, V (l.p,0) = 0 ∧ ContDiffAt ℝ ∞ V (l.p,0) ∧
      ∀ᶠ w : Base in 𝓝 (l.p,0), J w.1 (V w) = w.2 := by
  obtain ⟨_,sK,sJ,_,pos⟩ := smooth_signed l hr
  let G (q : Base × ℝ) := J q.1.1 q.2 - q.1.2
  have cd : ContDiffAt ℝ ∞ G ((l.p,0),0) :=
    by
      have N : ContDiffAt ℝ ∞ (fun q : Base × ℝ => (q.1.1,q.2)) ((l.p,0),0) := by fun_prop
      have W : ContDiffAt ℝ ∞ (fun q : Base × ℝ => q.1.2) ((l.p,0),0) := by fun_prop
      exact (sJ.comp (f := fun q : Base × ℝ => (q.1.1,q.2)) ((l.p,0),0) N).sub W
  have dx : DifferentiableAt ℝ (fun v => Real.sqrt (u v)*K l.p v) 0 :=
    (sK.comp (f := fun v : ℝ => (l.p,v)) _ (by fun_prop)).differentiableAt (by simp)
  have dg : HasDerivAt (fun v => G ((l.p,0),v)) (Real.sqrt (u 0)*K l.p 0) 0 := by
    convert (((hasDerivAt_id' (0:ℝ)).mul dx.hasDerivAt).sub_const 0) using 1
    · ext v
      simp [G,J,mul_assoc]
    · ring
  obtain ⟨V,e,h,w,_⟩ := Inverse.scalar_implicit _ _ _ _ cd dg pos.ne'
  refine ⟨V,e,h,?_⟩
  filter_upwards [w] with y hy
  exact sub_eq_zero.mp (hy.trans (by simp [G,J]))

theorem residue (l : Leaf) :
    C l.p 0 * (2*M (l.p/1000)*(-3+2*a l)) = 2*d l.p*y l.p*l.R^7 ∧
    C l.p 0 < 0 := by
  obtain ⟨_,m,_,_,ha⟩ := numbers l
  have P := l.pos
  have R : 0 < l.R := by linarith [l.radius]
  have mm : 0 < 2*M (l.p/1000) := by linarith
  have e : t (a l) 0 = 1-a l*(2/3) := by norm_num [t,x,z,g]
  have w : 0 < t (a l) 0 := by rw [e]; linarith [ha.2]
  have U : K l.p 0 = Real.sqrt l.R*Real.sqrt (2*M (l.p/1000))*n (a l) 0 := by
    rw [K,(identify l).1,show r l.p 0 = l.R by simp [r,Inverse.inverse,x,z],
      Real.sqrt_mul R.le,Real.sqrt_mul mm.le,n,mul_assoc]
  have v0 : C l.p 0 =
      -2*A l/3*(Real.sqrt l.R*Real.sqrt (2*M (l.p/1000))*n (a l) 0 / n (a l) 0 ^ 3) := by
    rw [C,show J l.p 0 = 0 by simp [J],(identify l).1,(identify l).2.1,U,h]
    simp [z]
    ring
  have n0 : 0 < n (a l) 0 := Real.sqrt_pos.mpr w
  have m0 := Real.sqrt_pos.mpr mm
  have f : 0 < d l.p := by unfold d L; positivity
  have y0 : 0 < y l.p := by unfold y; positivity
  rw [v0,A]
  constructor
  · rw [show -3+2*a l = -3*(n (a l) 0)^2 by
      rw [show (n (a l) 0)^2 = t (a l) 0 from Real.sq_sqrt w.le,e]; ring]
    field_simp
    linear_combination 2*M (l.p/1000) * Real.sq_sqrt R.le - l.R * Real.sq_sqrt mm.le
  · have s0 := Real.sqrt_pos.mpr R
    exact mul_neg_of_neg_of_pos (div_neg_of_neg_of_pos
      (mul_neg_of_neg_of_pos (by norm_num) (by positivity)) (by norm_num)) (by positivity)

end Joint
