import Joint

noncomputable section
namespace Atlas
set_option autoImplicit false
set_option maxHeartbeats 1500000
open Exterior Front Set Filter Topology ReturnPath Turn Reflection Inverse Joined Joint
open scoped ContDiff

theorem nearby (l : Leaf) (hr : 2 < l.R) : ∀ᶠ p in 𝓝 l.p, ∃ m : Leaf, m.p = p ∧ 2 < m.R := by
  obtain ⟨R,x,y,t,_⟩ := local_radius l
  obtain ⟨q,hq,_,_,u,_⟩ := global_fold l.R hr.le
  have cap' : l.p/1000 < cutoff l.R := (u _ l.capq l.root).symm ▸ hq.2
  have hR : 2 < R l.p := x.symm ▸ hr
  have h : ContinuousAt (fun p => cutoff (R p)) l.p := by
    have c := y.continuousAt
    unfold cutoff scale
    fun_prop (disch := nlinarith [show (2:ℝ)^3 ≤ (R l.p)^3 by gcongr])
  have e : ∀ᶠ p in 𝓝 l.p, p/1000 < cutoff (R p) :=
    (continuousAt_id.div_const (1000:ℝ)).eventually_lt h (by simp [x,cap'])
  filter_upwards [t,e,y.continuousAt.eventually (lt_mem_nhds hR),
    lt_mem_nhds l.pos] with p hp hc h2 h0
  have f : F (R p) (p/1000) = 0 := by
    have g := F_formula p (R p)
    rw [hp,mul_zero] at g
    exact g.symm
  exact ⟨⟨p,R p,h0,h2.le,⟨by positivity,hc.le⟩,f⟩,rfl,h2⟩



theorem JB (l : Leaf) (hr : 2 < l.R) :
    ∃ R C' : Base → ℝ,
      ContDiffAt ℝ ∞ R (l.p,0) ∧ ContDiffAt ℝ ∞ C' (l.p,0) ∧
      R (l.p,0) = l.R ∧ C' (l.p,0) < 0 ∧
      C' (l.p,0)*(2*M (l.p/1000)*(-3+2*a l)) = 2*d l.p*y l.p*l.R^7 ∧
      ∀ᶠ w : Base in 𝓝 (l.p,0), 2 < R w ∧ C' w < 0 ∧
        w.2^2 = F (R w) (w.1/1000) ∧
        ∃ m : Leaf, m.p = w.1 ∧
          (w.2 < 0 → C' w = w.2*(b m+integral w.1 (Real.sqrt (R w)))) ∧
          (0 < w.2 → C' w = w.2*B m (R w)) := by
  obtain ⟨V,e,h,w⟩ := signed_inverse l hr
  obtain ⟨sr,sk,_,sc,pos⟩ := smooth_signed l hr
  let W (b : Base) := (b.1,V b)
  let R (b : Base) := r b.1 (V b)
  let C' (b : Base) := C b.1 (V b)
  have sw : ContDiffAt ℝ ∞ W (l.p,0) := contDiffAt_fst.prodMk h
  have eq : W (l.p,0) = (l.p,0) := by simp [W,e]
  have sR : ContDiffAt ℝ ∞ R (l.p,0) := (eq.symm ▸ sr : ContDiffAt ℝ ∞
    (fun w : Base => r w.1 w.2) (W (l.p,0))).comp (f := W) _ sw
  have sC : ContDiffAt ℝ ∞ C' (l.p,0) := (eq.symm ▸ sc : ContDiffAt ℝ ∞
    (fun w : Base => C w.1 w.2) (W (l.p,0))).comp (f := W) _ sw
  have r0 : R (l.p,0) = l.R := by simp [R,e,r,Inverse.inverse,x,z]
  have c0 : C' (l.p,0) = C l.p 0 := by simp [C',e]
  have neg := (Joint.residue l).2
  have ok : ∀ᶠ b in 𝓝 (l.p,0), 0 < Real.sqrt (u b.2)*K b.1 b.2 :=
    sk.continuousAt.eventually (lt_mem_nhds pos)
  have can : ∀ᶠ b : Base in 𝓝 (l.p,0), 0 < Real.sqrt (u (V b))*K b.1 (V b) :=
    sw.continuousAt.eventually (by rw [eq]; exact ok)
  have rn : ∀ᶠ b in 𝓝 (l.p,0), 2 < R b :=
    sR.continuousAt.eventually (lt_mem_nhds (r0.symm ▸ hr))
  have cn : ∀ᶠ b in 𝓝 (l.p,0), C' b < 0 :=
    sC.continuousAt.eventually (gt_mem_nhds (c0.symm ▸ neg))
  have vn : ∀ᶠ b in 𝓝 (l.p,0), V b ∈ Ioo (-1:ℝ) 1 :=
    h.continuousAt.eventually (Ioo_mem_nhds (by rw [e]; norm_num) (by rw [e]; norm_num))
  have pn : ∀ᶠ b : Base in 𝓝 (l.p,0), ∃ m : Leaf, m.p = b.1 ∧ 2 < m.R :=
    (show ContinuousAt (fun b : Base => b.1) (l.p,0) from continuousAt_fst).eventually (nearby l hr)
  refine ⟨R,C',sR,sC,r0,c0.symm ▸ neg,by rw [c0]; exact (Joint.residue l).1,?_⟩
  filter_upwards [w,can,rn,cn,vn,pn] with b0 ej hp r2 cn' vb pb
  obtain ⟨m,pm,_⟩ := pb
  have vj : b0.2 = V b0*(Real.sqrt (u (V b0))*K b0.1 (V b0)) := by rw [← ej,J,mul_assoc]
  have sn : 0 ≤ R b0 * (2*M (b0.1/1000)*t (alpha b0.1) (V b0)) :=
    (Real.sqrt_pos.mp (pos_of_mul_pos_right hp (Real.sqrt_nonneg _))).le
  have vH : H b0.1 (R b0) =
      2*M (b0.1/1000)*((1-z (V b0)^6)*t (alpha b0.1) (V b0)) := by
    unfold R r
    rw [← pm,Inverse.inverse,(identify m).1,norm_H]
  refine ⟨r2,cn',?_,m,pm,?_,?_⟩
  · have uv := basic _ ⟨vb.1.le,vb.2.le⟩
    rw [vj,← F_formula,vH,mul_pow,mul_pow,Real.sq_sqrt uv.2.2.1.le,K]
    change V b0 ^ 2 * (u (V b0) * (Real.sqrt (R b0 *
      (2*M (b0.1/1000)*t (alpha b0.1) (V b0))))^2) = _
    rw [Real.sq_sqrt sn,← uv.2.2.2]
    ring
  · intro j0
    have vv : V b0 < 0 := neg_of_mul_neg_left (vj ▸ j0) hp.le
    have f := (reflects m (-V b0) ⟨by linarith, by linarith [vb.1]⟩).1
    have g := (signed_rad m (-V b0) ⟨by linarith, by linarith [vb.1]⟩).2.1
    have ev : r m.p (-V b0) = R b0 := by simp [R,pm,r,x,z]
    rw [ev,neg_neg,pm,ej] at g
    rw [ev,neg_neg,pm,← g] at f
    exact f
  · intro j0
    have vv : 0 < V b0 := pos_of_mul_pos_left (vj ▸ j0) hp.le
    have f := (reflects m (V b0) ⟨vv,vb.2.le⟩).2
    have g := (signed_rad m (V b0) ⟨vv,vb.2.le⟩).1
    rw [← g,pm,ej] at f
    exact f

end Atlas
