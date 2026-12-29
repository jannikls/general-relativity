import Atlas

noncomputable section
namespace Coordinates
set_option autoImplicit false
set_option maxHeartbeats 1500000
open Exterior Front Set Filter Topology ReturnPath Turn Inverse Joined Joint
open scoped ContDiff

def G (w : Base × ℝ) := F w.1.2 (w.2/1000)-w.1.1^2
def G' (w : Base × ℝ) := F w.2 (w.1.1/1000)-w.1.2^2

theorem scalar_chart (l : Leaf) :
    ∃ P : Base → ℝ, P (0,l.R) = l.p ∧ ContDiffAt ℝ ∞ P (0,l.R) ∧
      ∀ᶠ w : Base in 𝓝 (0,l.R), F w.2 (P w/1000) = w.1^2 := by
  have p := l.pos
  have cd : ContDiffAt ℝ ∞ G ((0,l.R),l.p) := by
    unfold G F M L scale
    fun_prop (disch := dsimp; positivity)
  obtain ⟨de,ng⟩ := derivative _ _ l.radius l.capq
  have dd : HasDerivAt (fun p => G ((0,l.R),p)) (slope l.R (l.p/1000)/1000) l.p := by
    convert (de.comp l.p ((hasDerivAt_id' l.p).div_const 1000)).sub_const (0^2:ℝ) using 1
    · rfl
    ring
  obtain ⟨P,e,h,w,_⟩ := scalar_implicit _ _ _ _ cd dd
    (div_neg_of_neg_of_pos ng (by norm_num)).ne
  refine ⟨P,e,h,?_⟩
  filter_upwards [w] with y hy
  exact sub_eq_zero.mp (hy.trans (by simp [G,l.root]))

theorem radial_unique (l : Leaf) :
    ∃ R : Base → ℝ, ∀ᶠ w : Base × ℝ in 𝓝 ((l.p,0),l.R),
      F w.2 (w.1.1/1000) = w.1.2^2 ↔ R w.1 = w.2 := by
  have p := l.pos
  have cd : ContDiffAt ℝ ∞ G' ((l.p,0),l.R) := by
    unfold G' F M L scale
    fun_prop (disch := dsimp; positivity)
  obtain ⟨e,d,k⟩ := at_turn l
  have dd : HasDerivAt (fun r => G' ((l.p,0),r))
      (l.R*(2*M (l.p/1000)*(-3+2*a l)/l.R)) l.R := by
    convert ((hasDerivAt_id' l.R).mul d).sub_const (0^2:ℝ) using 1
    · ext r
      simp [G',F_formula]
    rw [e]
    ring
  obtain ⟨R,_,_,_,w⟩ := scalar_implicit _ _ _ _ cd dd
    (mul_neg_of_pos_of_neg (by linarith [l.radius]) k).ne
  refine ⟨R,?_⟩
  filter_upwards [w] with y hy
  rw [← hy,show G' ((l.p,0),l.R) = 0 by simp [G',l.root],G',sub_eq_zero]

theorem signed_chart (l : Leaf) (hr : 2 < l.R) :
    ∃ P C : Base → ℝ, ContDiffAt ℝ ∞ P (0,l.R) ∧ ContDiffAt ℝ ∞ C (0,l.R) ∧
      P (0,l.R) = l.p ∧ C (0,l.R) < 0 ∧
      C (0,l.R)*(2*M (l.p/1000)*(-3+2*a l)) = 2*d l.p*y l.p*l.R^7 ∧
      ∀ᶠ w : Base in 𝓝 (0,l.R), 2 < w.2 ∧ C w < 0 ∧
        w.1^2 = F w.2 (P w/1000) ∧ ∃ m : Leaf, m.p = P w ∧
          (w.1 < 0 → C w = w.1*(b m+integral (P w) (Real.sqrt w.2))) ∧
          (0 < w.1 → C w = w.1*B m w.2) := by
  obtain ⟨R,C,sR,sC,r0,c0,res,near⟩ := Atlas.JB l hr
  obtain ⟨P,p,h,g⟩ := scalar_chart l
  obtain ⟨R',unique⟩ := radial_unique l
  let W (b : Base) := (P b,b.1)
  have sw : ContDiffAt ℝ ∞ W (0,l.R) := h.prodMk contDiffAt_fst
  have eq : W (0,l.R) = (l.p,0) := by simp [W,p]
  rw [← eq] at sR sC r0 c0 res near
  have sc := sC.comp (f := W) _ sw
  have sr := sR.comp (f := W) _ sw
  rw [← r0,← eq] at unique
  have i := (sw.continuousAt.prodMk_nhds sr.continuousAt).eventually unique
  rw [r0] at unique
  have j := (sw.continuousAt.prodMk_nhds
    (show ContinuousAt (fun b : Base => b.2) (0,l.R) from continuousAt_snd)).eventually unique
  refine ⟨P,C ∘ W,h,sc,p,c0,res,?_⟩
  filter_upwards [g,i,j,sw.continuousAt.eventually near] with w gw iw jw wh
  have H : R (W w) = w.2 := (iw.mp wh.2.2.1.symm).symm.trans (jw.mp gw)
  rw [H] at wh
  exact wh

theorem slope_identity (l : Leaf) :
    slope l.R (l.p/1000)/1000 = 2*(l.R+boost l.p l.R)*(-y l.p*l.R^3) := by
  have p := l.pos
  have eq : slope l.R (l.p/1000)/1000 =
      2*(l.R+boost l.p l.R)*(-y l.p*l.R^3) -
      2*F l.R (l.p/1000)/(1000*(1+l.p/1000)) := by
    unfold Exterior.slope boost F scale d y M L
    field_simp
    ring
  simpa [l.root] using eq

theorem seam (l : Leaf) (c : ℝ)
    (res : c*(2*M (l.p/1000)*(-3+2*a l)) = 2*d l.p*y l.p*l.R^7) (hc : c < 0) :
    let Fp := slope l.R (l.p/1000)/1000
    let Fr := 2*M (l.p/1000)*(-3+2*a l)
    let L := boost l.p l.R
    (1+L/l.R)*c*Fr-L*Fp = 0 ∧ 0 < 2*c/Fp := by
  have R : 0 < l.R := by linarith [l.radius]
  dsimp only
  constructor
  · rw [mul_assoc _ c _,res,slope_identity,boost]
    field_simp
    ring
  · exact div_pos_of_neg_of_neg (by linarith)
      (div_neg_of_neg_of_pos (derivative _ _ l.radius l.capq).2 (by norm_num))

end Coordinates
