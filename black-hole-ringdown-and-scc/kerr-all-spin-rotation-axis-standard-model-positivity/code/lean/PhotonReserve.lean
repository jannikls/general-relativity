import PhotonJoin
open Set FiniteSpin
namespace Photon
set_option maxHeartbeats 12000000
set_option maxRecDepth 8192
def reserve (r : Row) : Bool :=
  decide (671579+r.cost+r.photon+r.weyl ≤ r.basic+r.high ∧
          428871+r.cost+r.photon+3*r.weyl ≤ r.basic+r.high)
theorem reserveCheck : (rows.all fun c => c.bands.all reserve) = true := by decide

def LossInputs (G P W : Field) : Prop :=
  ∀ c ∈ rows, ∀ x ∈ Icc (spin c.hi) (spin c.lo), ∀ j : Fin 256,
    ∀ θ ∈ Icc ((j.val:ℝ)*Real.pi/512) (((j.val:ℝ)+1)*Real.pi/512),
    ∀ r, c.bands[(region j).val]? = some r →
      (r.basic:ℝ)+r.high-r.cost ≤ 1000000*G x θ ∧
      -(r.photon:ℝ) ≤ 1000000*P x θ ∧ -(r.weyl:ℝ) ≤ 1000000*W x θ

variable {O G P W : Field}
theorem lossNorth (i : LossInputs G P W) {x θ : ℝ} (hx : x ∈ Icc start RealSum.start)
    (ht : θ ∈ Icc 0 (Real.pi/2)) :
    0.671579 ≤ G x θ + P x θ + W x θ ∧ 0.428871 ≤ G x θ + P x θ + 3*W x θ := by
  rw [← leftEnd, ← RealSum.leftEnd] at hx
  obtain ⟨c,cm,cx,n,_⟩ := locate checked (by decide) x hx
  rw [← Window.latitude] at ht
  obtain ⟨j,hj⟩ := mem_iUnion.mp ht
  have hz : (region j).val < c.bands.length := by rw [n]; exact (region j).isLt
  let r := c.bands[(region j).val]
  have okc : c.bands.all reserve = true := List.all_eq_true.mp reserveCheck _ cm
  have t : reserve r = true := List.all_eq_true.mp okc _ (List.getElem_mem hz)
  simp only [reserve,decide_eq_true_eq] at t
  have A : (671579:ℝ)+r.cost+r.photon+r.weyl ≤ r.basic+r.high := by exact_mod_cast t.1
  have B : (428871:ℝ)+r.cost+r.photon+3*r.weyl ≤ r.basic+r.high := by exact_mod_cast t.2
  obtain ⟨a,b,d⟩ := i c cm x cx j θ hj r (List.getElem?_eq_getElem hz)
  constructor <;> linarith

theorem lossBridge (i : LossInputs G P W)
    (sg : RealSum.Symmetric G) (sp : RealSum.Symmetric P) (sw : RealSum.Symmetric W)
    {x θ : ℝ} (hx : x ∈ Icc start RealSum.start) (ht : θ ∈ Icc 0 Real.pi) :
    0.671579 ≤ G x θ + P x θ + W x θ ∧ 0.428871 ≤ G x θ + P x θ + 3*W x θ := by
  rcases le_total θ (Real.pi/2) with t|t
  · exact lossNorth i hx ⟨ht.1,t⟩
  · have h := lossNorth i hx (θ := Real.pi-θ) ⟨sub_nonneg.mpr ht.2,by linarith⟩
    rwa [sg x θ,sp x θ,sw x θ] at h

theorem lossUnion (old : Complete.Inputs G P W) (cap : CapMatter.Inputs O G P W)
    (e : FiniteSpin.Inputs G Bridge.east) (w : FiniteSpin.Inputs G Bridge.west)
    (m : Bridge.Matter P W) (r : RealSum.Inputs G P W RealSum.rows)
    (i : LossInputs G P W)
    (sg : RealSum.Symmetric G) (sp : RealSum.Symmetric P) (sw : RealSum.Symmetric W) :
    ∀ x ∈ Ico start 1, ∀ θ ∈ Icc 0 Real.pi,
      0.010339 ≤ G x θ + P x θ + W x θ ∧ 0.009387 ≤ G x θ + P x θ + 3*W x θ := by
  intro x hx θ ht
  rw [← seam.1] at hx
  rcases hx with a|a
  · obtain ⟨u,v⟩ := lossBridge i sg sp sw a ht
    exact ⟨le_trans (by norm_num) u, le_trans (by norm_num) v⟩
  · exact (RealSum.allLatitudes old cap e w m r sg sp sw).1 x a θ ht
end Photon
#print axioms Photon.reserveCheck
#print axioms Photon.lossNorth
#print axioms Photon.lossBridge
#print axioms Photon.lossUnion
