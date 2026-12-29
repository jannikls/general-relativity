module
public import KerrAdS.TheoremA
public import KerrAdS.LemmaS
open KerrAdS Set
@[expose] public section
noncomputable section
namespace KerrAdS
namespace Witness
def pol : Wave := ⟨fun u => (1+u)^2, fun _ => 0, fun u => 2*(1+u), fun _ => 0⟩
def emptyRad : Wave := ⟨fun _ => 0,fun _ => 0,fun _ => 0,fun _ => 0⟩

theorem angular : ∀ u ∈ Ioo (-1:ℝ) 1, SolvesAt pol (B 0) (Vang 0 2 0 u-5) 0 u := by
  intro u hu
  have hn : 1-u^2 ≠ 0 := by nlinarith [hu.1,hu.2]
  constructor
  · convert (((hasDerivAt_id' u).const_add (1:ℝ)).pow 2) using 1
    · rfl
    simp [pol]
  · exact hasDerivAt_const _ _
  · convert (deriv_B 0 u).mul (((hasDerivAt_id' u).const_add (1:ℝ)).const_mul 2) using 1
    · rfl
    simp [pol, Vang, F₀, B, B', B'', b]
    field_simp
    ring
  · simp [pol]
    exact hasDerivAt_const _ _

theorem rad : RadialODE 0 1 0 5 emptyRad := by
  intro x _
  refine ⟨0, ?_⟩
  constructor <;> simp [emptyRad] <;> exact hasDerivAt_const _ _

def emptyProfile : Profile :=
  ⟨fun _ => 0,fun _ => 0,fun _ => 0,fun _ => 1⟩

theorem exampleInstance :
    ¬ ∃ x ∈ Ioo (0:ℝ) 1,
      Live (Profile.wave 0 1 1 0 emptyProfile) x ∨ Live emptyRad x := by
  have hr : HR 0 1 := by constructor <;> norm_num
  have hpol : RegularPolar 0 2 pol := by
    refine ⟨?_,?_,Or.inl rfl⟩
    · constructor <;> simp [pol, B] <;> fun_prop
    · norm_num [Vanishes,pol]
  have hw : Profile.Ingoing 0 1 1 0 5 emptyProfile := by
    constructor
    · exact fun _ _ => hasDerivAt_const _ _
    · exact fun _ _ => hasDerivAt_const _ _
    · exact ⟨0,hasDerivAt_const _ _⟩
    · exact fun _ _ => one_ne_zero
    · exact continuousOn_const
    · intro x _
      simp [Tx,emptyProfile]
      exact hasDerivAt_const _ _
    · intro x _
      simp [Profile.residual,emptyProfile]
  have hh : Regular emptyRad (F 0 1) 0 1 := by
    constructor <;> simp [emptyRad] <;> fun_prop
  refine separatedA (s := pol) hr (by norm_num) (by norm_num) 2
    (by simp [sync]) angular (by simpa using hpol) ?_ hw rad hh ⟨rfl,rfl⟩ ?_
  · exact ⟨0,by norm_num,Or.inl (by norm_num [pol])⟩
  · constructor <;> simp [Profile.wave,Profile.slopeP,Profile.flux,Profile.val,
      emptyProfile,emptyRad]

open Scalar Scalar.Mat

def flat : Star.Jet := ⟨1,0,0,0,0,0,0,0,1⟩

theorem scalarInstance :
    Flow (fun _ => transform flat 1) 0 (rate (raw flat) (scalar flat 1) (transform flat 1)) ∧
    scalar flat 1 = companion 1 0 := by
  have hm : Moving (fun _ => flat) 0 := by
    constructor <;> simp [flat] <;> exact hasDerivAt_const _ _
  have hs : (1:ℂ)^2 = flat.cubic := by norm_num [flat,Star.Jet.cubic,Star.Jet.det₃]
  have hU : U flat = eye := by
    ext1 <;> norm_num [U,J,K,G,inv,scale,adj,Mat.prod,eye,det,flat]
  have hop : flat.opp = flat := by simp [flat,Star.Jet.opp]
  have hr : spin flat 1 = eye := by
    ext1 <;> norm_num [spin,flat,eye,Star.Jet.A,Star.Jet.B,Star.Jet.C,Star.Jet.D,
      Star.Jet.out₀,Star.Jet.out₁,Star.Jet.Y₀,Star.Jet.Y₁,Star.Jet.Y₂,Star.Jet.Y₃]
  have hw : W flat 1 = eye := by
    rw [W,hop,hU,hr,prod_id,prod_inv (by norm_num [det,eye])]
  have hh : (H (W flat 1)).det ≠ 0 := by
    rw [hw]
    norm_num [H,det,avg,eye]
  have hd : (G flat).det ≠ 0 := by norm_num [G,flat,det]
  have hk : (G flat.opp).det ≠ 0 := by rwa [hop]
  refine ⟨(hm.lemmaS (show flat.v ≠ 0 from one_ne_zero) (show flat.L ≠ 0 from one_ne_zero)
    one_ne_zero hs hd hk hh).2.2.2.1,?_⟩
  unfold scalar Scalar.m
  rw [coefficients hh]
  unfold V₀ E
  rw [hw]
  ext1 <;> norm_num [mu,companion,α,β,G,flat,H,det,avg,eye,Star.Jet.opp]

end Witness
end KerrAdS
