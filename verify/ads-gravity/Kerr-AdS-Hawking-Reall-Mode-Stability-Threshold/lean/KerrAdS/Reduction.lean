module
public import KerrAdS.Scalar

/-! Explicit half-transform, compressed fourth-order reversal and normalized
averaging. j.v,j.b,j.c,j.d,j.e and j.t,j.u,j.w are Taylor coefficients. -/
@[expose] public section
noncomputable section
namespace KerrAdS
namespace Scalar
open Star.Jet Mat
open scoped ComplexConjugate

def G (j : Star.Jet) : Mat :=
  ⟨j.L-j.c+3*j.u,j.b-2*j.t,-3*j.d+6*j.w,j.L+j.c+j.u⟩
def J (j : Star.Jet) : Mat := ⟨j.v,0,j.t,1⟩
def K (j : Star.Jet) : Mat := ⟨j.v,0,j.b-j.t,1⟩
def Gprime (j : Star.Jet) : Mat :=
  ⟨-3*j.d+6*j.w,2*j.c-2*j.u,-12*j.e,3*j.d+2*j.w⟩
def raw (j : Star.Jet) : Mat :=
  companion ((j.t-j.b)^2+j.v*(j.L+4*j.u-3*j.c)) 0
def U (j : Star.Jet) : Mat := (J j).inv ⬝ G j ⬝ K j
def back (j : Star.Jet) : Mat := (G j).inv ⬝ J j
def α (j : Star.Jet) := -12*j.e*(back j).a + 8*j.w*(back j).c
def β (j : Star.Jet) := -12*j.e*(back j).b + 8*j.w*(back j).d
def system (j : Star.Jet) : Mat :=
  companion (j.t^2+j.v*(j.L+j.c+α j)) (j.v*β j)

/-- J(X,Z) = G exp(Φ)(h,h'). The input uses the weighted jet (v,Yv'). -/
theorem reconstruction {j : Star.Jet} (hy : j.v ≠ 0) : J j ⬝ U j = G j ⬝ K j := by
  have hn : (J j).det ≠ 0 := by simpa [det,J]
  unfold U
  rw [← prod_assoc,← prod_assoc,prod_inv hn,id_prod]

theorem half_det {j : Star.Jet} (hy : j.v ≠ 0) : (U j).det = (G j).det := by
  have he := congrArg det (reconstruction hy)
  rw [det_prod,det_prod,show (J j).det = j.v by simp [J,det],
    show (K j).det = j.v by simp [K,det],mul_comm (G j).det] at he
  exact mul_left_cancel₀ hy he

theorem recover {j : Star.Jet} (hy : j.v ≠ 0) (hd : (G j).det ≠ 0) :
    back j ⬝ U j = K j := by
  unfold back
  rw [prod_assoc,reconstruction hy,← prod_assoc,inv_prod hd,id_prod]

theorem trace_D {j : Star.Jet} (hd : (G j).det ≠ 0) :
    ddet (G j) (Gprime j) = β j * (G j).det := by
  simp only [β,back,inv,scale,prod,adj,ddet]
  field_simp
  simp only [Gprime,G,J]
  ring

/-- Differentiate JU = GK once, before solving for the second output row.
The RHS of this identity uses raw(v,Yv') = (Yv',Y(Yv')'). -/
def Jprime (j : Star.Jet) : Mat := ⟨j.b,0,j.u,0⟩
def Kprime (j : Star.Jet) : Mat := ⟨j.b,0,2*j.c-j.u,0⟩
def base (j : Star.Jet) : Mat := companion (j.t^2+j.v*(j.L+j.c)) 0
def correction (j : Star.Jet) : Mat := ⟨0,0,-12*j.v*j.e,8*j.v*j.w⟩

theorem trace_correction {j : Star.Jet} (hy : j.v ≠ 0) (hd : (G j).det ≠ 0) :
    system j ⬝ U j = add (base j ⬝ U j) (correction j ⬝ K j) := by
  have hs : system j = add (base j) (correction j ⬝ back j) := by
    ext1 <;> simp only [system,base,companion,correction,add,prod,α,β] <;> ring
  rw [hs]
  have hdis : ∀ X Y Z : Mat, add X Y ⬝ Z = add (X ⬝ Z) (Y ⬝ Z) := by
    intros
    ext1 <;> simp only [add,prod] <;> ring
  rw [hdis,prod_assoc,recover hy hd]

theorem half_gauge {j : Star.Jet} (hy : j.v ≠ 0) (hd : (G j).det ≠ 0) :
    add (scale j.v (Jprime j ⬝ U j)) (J j ⬝ rate (raw j) (system j) (U j)) =
    scale j.v (add (Gprime j ⬝ K j) (G j ⬝ Kprime j)) := by
  unfold rate
  rw [trace_correction hy hd]
  have hJ : (J j).det = j.v := by simp [det,J]
  ext1 <;> simp only [U,inv,hJ] <;> simp only [scale,adj,prod,add,sub,J,Jprime,G,Gprime,K,Kprime,
    base,companion,correction,raw] <;> field_simp <;> ring

/-- The spin reversal from Star, conjugated to weighted first derivatives
and divided by s. In the application s² is the constant cubic determinant. -/
def spin (j : Star.Jet) (s : ℂ) : Mat :=
  ⟨j.A/(j.v^3*s),j.B/(j.v^4*s),j.C/(j.v^2*s),j.D/(j.v^3*s)⟩

def W (j : Star.Jet) (s : ℂ) : Mat := U j.opp ⬝ spin j s ⬝ (U j).inv

variable {j : Star.Jet} {s : ℂ}

theorem det_spin (hy : j.v ≠ 0) (hs : s ≠ 0) (hsq : s^2 = j.cubic) :
    (spin j s).det = 1 := by
  have he := j.spin_determinant
  rw [← hsq] at he
  simp only [det,spin]
  field_simp
  exact he

theorem opp_spin (j : Star.Jet) (s : ℂ) : spin j.opp s = (spin j s).adj := by
  obtain ⟨ha,hb,hc,hd⟩ := j.opposite_adjugate
  ext1 <;> simp [spin,adj,ha,hb,hc,hd,neg_div,show j.opp.v = j.v from rfl]

theorem inverse_spin (hy : j.v ≠ 0) (hs : s ≠ 0) (hsq : s^2 = j.cubic) :
    spin j.opp s ⬝ spin j s = eye := by
  have he := det_spin hy hs hsq
  have hi := inv_prod (show (spin j s).det ≠ 0 by rw [he]; exact one_ne_zero)
  rw [opp_spin]
  simpa [inv,he,scale] using hi

theorem opp_involutive (j : Star.Jet) : j.opp.opp = j := by simp [opp]

theorem reversal (hy : j.v ≠ 0) (hs : s ≠ 0) (hsq : s^2 = j.cubic)
    (hd : (G j).det ≠ 0) (hk : (G j.opp).det ≠ 0) :
    W j.opp s ⬝ W j s = eye ∧ (W j s).det * (G j).det = (G j.opp).det := by
  have hv : j.opp.v ≠ 0 := hy
  have hu : (U j).det ≠ 0 := by rwa [half_det hy]
  have hu' : (U j.opp).det ≠ 0 := by rwa [half_det hv]
  unfold W
  constructor
  · rw [opp_involutive,prod_assoc,← prod_assoc (U j.opp).inv,
      ← prod_assoc (U j.opp).inv,inv_prod hu',id_prod,prod_assoc,← prod_assoc (spin j.opp s),
      inverse_spin hy hs hsq,id_prod,prod_inv hu]
  · rw [det_prod,det_prod,det_inv hu,half_det hy,half_det hv,det_spin hy hs hsq]
    field_simp

/-- Row (7), in original coordinates. Multiplying on the right by U⁻¹
turns the final K into G⁻¹J and gives the regular formula at the horizon. -/
def row7 (j : Star.Jet) : Mat :=
  ⟨-12*(G j.opp).a*j.e,8*(G j.opp).a*j.w-12*(G j.opp).b*j.e,0,0⟩

set_option maxHeartbeats 3000000 in
theorem reversal_row (hy : j.v ≠ 0) (hs : s ≠ 0) :
    let L := scale s (U j.opp ⬝ spin j s)
    let R := add (scale (G j.opp).det (U j)) (row7 j ⬝ K j)
    L.a = R.a ∧ L.b = R.b := by
  have hJ : ∀ p : Star.Jet, (J p).det = p.v := by intro p; simp [det,J]
  dsimp only
  constructor <;> simp only [U,inv,hJ] <;> simp only [spin,adj,scale,prod,add,row7,J,G,K,opp,det] <;>
    field_simp <;> simp only [A,Star.Jet.B,C,D,out₀,out₁,Y₀,Y₁,Y₂,Y₃] <;> ring

theorem common_system (hy : j.v ≠ 0) (hs : s ≠ 0) (hsq : s^2 = j.cubic)
    (hd : (G j).det ≠ 0) (hk : (G j.opp).det ≠ 0) (hh : (H (W j s)).det ≠ 0) :
    combined (system j) (system j.opp) (W j s) =
      combined (system j.opp) (system j) (W j.opp s) ∧
    mu j.L (G j).det (W j s) = mu j.L (G j.opp).det (W j.opp s) := by
  obtain ⟨hr,he⟩ := reversal hy hs hsq hd hk
  exact common hr hh _ _ _ _ _ he

/-- Real Taylor coefficients of Y, imaginary ones of T. -/
structure RealData (j : Star.Jet) : Prop where
  v : conj j.v = j.v
  b : conj j.b = j.b
  c : conj j.c = j.c
  d : conj j.d = j.d
  e : conj j.e = j.e
  t : conj j.t = -j.t
  u : conj j.u = -j.u
  w : conj j.w = -j.w
  L : conj j.L = j.L

theorem conjugate_U (h : RealData j) :
    (U j).bar = U j.opp ∧ (U j.opp).bar = U j ∧ conj (G j).det = (G j.opp).det := by
  have hc : (G j).bar = G j.opp ∧ (G j.opp).bar = G j :=
    by constructor <;> ext1 <;> simp [G,opp,bar,h.b,h.c,h.d,h.t,h.u,h.w,h.L,map_ofNat,sub_eq_add_neg]
  have he : (J j).bar = J j.opp ∧ (J j.opp).bar = J j :=
    by constructor <;> ext1 <;> simp [J,opp,bar,h.v,h.t]
  have hk : (K j).bar = K j.opp ∧ (K j.opp).bar = K j :=
    by constructor <;> ext1 <;> simp [K,opp,bar,h.v,h.t,h.b,sub_eq_add_neg]
  unfold U
  rw [bar_prod,bar_prod,bar_inv,he.1,hc.1,hk.1,
    bar_prod,bar_prod,bar_inv,he.2,hc.2,hk.2,bar_det,hc.1]
  exact ⟨rfl,rfl,rfl⟩

theorem conjugate_system (h : RealData j) : (system j).bar = system j.opp := by
  have hb : (back j).bar = back j.opp := by
    have hc : (G j).bar = G j.opp := by
      ext1 <;> simp [G,opp,bar,h.b,h.c,h.d,h.t,h.u,h.w,h.L,map_ofNat]
    have he : (J j).bar = J j.opp := by ext1 <;> simp [J,opp,bar,h.v,h.t]
    unfold back
    rw [bar_prod,bar_inv,hc,he]
  ext1 <;> simp [system,companion,α,β,← hb,bar,h.v,h.t,h.L,h.c,h.e,h.w,map_ofNat,
    show j.opp.v = j.v from rfl,show j.opp.c = j.c from rfl,show j.opp.L = j.L from rfl,
    show j.opp.e = j.e from rfl,show j.opp.t = -j.t from rfl,show j.opp.w = -j.w from rfl]

set_option maxHeartbeats 1500000 in
theorem conjugate_W (h : RealData j) (hr : conj s = s) : (W j s).bar = W j.opp s := by
  have hp : (spin j s).bar = spin j.opp s := by
    ext1 <;> simp [spin,bar,A,Star.Jet.B,C,D,out₀,out₁,Y₀,Y₁,Y₂,Y₃,opp,hr,
      h.v,h.b,h.c,h.d,h.e,h.t,h.u,h.w,h.L,map_ofNat]
  obtain ⟨hu,hu',_⟩ := conjugate_U h
  unfold W
  rw [bar_prod,bar_prod,bar_inv,hu,hu',hp,opp_involutive]

theorem real_system (h : RealData j) (hr : conj s = s) (hy : j.v ≠ 0) (hs : s ≠ 0)
    (hsq : s^2 = j.cubic) (hd : (G j).det ≠ 0) (hh : (H (W j s)).det ≠ 0) :
    (combined (system j) (system j.opp) (W j s)).bar =
      combined (system j) (system j.opp) (W j s) ∧
    conj (mu j.L (G j).det (W j s)) = mu j.L (G j).det (W j s) := by
  have he := (conjugate_U h).2.2
  have hk : (G j.opp).det ≠ 0 := by rw [← he]; exact (map_ne_zero _).mpr hd
  obtain ⟨hw,hdet⟩ := reversal hy hs hsq hd hk
  rw [← conjugate_W h hr] at hw
  rw [← he] at hdet
  rw [← conjugate_system h]
  exact real_common _ _ hh hw _ _ h.L hdet

end Scalar
end KerrAdS
