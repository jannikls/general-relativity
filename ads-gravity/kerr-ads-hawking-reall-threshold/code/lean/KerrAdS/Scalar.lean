module
public import KerrAdS.Star

/-! Lemma S in weighted jets. All matrices act on columns. The opposite
system is denoted by B. The normalized change of sign W satisfies
Ẇ = BW - WA. Thus the average of the two jets is H = (I+W)/2, and
Ḣ + HA = (A+BW)/2. These are pointwise algebraic identities. -/
@[expose] public section
noncomputable section
namespace KerrAdS
namespace Scalar
open scoped ComplexConjugate

@[ext]
structure Mat where
  a : ℂ
  b : ℂ
  c : ℂ
  d : ℂ

namespace Mat

def eye : Mat := ⟨1,0,0,1⟩
def det (X : Mat) : ℂ := X.a*X.d-X.b*X.c
def adj (X : Mat) : Mat := ⟨X.d,-X.b,-X.c,X.a⟩
def scale (s : ℂ) (X : Mat) : Mat := ⟨s*X.a,s*X.b,s*X.c,s*X.d⟩
def inv (X : Mat) : Mat := scale X.det⁻¹ X.adj
def prod (X Y : Mat) : Mat :=
  ⟨X.a*Y.a+X.b*Y.c,X.a*Y.b+X.b*Y.d,X.c*Y.a+X.d*Y.c,X.c*Y.b+X.d*Y.d⟩
def avg (X Y : Mat) : Mat :=
  ⟨(X.a+Y.a)/2,(X.b+Y.b)/2,(X.c+Y.c)/2,(X.d+Y.d)/2⟩
def bar (X : Mat) : Mat := ⟨conj X.a,conj X.b,conj X.c,conj X.d⟩
def sub (X Y : Mat) : Mat := ⟨X.a-Y.a,X.b-Y.b,X.c-Y.c,X.d-Y.d⟩
def add (X Y : Mat) : Mat := ⟨X.a+Y.a,X.b+Y.b,X.c+Y.c,X.d+Y.d⟩
def ddet (X X' : Mat) : ℂ := X'.a*X.d+X.a*X'.d-X'.b*X.c-X.b*X'.c

infixl:72 " ⬝ " => Mat.prod

theorem det_prod (X Y : Mat) : (X ⬝ Y).det = X.det*Y.det := by
  simp only [det,prod]
  ring

theorem prod_assoc (X Y Z : Mat) : (X ⬝ Y) ⬝ Z = X ⬝ (Y ⬝ Z) := by
  ext1 <;> simp only [prod] <;> ring

theorem prod_id (X : Mat) : X ⬝ eye = X := by ext1 <;> simp [prod,eye]
theorem id_prod (X : Mat) : eye ⬝ X = X := by ext1 <;> simp [prod,eye]

theorem prod_inv {X : Mat} (h : X.det ≠ 0) : X ⬝ X.inv = eye := by
  ext1 <;> simp only [inv,scale,adj,prod,eye] <;> field_simp <;> unfold det <;> ring

theorem inv_prod {X : Mat} (h : X.det ≠ 0) : X.inv ⬝ X = eye := by
  ext1 <;> simp only [inv,scale,adj,prod,eye] <;> field_simp <;> unfold det <;> ring

theorem det_inv {X : Mat} (h : X.det ≠ 0) : X.inv.det = X.det⁻¹ := by
  have he := det_prod X X.inv
  rw [prod_inv h,show eye.det = 1 by simp [det,eye]] at he
  exact (mul_left_cancel₀ h (he.symm.trans (mul_inv_cancel₀ h).symm))

theorem avg_prod (X Y Z : Mat) : avg X Y ⬝ Z = avg (X ⬝ Z) (Y ⬝ Z) := by
  ext1 <;> simp only [avg,prod] <;> ring

theorem avg_comm (X Y : Mat) : avg X Y = avg Y X := by
  ext1 <;> simp only [avg] <;> ring

theorem bar_prod (X Y : Mat) : (X ⬝ Y).bar = X.bar ⬝ Y.bar := by
  ext1 <;> simp [prod,bar]

theorem bar_inv (X : Mat) : X.inv.bar = X.bar.inv := by
  ext1 <;> simp [inv,det,adj,scale,bar]

theorem bar_avg (X Y : Mat) : (avg X Y).bar = avg X.bar Y.bar := by
  ext1 <;> simp [avg,bar,map_ofNat]

theorem bar_det (X : Mat) : conj X.det = X.bar.det := by simp [bar,det]

end Mat
open Mat

def companion (Q b : ℂ) : Mat := ⟨0,1,Q,b⟩
def H (W : Mat) := avg eye W
def rate (A B W : Mat) := sub (B ⬝ W) (W ⬝ A)
def combined (A B W : Mat) := avg A (B ⬝ W) ⬝ (H W).inv
def mu (L D : ℂ) (W : Mat) := L^2 / (D*(H W).det)

/-- A jet and its reversed jet give identical averaged value and first derivative. -/
theorem avg_reverse {W V : Mat} (hv : V ⬝ W = eye) : H V ⬝ W = H W := by
  unfold H
  rw [avg_prod,id_prod,hv,avg_comm]

/-- Chain rule for the average, with derivative taken in the dotted coordinate. -/
theorem avg_chain (A B W : Mat) :
    add (scale (1/2) (rate A B W)) (H W ⬝ A) = avg A (B ⬝ W) := by
  ext1 <;> simp only [add,scale,rate,sub,H,avg,eye,prod] <;> ring

theorem combined_gauge (A B W : Mat) (h : (H W).det ≠ 0) :
    combined A B W ⬝ H W = add (scale (1/2) (rate A B W)) (H W ⬝ A) := by
  unfold combined
  rw [prod_assoc,inv_prod h,prod_id,avg_chain]

theorem common {W V : Mat} (hv : V ⬝ W = eye) (h : (H W).det ≠ 0)
    (A B : Mat) (L D D' : ℂ) (hd : W.det*D = D') :
    combined A B W = combined B A V ∧ mu L D W = mu L D' V := by
  have he := avg_reverse hv
  have hdet := congrArg det he
  rw [det_prod] at hdet
  have hv' : (H V).det ≠ 0 := left_ne_zero_of_mul (hdet ▸ h : (H V).det * W.det ≠ 0)
  constructor
  · have hh : combined A B W ⬝ H W = combined B A V ⬝ H W := by
      rw [combined_gauge _ _ _ h,avg_chain,← he,← prod_assoc,
        combined_gauge _ _ _ hv',avg_chain,avg_prod,prod_assoc,hv,prod_id,avg_comm]
    have := congrArg (fun X => X ⬝ (H W).inv) hh
    simpa only [prod_assoc,prod_inv h,prod_id] using this
  · unfold mu
    rw [← hd,← hdet]
    ring

/-- At real spectral data, conjugation is reversal. Both the common
system and its divergence multiplier are therefore fixed by conjugation. -/
theorem real_common (A W : Mat) (h : (H W).det ≠ 0) (hv : W.bar ⬝ W = eye)
    (L D : ℂ) (hl : conj L = L) (hd : W.det*D = conj D) :
    (combined A A.bar W).bar = combined A A.bar W ∧
    conj (mu L D W) = mu L D W := by
  obtain ⟨hc,hm⟩ := common hv h A A.bar L D _ hd
  have hb : A.bar.bar = A := by ext1 <;> simp [bar]
  have hi : eye.bar = eye := by ext1 <;> simp [bar,eye]
  constructor
  · apply Eq.trans _ hc.symm
    unfold combined H
    rw [bar_prod,bar_avg,bar_prod,bar_inv,bar_avg,hb,hi]
  · apply Eq.trans _ hm.symm
    unfold mu H
    rw [map_div₀,map_pow,hl,map_mul,bar_det,bar_avg,hi]

/-- Left and trace coefficients of the second-order scalar equation.
The determinant derivative uses the full averaged jet, including its second row. -/
theorem scalar_equation (Y T L c α β α' β' : ℂ) (W : Mat) (h : (H W).det ≠ 0) :
    let Q := T^2+Y*(L+c+α)
    let A := companion Q (Y*β)
    let B := companion (T^2+Y*(L+c+α')) (Y*β')
    let hdot := scale (1/2) (rate A B W)
    let E := ((α'-α)*(W.a*(1+W.d)-W.b*W.c)+(β'-β)*W.c)/4
    combined A B W = companion (Q + Y*E/(H W).det)
      (Y*β + ddet (H W) hdot / (H W).det) := by
  dsimp only
  ext1 <;> simp only [combined,inv,scale,adj,prod,avg,companion,ddet,rate,sub] <;>
    field_simp <;> simp only [H,det,eye,avg] <;> ring

/-- The extra diagonal coefficient is minus the logarithmic derivative
of the multiplier μ. Here Ddot = YβD and hdot = (det H)dot. -/
theorem divergence (Y β D h hdot L : ℂ) (hd : D ≠ 0) (hh : h ≠ 0) :
    -(L^2*(Y*β*D*h+D*hdot))/(D*h)^2 +
      L^2/(D*h)*(Y*β+hdot/h) = 0 := by field_simp; ring

end Scalar
end KerrAdS
