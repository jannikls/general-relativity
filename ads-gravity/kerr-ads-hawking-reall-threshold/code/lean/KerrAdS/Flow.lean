module
public import KerrAdS.Reduction

/-! First-order calculus for actual matrix-valued functions in the dotted
coordinate. J, K and G are differentiated along a Taylor jet with ż = Y. -/
@[expose] public section
noncomputable section
namespace KerrAdS
namespace Scalar
open Mat

structure Flow (X : ℝ → Mat) (x : ℝ) (D : Mat) : Prop where
  a : HasDerivAt (fun z => (X z).a) D.a x
  b : HasDerivAt (fun z => (X z).b) D.b x
  c : HasDerivAt (fun z => (X z).c) D.c x
  d : HasDerivAt (fun z => (X z).d) D.d x

namespace Flow
variable {X Y : ℝ → Mat} {x : ℝ} {D E : Mat}

theorem unique (hx : Flow X x D) (hy : Flow X x E) : D = E :=
  Mat.ext (hx.a.unique hy.a) (hx.b.unique hy.b) (hx.c.unique hy.c) (hx.d.unique hy.d)

theorem det_rate (hx : Flow X x D) :
    HasDerivAt (fun z => (X z).det) (ddet (X x) D) x := by
  convert (hx.a.mul hx.d).sub (hx.b.mul hx.c) using 1
  · rfl
  · unfold ddet
    ring

theorem product (hx : Flow X x D) (hy : Flow Y x E) :
    Flow (fun z => X z ⬝ Y z) x (add (D ⬝ Y x) (X x ⬝ E)) := by
  constructor
  · convert (hx.a.mul hy.a).add (hx.b.mul hy.c) using 1
    · rfl
    · simp only [add,prod]
      ring
  · convert (hx.a.mul hy.b).add (hx.b.mul hy.d) using 1
    · rfl
    · simp only [add,prod]
      ring
  · convert (hx.c.mul hy.a).add (hx.d.mul hy.c) using 1
    · rfl
    · simp only [add,prod]
      ring
  · convert (hx.c.mul hy.b).add (hx.d.mul hy.d) using 1
    · rfl
    · simp only [add,prod]
      ring

theorem gauge_product {A B C : Mat} (hx : Flow X x (rate B C (X x)))
    (hy : Flow Y x (rate A B (Y x))) :
    Flow (fun z => X z ⬝ Y z) x (rate A C (X x ⬝ Y x)) := by
  convert hx.product hy using 1
  ext1 <;> simp only [add,sub,prod,rate] <;> ring

theorem inverse (hx : Flow X x D) (hn : (X x).det ≠ 0) :
    Flow (fun z => (X z).inv) x (scale (-1) ((X x).inv ⬝ D ⬝ (X x).inv)) := by
  have hd := hx.det_rate.inv hn
  constructor
  · convert hd.mul hx.d using 1
    · rfl
    · simp only [inv,scale,adj,prod,Pi.inv_apply]
      field_simp
      simp only [ddet,det]
      ring
  · convert hd.mul hx.b.neg using 1
    · rfl
    · simp only [inv,scale,adj,prod,Pi.inv_apply,Pi.neg_apply]
      field_simp
      simp only [ddet,det]
      ring
  · convert hd.mul hx.c.neg using 1
    · rfl
    · simp only [inv,scale,adj,prod,Pi.inv_apply,Pi.neg_apply]
      field_simp
      simp only [ddet,det]
      ring
  · convert hd.mul hx.a using 1
    · rfl
    · simp only [inv,scale,adj,prod,Pi.inv_apply]
      field_simp
      simp only [ddet,det]
      ring

theorem gauge_inverse {A B : Mat} (hx : Flow X x (rate A B (X x)))
    (hn : (X x).det ≠ 0) :
    Flow (fun z => (X z).inv) x (rate B A (X x).inv) := by
  convert hx.inverse hn using 1
  have aux : ∀ P Q R S : Mat,
      scale (-1) (P ⬝ sub (R ⬝ Q) (Q ⬝ S) ⬝ P) =
      sub (P ⬝ Q ⬝ S ⬝ P) (P ⬝ R ⬝ (Q ⬝ P)) := by
    intros
    ext1 <;> simp only [scale,sub,prod] <;> ring
  unfold rate
  rw [aux,inv_prod hn,prod_inv hn,id_prod,prod_id]

theorem average (hx : Flow X x D) :
    Flow (fun z => H (X z)) x (scale (1/2) D) := by
  constructor
  · simpa only [H,avg,scale,one_div,inv_mul_eq_div] using
      (hx.a.const_add eye.a).div_const 2
  · simpa only [H,avg,scale,one_div,inv_mul_eq_div] using
      (hx.b.const_add eye.b).div_const 2
  · simpa only [H,avg,scale,one_div,inv_mul_eq_div] using
      (hx.c.const_add eye.c).div_const 2
  · simpa only [H,avg,scale,one_div,inv_mul_eq_div] using
      (hx.d.const_add eye.d).div_const 2
end Flow

structure Moving (p : ℝ → Star.Jet) (x : ℝ) : Prop where
  v : HasDerivAt (fun z => (p z).v) ((p x).v*(p x).b) x
  b : HasDerivAt (fun z => (p z).b) ((p x).v*(2*(p x).c)) x
  c : HasDerivAt (fun z => (p z).c) ((p x).v*(3*(p x).d)) x
  d : HasDerivAt (fun z => (p z).d) ((p x).v*(4*(p x).e)) x
  e : HasDerivAt (fun z => (p z).e) 0 x
  t : HasDerivAt (fun z => (p z).t) ((p x).v*(p x).u) x
  u : HasDerivAt (fun z => (p z).u) ((p x).v*(2*(p x).w)) x
  w : HasDerivAt (fun z => (p z).w) 0 x
  L : HasDerivAt (fun z => (p z).L) 0 x

namespace Moving
variable {p : ℝ → Star.Jet} {x : ℝ}
theorem opposite (h : Moving p x) : Moving (fun z => (p z).opp) x := by
  refine ⟨h.v,h.b,h.c,h.d,h.e,?_,?_,?_,h.L⟩
  · simpa only [Star.Jet.opp,mul_neg] using! h.t.neg
  · simpa only [Star.Jet.opp,mul_neg] using! h.u.neg
  · simpa only [Star.Jet.opp,neg_zero] using! h.w.neg

theorem dJ (h : Moving p x) : Flow (fun z => J (p z)) x (scale (p x).v (Jprime (p x))) := by
  refine ⟨h.v,?_,h.t,?_⟩ <;> simp only [J,Jprime,scale,mul_zero] <;>
    exact hasDerivAt_const _ _

theorem dK (h : Moving p x) : Flow (fun z => K (p z)) x (scale (p x).v (Kprime (p x))) := by
  refine ⟨h.v,?_,?_,?_⟩
  · simp only [K,Kprime,scale,mul_zero]
    exact hasDerivAt_const _ _
  · simpa only [K,Kprime,scale,mul_sub] using! h.b.sub h.t
  · simp only [K,Kprime,scale,mul_zero]
    exact hasDerivAt_const _ _

theorem dG (h : Moving p x) : Flow (fun z => G (p z)) x (scale (p x).v (Gprime (p x))) := by
  constructor
  · convert (h.L.sub h.c).add (h.u.const_mul 3) using 1
    · rfl
    · simp only [Gprime,scale]
      ring
  · convert h.b.sub (h.t.const_mul 2) using 1
    · rfl
    · simp only [Gprime,scale]
      ring
  · convert (h.d.const_mul (-3)).add (h.w.const_mul 6) using 1
    · rfl
    · simp only [Gprime,scale]
      ring
  · convert (h.L.add h.c).add h.u using 1
    · rfl
    · simp only [Gprime,scale]
      ring

theorem dD (h : Moving p x) (hd : (G (p x)).det ≠ 0) :
    HasDerivAt (fun z => (G (p z)).det)
      ((p x).v * β (p x) * (G (p x)).det) x := by
  convert h.dG.det_rate using 1
  rw [mul_assoc,← trace_D hd]
  simp only [ddet,scale]
  ring

theorem dU (h : Moving p x) (hy : (p x).v ≠ 0) (hd : (G (p x)).det ≠ 0) :
    Flow (fun z => U (p z)) x (rate (raw (p x)) (system (p x)) (U (p x))) := by
  have hn : (J (p x)).det ≠ 0 := by simpa [J,det]
  have hi := h.dJ.inverse hn
  have hf := (hi.product h.dG).product h.dK
  convert hf using 1
  · rfl
  · have eq := half_gauge hy hd
    have aux (Y : ℂ) (P A B C D E F X : Mat) (he : P ⬝ A = eye)
        (hh : add (scale Y (B ⬝ (P ⬝ C ⬝ E))) (A ⬝ X) =
          scale Y (add (D ⬝ E) (C ⬝ F))) :
        X = add (add (scale (-1) (P ⬝ scale Y B ⬝ P) ⬝ C) (P ⬝ scale Y D) ⬝ E)
              (P ⬝ C ⬝ scale Y F) := by
      have hh' : A ⬝ X = sub (scale Y (add (D ⬝ E) (C ⬝ F)))
          (scale Y (B ⬝ (P ⬝ C ⬝ E))) := by
        rw [← hh]
        ext1 <;> simp only [sub,add] <;> ring
      have hx := congrArg (fun Z => P ⬝ Z) hh'
      rw [← prod_assoc,he,id_prod] at hx
      rw [hx]
      ext1 <;> simp only [prod,add,sub,scale] <;> ring
    exact aux _ _ _ _ _ _ _ _ _ (inv_prod hn) eq
end Moving
end Scalar
end KerrAdS
