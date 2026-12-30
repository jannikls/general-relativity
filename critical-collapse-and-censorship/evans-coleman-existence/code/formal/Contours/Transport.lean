module
public import Contours.Secant
public import Contours.Current

/-! The derivative of the four-state flux from the transport system.
Interior tests can use either direct Schur pivots or interval secants. -/
@[expose] public section
namespace Contours
open ModeBounds Reduction Matrix Set

theorem star_derivative {v : ℝ → ℂ} {dv : ℂ} {x : ℝ} (h : HasDerivAt v dv x) :
    HasDerivAt (fun t ↦ star (v t)) (star dv) x :=
  Complex.conjCLE.toContinuousLinearMap.hasFDerivAt.comp_hasDerivAt x h

theorem real_derivative {v : ℝ → ℂ} {dv : ℂ} {x : ℝ} (h : HasDerivAt v dv x) :
    HasDerivAt (fun t ↦ (v t).re) dv.re x :=
  Complex.reCLM.hasFDerivAt.comp_hasDerivAt x h

theorem vector_derivative {W : ℝ → Form} {V : ℝ → State} {dW : Form} {dV : State} {x : ℝ}
    (hw : ∀ i j, HasDerivAt (fun t ↦ W t i j) (dW i j) x)
    (hv : ∀ i, HasDerivAt (fun t ↦ V t i) (dV i) x) (i : Four) :
    HasDerivAt (fun t ↦ (W t *ᵥ V t) i) ((dW *ᵥ V x + W x *ᵥ dV) i) x := by
  simp only [Pi.add_apply, mulVec, dotProduct, ← Finset.sum_add_distrib]
  exact HasDerivAt.fun_sum (fun j _ ↦ (hw i j).fun_mul (hv j))

noncomputable def fluxSlope (W dW : Form) (V dV : State) : ℂ :=
  star dV ⬝ᵥ (W *ᵥ V) + star V ⬝ᵥ (dW *ᵥ V + W *ᵥ dV)

theorem form_derivative {W : ℝ → Form} {V : ℝ → State} {dW : Form} {dV : State} {x : ℝ}
    (hw : ∀ i j, HasDerivAt (fun t ↦ W t i j) (dW i j) x)
    (hv : ∀ i, HasDerivAt (fun t ↦ V t i) (dV i) x) :
    HasDerivAt (fun t ↦ qform (W t) (V t)) (fluxSlope (W x) dW (V x) dV).re x := by
  apply real_derivative
  unfold fluxSlope
  simp only [dotProduct, ← Finset.sum_add_distrib, Pi.star_apply]
  exact HasDerivAt.fun_sum (fun i _ ↦ (star_derivative (hv i)).fun_mul (vector_derivative hw hv i))

noncomputable def transported (W dW A : Form) (p : ℝ) : Form := Aᴴ * W + (p • dW + W * A)

theorem flow_identity {V dV : State} {A : Form} {p : ℝ} (W dW : Form)
    (hv : p • dV = A *ᵥ V) :
    star V ⬝ᵥ (transported W dW A p *ᵥ V) = p • fluxSlope W dW V dV := by
  unfold transported fluxSlope
  rw [add_mulVec,add_mulVec,smul_mulVec,← mulVec_mulVec,← mulVec_mulVec,← hv,
    dotProduct_add, dotProduct_mulVec,← star_mulVec,← hv,
    star_smul,star_trivial,smul_dotProduct,mulVec_smul,← smul_add,dotProduct_smul,smul_add]

theorem transported_derivative {W : ℝ → Form} {V : ℝ → State} {dW : Form} {dV : State}
    {x p : ℝ} {A : Form} (hp : 0 < p)
    (hw : ∀ i j, HasDerivAt (fun t ↦ W t i j) (dW i j) x)
    (hv : ∀ i, HasDerivAt (fun t ↦ V t i) (dV i) x)
    (ha : p • dV = A *ᵥ V x) :
    HasDerivAt (fun t ↦ qform (W t) (V t))
      (qform (transported (W x) dW A p) (V x) / p) x := by
  rw [qform,flow_identity _ _ ha,Complex.smul_re,smul_eq_mul,mul_div_cancel_left₀ _ hp.ne']
  exact form_derivative hw hv

inductive PivotTest (B : Form) : Prop
  | direct (e : ChainFour ≃ Four) (hv : SchurPivots (B.submatrix e e))
  | secants (A : Form) (x lo hi : Fin 4 → ℝ) (box : SlopeBox)
    (ha : A.IsHermitian) (hb : B.IsHermitian)
    (hx : ∀ i, x i ∈ Icc (lo i) (hi i))
    (hs : ∀ i j k, ∀ z ∈ box i j k, ∀ w ∈ box i k j, (1/2:ℝ) • (z + star w) ∈ box i j k)
    (p : ∀ j k, EntryPath (A j k) (B j k) x (fun i ↦ box i j k))
    (e : ChainFour ≃ Four)
    (hv : ∀ D : Fin 4 → Form, (∀ i, (D i).IsHermitian) → (∀ i j k, D i j k ∈ box i j k) →
      ∀ b, SchurPivots ((model A D (corner lo hi b)).submatrix e e))

theorem PivotTest.minors {B : Form} (t : PivotTest B) : LeadingMinors B := by
  cases t with
  | direct e hv => exact SchurPivots.minors e hv
  | secants A x lo hi box ha hb hx hs p e hv => exact secant_minors ha hb hx hs p e hv


noncomputable def bulkForm (W dW A : Form) (x l : ℝ) : Form :=
  l • W + transported W dW A (x*l)

theorem flux_derivative {W : ℝ → Form} {V : ℝ → State} {dW : Form} {dV : State}
    {x l : ℝ} {A : Form} (hx : 0 < x) (hl : 0 < l)
    (hw : ∀ i j, HasDerivAt (fun t ↦ W t i j) (dW i j) x)
    (hv : ∀ i, HasDerivAt (fun t ↦ V t i) (dV i) x)
    (ha : (x*l) • dV = A *ᵥ V x) :
    HasDerivAt (fun t ↦ t * qform (W t) (V t))
      (qform (bulkForm (W x) dW A x l) (V x) / l) x := by
  have he := (hasDerivAt_id' x).fun_mul (transported_derivative (mul_pos hx hl) hw hv ha)
  convert he using 1
  unfold qform bulkForm
  rw [add_mulVec,smul_mulVec,dotProduct_add,dotProduct_smul,
    Complex.add_re,Complex.smul_re,smul_eq_mul]
  field_simp

end Contours
