module
public import KerrAdS.SpinFlow

/-! Common divergence-form scalar ODE from the two raw radial systems. -/
@[expose] public section
noncomputable section
namespace KerrAdS
namespace Scalar
open Mat
open scoped ComplexConjugate

def P (j : Star.Jet) (s : ℂ) := combined (system j) (system j.opp) (W j s)
def m (j : Star.Jet) (s : ℂ) := mu j.L (G j).det (W j s)
def diag (u : ℂ) : Mat := ⟨1,0,0,u⟩
def transform (j : Star.Jet) (s : ℂ) := diag (m j s) ⬝ H (W j s) ⬝ U j
def scalar (j : Star.Jet) (s : ℂ) : Mat :=
  ⟨0,(m j s)⁻¹,m j s * (P j s).c,0⟩
def E (j : Star.Jet) (s : ℂ) : ℂ :=
  let Z := W j s
  ((α j.opp-α j)*(Z.a*(1+Z.d)-Z.b*Z.c)+(β j.opp-β j)*Z.c)/4
def V₀ (j : Star.Jet) (s : ℂ) := j.c + α j + E j s / (H (W j s)).det
def hdot (j : Star.Jet) (s : ℂ) :=
  scale (1/2) (rate (system j) (system j.opp) (W j s))

variable {j : Star.Jet} {s : ℂ}

theorem coefficients (hh : (H (W j s)).det ≠ 0) :
    P j s = companion (j.t^2+j.v*(j.L+V₀ j s))
      (j.v*β j + ddet (H (W j s)) (hdot j s) / (H (W j s)).det) := by
  have he := scalar_equation j.v j.t j.L j.c (α j) (β j) (α j.opp) (β j.opp) (W j s) hh
  have hB : system j.opp =
      companion (j.t^2+j.v*(j.L+j.c+α j.opp)) (j.v*β j.opp) := by
    simp [system,Star.Jet.opp]
  unfold P hdot
  rw [hB]
  unfold system
  rw [he]
  simp only [V₀,E]
  congr 1
  ring

theorem m_nonzero (hl : j.L ≠ 0) (hd : (G j).det ≠ 0) (hh : (H (W j s)).det ≠ 0) :
    m j s ≠ 0 := div_ne_zero (pow_ne_zero 2 hl) (mul_ne_zero hd hh)

theorem transform_det (hy : j.v ≠ 0) (hd : (G j).det ≠ 0)
    (hh : (H (W j s)).det ≠ 0) :
    (transform j s).det = j.L^2 := by
  unfold transform
  rw [det_prod,det_prod,half_det hy,show (diag (m j s)).det = m j s by simp [det,diag]]
  unfold m mu
  field_simp

theorem scalar_real (h : RealData j) (hr : conj s = s) (hy : j.v ≠ 0) (hs : s ≠ 0)
    (hsq : s^2 = j.cubic) (hd : (G j).det ≠ 0) (hh : (H (W j s)).det ≠ 0) :
    (scalar j s).bar = scalar j s ∧ conj (m j s) = m j s ∧ conj (V₀ j s) = V₀ j s := by
  obtain ⟨hp,hm⟩ := real_system h hr hy hs hsq hd hh
  change (P j s).bar = P j s at hp
  change conj (m j s) = m j s at hm
  have hc : conj (P j s).c = (P j s).c := congrArg Mat.c hp
  refine ⟨?_,hm,?_⟩
  · ext1 <;> simp [scalar,bar,hm,hc]
  · rw [coefficients hh] at hc
    simp only [companion,map_add,map_mul,map_pow,h.L,h.t,h.v,neg_sq] at hc
    exact add_left_cancel (mul_left_cancel₀ hy (add_left_cancel hc))

/-- The extra diagonal gauge turns (f, ḟ) into (f, μ ḟ). -/
theorem diag_rate (u Q b : ℂ) (hu : u ≠ 0) :
    rate (companion Q b) ⟨0,u⁻¹,u*Q,0⟩ (diag u) = ⟨0,0,0,-u*b⟩ := by
  ext1 <;> simp [rate,sub,prod,diag,companion,hu]

namespace Moving
variable {p : ℝ → Star.Jet} {x : ℝ}

theorem dH (h : Moving p x) (hy : (p x).v ≠ 0) (hs : s ≠ 0)
    (hd : (G (p x)).det ≠ 0) (hk : (G (p x).opp).det ≠ 0)
    (hh : (H (W (p x) s)).det ≠ 0) :
    Flow (fun z => H (W (p z) s)) x (rate (system (p x)) (P (p x) s) (H (W (p x) s))) := by
  convert (h.dW hy hs hd hk).average using 1
  unfold rate P
  rw [combined_gauge _ _ _ hh]
  ext1 <;> simp only [add,sub,rate] <;> ring

theorem dm (h : Moving p x) (hy : (p x).v ≠ 0) (hs : s ≠ 0)
    (hd : (G (p x)).det ≠ 0) (hk : (G (p x).opp).det ≠ 0)
    (hh : (H (W (p x) s)).det ≠ 0) :
    HasDerivAt (fun z => m (p z) s) (-m (p x) s * (P (p x) s).d) x := by
  have dh := (h.dW hy hs hd hk).average.det_rate
  convert (h.L.pow 2).div ((h.dD hd).mul dh) (mul_ne_zero hd hh) using 1
  · rfl
  · rw [coefficients hh]
    simp only [m,mu,companion,hdot,Pi.mul_apply,Pi.pow_apply]
    field_simp
    ring

theorem ddiag (h : Moving p x) (hy : (p x).v ≠ 0) (hl : (p x).L ≠ 0) (hs : s ≠ 0)
    (hd : (G (p x)).det ≠ 0) (hk : (G (p x).opp).det ≠ 0)
    (hh : (H (W (p x) s)).det ≠ 0) :
    Flow (fun z => diag (m (p z) s)) x
      (rate (P (p x) s) (scalar (p x) s) (diag (m (p x) s))) := by
  have hm := h.dm hy hs hd hk hh
  unfold scalar
  rw [coefficients hh] at hm ⊢
  erw [diag_rate _ _ _ (m_nonzero hl hd hh)]
  exact ⟨hasDerivAt_const _ _,hasDerivAt_const _ _,hasDerivAt_const _ _,hm⟩

theorem gauge (h : Moving p x) (hy : (p x).v ≠ 0) (hl : (p x).L ≠ 0) (hs : s ≠ 0)
    (hd : (G (p x)).det ≠ 0) (hk : (G (p x).opp).det ≠ 0)
    (hh : (H (W (p x) s)).det ≠ 0) :
    Flow (fun z => transform (p z) s) x
      (rate (raw (p x)) (scalar (p x) s) (transform (p x) s)) :=
  ((h.ddiag hy hl hs hd hk hh).gauge_product (h.dH hy hs hd hk hh)).gauge_product (h.dU hy hd)

/-- Two invertible transformations into the same divergence-form system.
Flow is entrywise HasDerivAt. The second row is the derivative of μ ḟ.
The result holds for complex data. See scalar_real for real coefficients. -/
theorem lemmaS (h : Moving p x) (hy : (p x).v ≠ 0) (hl : (p x).L ≠ 0) (hs : s ≠ 0)
    (hsq : s^2 = (p x).cubic)
    (hd : (G (p x)).det ≠ 0) (hk : (G (p x).opp).det ≠ 0)
    (hh : (H (W (p x) s)).det ≠ 0) :
    let j := p x
    (transform j s).det = j.L^2 ∧ (transform j.opp s).det = j.L^2 ∧
    scalar j s = scalar j.opp s ∧
    Flow (fun z => transform (p z) s) x
      (rate (raw j) (scalar j s) (transform j s)) ∧
    Flow (fun z => transform (p z).opp s) x
      (rate (raw j.opp) (scalar j s) (transform j.opp s)) := by
  dsimp only
  obtain ⟨hv,_⟩ := reversal hy hs hsq hd hk
  have he := congrArg det (avg_reverse hv)
  rw [det_prod] at he
  have hh' : (H (W (p x).opp s)).det ≠ 0 :=
    left_ne_zero_of_mul (he ▸ hh : (H (W (p x).opp s)).det * (W (p x) s).det ≠ 0)
  obtain ⟨hp,hm⟩ := common_system hy hs hsq hd hk hh
  have hscalar : scalar (p x) s = scalar (p x).opp s := by
    unfold scalar m P
    rw [hp,hm,opp_involutive]
    rfl
  refine ⟨transform_det hy hd hh,transform_det (j := (p x).opp) hy hk hh',
    hscalar,h.gauge hy hl hs hd hk hh,?_⟩
  rw [hscalar]
  exact h.opposite.gauge hy hl hs hk (by rw [opp_involutive]; exact hd) hh'

/-- Apply the gauge to two columns of solutions (the second may be zero). -/
theorem maps_solution (h : Moving p x) (hy : (p x).v ≠ 0) (hl : (p x).L ≠ 0) (hs : s ≠ 0)
    (hd : (G (p x)).det ≠ 0) (hk : (G (p x).opp).det ≠ 0)
    (hh : (H (W (p x) s)).det ≠ 0)
    {Z : ℝ → Mat} (hz : Flow Z x (raw (p x) ⬝ Z x)) :
    Flow (fun z => transform (p z) s ⬝ Z z) x
      (scalar (p x) s ⬝ (transform (p x) s ⬝ Z x)) := by
  convert (h.gauge hy hl hs hd hk hh).product hz using 1
  ext1 <;> simp only [rate,add,sub,prod] <;> ring

end Moving

/-- Clearing the two trace inverses in the matching determinant
reproduces the homogeneous quadratic, including vertical scalar jets. -/
theorem trace_determinant (A B : Mat) (u v : ℂ) (ha : A.det ≠ 0) (hb : B.det ≠ 0) :
    A.det*B.det*((A.inv.a*u+A.inv.b*v)*(B.inv.c*u+B.inv.d*v)-
      (B.inv.a*u+B.inv.b*v)*(A.inv.c*u+A.inv.d*v)) =
    (-v*A.a+u*A.c)*(-v*B.b+u*B.d)-(-v*A.b+u*A.d)*(-v*B.a+u*B.c) := by
  simp only [inv,scale,adj]
  field_simp
  ring

end Scalar
end KerrAdS
