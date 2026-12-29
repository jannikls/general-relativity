import KdsAll.RightBentPhase
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

/-! Phase removal in (3) at arbitrary real two-jets. The two rows of the
rotation use C = cos φ and S = sin φ. The phase jets are l = φ′, r = φ″. -/
noncomputable section
namespace KdsAll.Gauge
set_option maxHeartbeats 900000

def rot (C S a b : ℝ) := C*a-S*b

/-- Equation (3) with the common sign reversed. -/
def radial (p p₁ q V a c X : ℝ) := p*X + p₁*c + (q^2/p-V)*a

/-- First two formal derivatives of the real component of exp(i φ) w,
in the moving frame. For the other component replace (a,b) by (b,-a). -/
def first (l b c : ℝ) := c-l*b
def second (l r a b d X : ℝ) := X-2*l*d-r*b-l^2*a

def divided (p p₁ s s₁ V σ a b c d X : ℝ) :=
  p*X + p₁*c - V*a - σ*(2*s*d+s₁*b)

variable {C S p p₁ q s s₁ V σ l r : ℝ}

/-- The rotating-frame residual before applying the phase rotation. -/
theorem remove (hp : p ≠ 0) (hσ : σ^2 = 1)
    (hl : p*l = σ*s) (hr : p*r+p₁*l = σ*s₁) (q V a b c d X : ℝ) :
    radial p p₁ q V a (first l b c) (second l r a b d X) =
    divided p p₁ s s₁ (V+(s^2-q^2)/p) σ a b c d X := by
  have he : p*l^2 = s^2/p := by
    rw [eq_div_iff hp]
    linear_combination (p*l+σ*s)*hl + s^2*hσ
  unfold radial first second divided
  rw [sub_div]
  linear_combination -2*d*hl - b*hr - a*he

/-- Both signs and both components, including the inverse implication.
No horizon value is divided by P. -/
theorem phase_removal (hcs : C^2+S^2 = 1) (hp : p ≠ 0) (hσ : σ^2 = 1)
    (hl : p*l = σ*s) (hr : p*r+p₁*l = σ*s₁) (q V a b c d X Y : ℝ) :
    (radial p p₁ q V (rot C S a b) (rot C S (first l b c) (first l (-a) d))
       (rot C S (second l r a b d X) (second l r b (-a) (-c) Y)) = 0 ∧
     radial p p₁ q V (rot C (-S) b a) (rot C (-S) (first l (-a) d) (first l b c))
       (rot C (-S) (second l r b (-a) (-c) Y) (second l r a b d X)) = 0) ↔
    (p*X + p₁*c = (V+(s^2-q^2)/p)*a + σ*(2*s*d+s₁*b) ∧
     p*Y + p₁*d = (V+(s^2-q^2)/p)*b - σ*(2*s*c+s₁*a)) := by
  have lin (a b c d X Y T : ℝ) :
      radial p p₁ q V (rot C T a b) (rot C T c d) (rot C T X Y) =
      rot C T (radial p p₁ q V a c X) (radial p p₁ q V b d Y) := by
    unfold radial rot
    ring
  have inv (u v : ℝ) : (rot C S u v = 0 ∧ rot C (-S) v u = 0) ↔ (u = 0 ∧ v = 0) := by
    unfold rot
    constructor
    · rintro ⟨hu,hv⟩
      constructor
      · linear_combination C*hu + S*hv - u*hcs
      · linear_combination -S*hu + C*hv - v*hcs
    · rintro ⟨rfl,rfl⟩
      simp
  rw [lin, lin _ _ _ _ _ _ (-S), inv,
    remove hp hσ hl hr, remove hp hσ hl hr]
  unfold divided
  constructor <;> rintro ⟨h₁,h₂⟩ <;> constructor <;> linarith

/-- At the comparison point the arbitrary phase cancels from the real
pairing. In fact cancellation holds even when its derivative is nonzero. -/
theorem matching_pair (hcs : C^2+S^2 = 1) (l a b c d : ℝ) :
    rot C S a b * rot C S (first l b c) (first l (-a) d) +
    rot C (-S) b a * rot C (-S) (first l (-a) d) (first l b c) = a*c+b*d := by
  unfold rot first
  linear_combination (a*c+b*d)*hcs

theorem matching_norm (hcs : C^2+S^2 = 1) (a b : ℝ) :
    (rot C S a b)^2 + (rot C (-S) b a)^2 = a^2+b^2 := by
  unfold rot
  linear_combination (a^2+b^2)*hcs


section ChainRule
variable {φ l a b c d : ℝ → ℝ} {y X Y r : ℝ}

/-- The first moving-frame jet is the derivative of the rotated component. -/
theorem first_derivative (hφ : HasDerivAt φ (l y) y)
    (ha : HasDerivAt a (c y) y) (hb : HasDerivAt b (d y) y) :
    HasDerivAt (fun t => rot (Real.cos (φ t)) (Real.sin (φ t)) (a t) (b t))
      (rot (Real.cos (φ y)) (Real.sin (φ y))
        (first (l y) (b y) (c y)) (first (l y) (-(a y)) (d y))) y := by
  convert (hφ.cos.mul ha).sub (hφ.sin.mul hb) using 1 <;> try rfl
  simp only [rot,first]
  ring

/-- Differentiate once more, with no restriction on the phase at y. -/
theorem second_derivative (hφ : HasDerivAt φ (l y) y) (hl : HasDerivAt l r y)
    (ha : HasDerivAt a (c y) y) (hb : HasDerivAt b (d y) y)
    (hc : HasDerivAt c X y) (hd : HasDerivAt d Y y) :
    HasDerivAt (fun t => rot (Real.cos (φ t)) (Real.sin (φ t))
        (first (l t) (b t) (c t)) (first (l t) (-(a t)) (d t)))
      (rot (Real.cos (φ y)) (Real.sin (φ y))
        (second (l y) r (a y) (b y) (d y) X)
        (second (l y) r (b y) (-(a y)) (-(c y)) Y)) y := by
  convert (hφ.cos.mul (hc.sub (hl.mul hb))).sub
    (hφ.sin.mul (hd.sub (hl.mul ha.neg))) using 1 <;> try rfl
  simp only [rot,second,Pi.sub_apply,Pi.mul_apply,Pi.neg_apply]
  ring

theorem phase_rates {p s : ℝ → ℝ} {p₁ s₁ σ : ℝ}
    (hp : HasDerivAt p p₁ y) (hs : HasDerivAt s s₁ y) (hne : p y ≠ 0) :
    p y * (σ*s y/p y) = σ*s y ∧
    p y * deriv (fun t => σ*s t/p t) y + p₁*(σ*s y/p y) = σ*s₁ := by
  refine ⟨mul_div_cancel₀ _ hne, ?_⟩
  have hd : HasDerivAt (fun t => σ*s t/p t) _ y := (hs.const_mul σ).div hp hne
  rw [hd.deriv]
  field_simp
  ring

end ChainRule
end KdsAll.Gauge
