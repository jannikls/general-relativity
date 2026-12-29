module
public import KerrAdS.Radial
public import Mathlib.Analysis.Complex.Basic

/-! Composition and a direct no-pole argument using only the two horizon jets. -/
@[expose] public section
noncomputable section
namespace KerrAdS

/-- Adjugate composition on the two ordinary-point jets of the spin maps. -/
theorem adjugateComposition (A B C D v w : ℂ) :
    (D*(A*v+B*w)-B*(C*v+D*w), -C*(A*v+B*w)+A*(C*v+D*w)) =
    ((A*D-B*C)*v, (A*D-B*C)*w) := by
  apply Prod.ext <;> dsimp <;> ring

/-- Division by the nonzero composition constant preserves a factor of the
distance to the horizon. The function H is the regular quotient of the image. -/
theorem compositionFactor (C : ℂ) (hc : C ≠ 0) (v H : ℝ → ℂ)
    (h : ∀ x : ℝ, 0 < x → x < 1 → C*v x = (1-x : ℂ)*H x) :
    ∀ x : ℝ, 0 < x → x < 1 → v x = (1-x : ℂ)*(H x/C) := by
  intro x hx hx'
  rw [← mul_div_assoc, ← h x hx hx']
  field_simp

def obRe (a q t L : ℝ) := L^2-(b a)^2-12*a^2-12*q*t^2
def obIm (a q R t L : ℝ) := 2*R*t*(b a-3*q-3*a^2/q-4*L)

def A₀ (a q R t L : ℝ) : ℂ :=
  ↑(F'' a q 1/2-L) + ↑(6*R*t)*Complex.I
def A₁ (a q R t L : ℝ) : ℂ :=
  ↑(-F'' a q 1/2-L) + ↑(2*R*t)*Complex.I
def A₂ (a q R t : ℝ) : ℂ :=
  ↑(F''' a q 1/2) + ↑(6*R*t)*Complex.I

variable {a q R t L : ℝ}

set_option maxHeartbeats 1000000 in
theorem obstruction_identity (h : HR a q) (hR : R^2 = q) (t L : ℝ) :
    A₁ a q R t L*A₀ a q R t L + ↑(F' a q 1)*A₂ a q R t =
      (⟨obRe a q t L, obIm a q R t L⟩ : ℂ) := by
  have hq := h.q0
  apply Complex.ext <;>
    simp only [A₀,A₁,A₂,Complex.mul_re,Complex.mul_im,Complex.add_re,Complex.add_im,
      Complex.ofReal_re,Complex.ofReal_im,Complex.I_re,Complex.I_im,obRe,obIm,F',F'',F''']
  · have hi : 12*q*t^2 = 12*R^2*t^2 := by rw [hR]
    rw [hi]
    field_simp
    ring
  · field_simp
    ring

theorem obstruction_nonzero (h : HR a q) (hR : 0 < R)
    (ht : 0 ≤ t) (hL : offset a t ≤ L) (hz : t = 0 → 3+a^2 ≤ L) :
    (⟨obRe a q t L, obIm a q R t L⟩ : ℂ) ≠ 0 := by
  intro hc
  have hr : obRe a q t L = 0 := congrArg Complex.re hc
  have hi : obIm a q R t L = 0 := congrArg Complex.im hc
  have hq := h.q0
  have ha := h.a0
  have ha' := h.a1
  unfold obRe at hr
  unfold obIm at hi
  unfold offset at hL
  by_cases ht' : t = 0
  · have hL0 := hz ht'
    subst t
    unfold b at hr
    have hu : 0 ≤ L^2-(3+a^2)^2 := by nlinarith
    nlinarith
  · have hd : 0 < t := lt_of_le_of_ne ht (Ne.symm ht')
    have hl : b a-3*q-3*a^2/q-4*L = 0 :=
      (mul_eq_zero.mp hi).resolve_left (by positivity)
    have hq' : 0 ≤ 3*a^2/q := by positivity
    have hl' : L < b a := by unfold b at hl ⊢; nlinarith
    have hk : b a-6*a < L := by nlinarith
    have hk' : (b a)^2+12*a^2-(b a-6*a)^2 = 12*a*(1-a)^2 := by unfold b; ring
    have hp : 0 ≤ 12*a*(1-a)^2 := by positivity
    have hw : 0 < 12*q*t^2 := by positivity
    rcases le_total L 0 with hn | hn
    · nlinarith [mul_neg_of_neg_of_pos (show b a-6*a+L < 0 by linarith)
        (sub_pos.mpr hk)]
    · nlinarith [mul_pos (show 0 < b a+L by unfold b; positivity) (sub_pos.mpr hl')]

theorem horizon_slope (h : HR a q) : F' a q 1 < 0 := by
  have hy : a^2/q ≤ q := by
    apply (div_le_iff₀ h.q0).mpr
    nlinarith [h.a0,h.aq]
  unfold F' b
  linarith [h.q0,sq_nonneg a]

/-- At x=1, y=F exp(Φ) v₊ satisfies the differentiated equation as
well as the original one. These two relations force both horizon jets to vanish. -/
theorem noPole (h : HR a q) (hR : 0 < R) (hq : R^2 = q)
    (ht : 0 ≤ t) (hL : offset a t ≤ L) (hz : t = 0 → 3+a^2 ≤ L)
    {y y' : ℂ}
    (e₀ : ↑(F' a q 1)*y' = A₀ a q R t L*y)
    (e₁ : A₁ a q R t L*y'+A₂ a q R t*y = 0) :
    y = 0 ∧ y' = 0 := by
  have he : (A₁ a q R t L*A₀ a q R t L + ↑(F' a q 1)*A₂ a q R t)*y = 0 := by
    rw [add_mul, mul_assoc, ← e₀]
    calc
      _ = ↑(F' a q 1)*(A₁ a q R t L*y'+A₂ a q R t*y) := by ring
      _ = 0 := by rw [e₁, mul_zero]
  rw [obstruction_identity h hq] at he
  have hy := (mul_eq_zero.mp he).resolve_left (obstruction_nonzero h hR ht hL hz)
  rw [hy, mul_zero] at e₀
  exact ⟨hy,(mul_eq_zero.mp e₀).resolve_left (Complex.ofReal_ne_zero.mpr (horizon_slope h).ne)⟩

end KerrAdS
