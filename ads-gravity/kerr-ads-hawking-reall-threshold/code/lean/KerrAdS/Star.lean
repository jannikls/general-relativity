module
public import KerrAdS.Horizon
public import Mathlib.Tactic.LinearCombination

/-! Composition of the spin maps at an ordinary point. The coefficients
(v,b,c,d,e) and (t,u,w) are Taylor coefficients, not derivatives. -/
@[expose] public section
noncomputable section
namespace KerrAdS.Star

structure Jet where
  v : ℂ
  b : ℂ
  c : ℂ
  d : ℂ
  e : ℂ
  t : ℂ
  u : ℂ
  w : ℂ
  L : ℂ

namespace Jet

def opp (j : Jet) : Jet := { j with t := -j.t, u := -j.u, w := -j.w }

def shift (j : Jet) (s : ℂ) : Jet :=
  ⟨j.v+j.b*s+j.c*s^2+j.d*s^3+j.e*s^4, j.b+2*j.c*s+3*j.d*s^2+4*j.e*s^3,
    j.c+3*j.d*s+6*j.e*s^2, j.d+4*j.e*s,j.e,
    j.t+j.u*s+j.w*s^2, j.u+2*j.w*s,j.w,j.L⟩

/-- The first four coefficient equations of P₋₂ y = 0. -/
structure Rec (j : Jet) (y : ℕ → ℂ) : Prop where
  r₀ : 2*j.v*y 2+(2*j.t-j.b)*y 1+(j.c-3*j.u-j.L)*y 0 = 0
  r₁ : 6*j.v*y 3+4*j.t*y 2+(-j.c-j.u-j.L)*y 1+(3*j.d-6*j.w)*y 0 = 0
  r₂ : 12*j.v*y 4+3*(j.b+2*j.t)*y 3+(-j.c+j.u-j.L)*y 2-4*j.w*y 1+6*j.e*y 0 = 0
  r₃ : 20*j.v*y 5+8*(j.b+j.t)*y 4+(j.c+3*j.u-j.L)*y 3-
        (j.d+2*j.w)*y 2+2*j.e*y 1 = 0

def Y₀ (j : Jet) (p : ℂ) := j.v*p
def Y₁ (j : Jet) (p q : ℂ) := (j.b-j.t)*p+j.v*q
def Y₂ (j : Jet) (p q : ℂ) :=
  -(2*j.t-j.b)*j.Y₁ p q-(j.c-3*j.u-j.L)*j.Y₀ p
def Y₃ (j : Jet) (p q : ℂ) :=
  -2*j.t*j.Y₂ p q-j.v*(-j.c-j.u-j.L)*j.Y₁ p q-j.v*(3*j.d-6*j.w)*j.Y₀ p
def out₀ (j : Jet) (p q : ℂ) :=
  -(j.b+2*j.t)*j.Y₃ p q-j.v*(-j.c+j.u-j.L)*j.Y₂ p q+8*j.w*j.v^2*j.Y₁ p q-
    12*j.e*j.v^2*j.Y₀ p
def out₁ (j : Jet) (p q : ℂ) :=
  -(j.b+j.t)*j.out₀ p q-j.v*(j.c+3*j.u-j.L)*j.Y₃ p q+
    3*(j.d+2*j.w)*j.v^2*j.Y₂ p q-12*j.e*j.v^3*j.Y₁ p q

def A (j : Jet) := j.v*j.out₀ 1 0
def B (j : Jet) := j.v*j.out₀ 0 1
def C (j : Jet) := j.out₁ 1 0
def D (j : Jet) := j.out₁ 0 1

/-- The 2×2 action on the ordinary-point jet after clearing v³. -/
def Maps (j : Jet) (p q r s : ℂ) : Prop :=
  j.v^3*r = j.A*p+j.B*q ∧ j.v^3*s = j.C*p+j.D*q

set_option maxHeartbeats 1500000 in
theorem jet_action {j : Jet} {y : ℕ → ℂ} {p q : ℂ} (h : j.Rec y)
    (h₀ : y 0 = j.Y₀ p) (h₁ : y 1 = j.Y₁ p q) :
    j.Maps p q (24*j.v*y 4) (120*j.v*y 5+24*(j.b+j.t)*y 4) := by
  have h₂ : j.Y₂ p q = 2*j.v*y 2 := by
    unfold Y₂
    rw [← h₀,← h₁]
    linear_combination -h.r₀
  have h₃ : j.Y₃ p q = 6*j.v^2*y 3 := by
    unfold Y₃
    rw [← h₀,← h₁,h₂]
    linear_combination -j.v*h.r₁
  have h₄ : j.out₀ p q = 24*j.v^3*y 4 := by
    unfold out₀
    rw [← h₀,← h₁,h₂,h₃]
    linear_combination -2*j.v^2*h.r₂
  have h₅ : j.out₁ p q = j.v^3*(120*j.v*y 5+24*(j.b+j.t)*y 4) := by
    unfold out₁
    rw [← h₁,h₂,h₃,h₄]
    linear_combination -6*j.v^3*h.r₃
  constructor
  · rw [show j.v^3*(24*j.v*y 4) = j.v*j.out₀ p q by rw [h₄]; ring]
    unfold A B out₀ Y₃ Y₂ Y₁ Y₀
    ring
  · rw [← h₅]
    unfold C D out₁ out₀ Y₃ Y₂ Y₁ Y₀
    ring

set_option maxHeartbeats 1500000 in
theorem opposite_adjugate (j : Jet) :
    j.opp.A = j.D ∧ j.opp.B = -j.B ∧ j.opp.C = -j.C ∧ j.opp.D = j.A := by
  unfold A B C D out₁ out₀ Y₃ Y₂ Y₁ Y₀ opp
  refine ⟨?_,?_,?_,?_⟩ <;> dsimp only <;> ring

def det₃ (a b c d e f g h i : ℂ) := a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

/-- The determinant of the restriction of P₋₂ to the cubics. -/
def cubic (j : Jet) :=
  let a := j.c-3*j.u-j.L
  let b := 2*j.t-j.b
  let c := 2*j.v
  let d := 3*j.d-6*j.w
  let e := -j.c-j.u-j.L
  let f := 4*j.t
  let g := 6*j.v
  let h := 6*j.e
  let i := -4*j.w
  let k := -j.c+j.u-j.L
  let l := 3*(j.b+2*j.t)
  let m := 2*j.e
  let n := -(j.d+2*j.w)
  let o := j.c+3*j.u-j.L
  a*det₃ e f g i k l m n o - b*det₃ d f g h k l 0 n o + c*det₃ d e g h i l 0 m o

set_option maxHeartbeats 8000000 in
theorem spin_determinant (j : Jet) : j.A*j.D-j.B*j.C = j.v^6*j.cubic := by
  unfold A B C D out₁ out₀ Y₃ Y₂ Y₁ Y₀ cubic det₃
  ring

set_option maxHeartbeats 6000000 in
theorem translation_invariant (j : Jet) (s : ℂ) : (j.shift s).cubic = j.cubic := by
  unfold cubic det₃ shift
  dsimp only
  ring

theorem composition {j : Jet} {p q r s t u : ℂ}
    (hv : j.v ≠ 0) (h : j.Maps p q r s) (h' : j.opp.Maps r s t u) :
    t = j.cubic*p ∧ u = j.cubic*q := by
  obtain ⟨ha,hb,hc,hd⟩ := j.opposite_adjugate
  obtain ⟨hr,hs⟩ := h
  obtain ⟨ht,hu⟩ := h'
  rw [ha,hb] at ht
  rw [hc,hd] at hu
  change j.v^3*t = _ at ht
  change j.v^3*u = _ at hu
  constructor
  · apply mul_left_cancel₀ (pow_ne_zero 6 hv)
    rw [← mul_assoc, ← spin_determinant]
    linear_combination j.v^3*ht+j.D*hr-j.B*hs
  · apply mul_left_cancel₀ (pow_ne_zero 6 hv)
    rw [← mul_assoc, ← spin_determinant]
    linear_combination j.v^3*hu-j.C*hr+j.A*hs

theorem reverse_composition {j : Jet} {p q r s t u : ℂ}
    (hv : j.v ≠ 0) (h : j.opp.Maps p q r s) (h' : j.Maps r s t u) :
    t = j.cubic*p ∧ u = j.cubic*q := by
  have he : j.opp.opp = j := by simp [opp]
  have hc : j.opp.cubic = j.cubic := by
    unfold cubic det₃ opp
    dsimp only
    ring
  have hr := composition (j := j.opp) (u := u) (t := t) hv h (by rw [he]; exact h')
  rw [hc] at hr
  exact hr

end Jet

def horizonJet (a q R t L : ℝ) : Jet :=
  ⟨0,↑(F' a q 1),↑(F'' a q 1/2),↑(F''' a q 1/6),↑(a^2/q),
    0,↑(2*R*t)*Complex.I,↑(R*t)*Complex.I,↑L⟩

def spinJet (a q R t L x : ℝ) : Jet :=
  (horizonJet a q R t L).shift ↑(x-1)

theorem spin_coefficients (a q R t L x : ℝ) :
    spinJet a q R t L x =
    (⟨↑(F a q x),↑(F' a q x),↑(F'' a q x/2),↑(F''' a q x/6),↑(a^2/q),
      (↑(R*t*(x^2-1) : ℝ) : ℂ)*Complex.I,↑(2*R*t*x)*Complex.I,↑(R*t)*Complex.I,↑L⟩ : Jet) := by
  unfold spinJet horizonJet Jet.shift
  dsimp only
  unfold F F' F'' F'''
  push_cast
  congr 1 <;> ring

def obstruction (a q R t L : ℝ) := A₁ a q R t L*A₀ a q R t L + ↑(F' a q 1)*A₂ a q R t

theorem horizon_factorization (a q R t L : ℝ) :
    (horizonJet a q R t L).cubic = obstruction a q R (-t) L * obstruction a q R t L := by
  unfold Jet.cubic Jet.det₃ horizonJet obstruction A₀ A₁ A₂
  dsimp only
  push_cast
  ring

variable {a q R t L x : ℝ}

theorem synchronous_constant (h : HR a q) (hq : R^2 = q) (x t L : ℝ) :
    (spinJet a q R t L x).cubic = ↑(obRe a q t L ^ 2 + obIm a q R t L ^ 2) := by
  unfold spinJet
  rw [Jet.translation_invariant,horizon_factorization]
  unfold obstruction
  rw [obstruction_identity h hq,obstruction_identity h hq]
  have hr : obRe a q (-t) L = obRe a q t L := by unfold obRe; ring
  have hi : obIm a q R (-t) L = -obIm a q R t L := by unfold obIm; ring
  rw [hr,hi]
  apply Complex.ext <;>
    simp only [Complex.mul_re,Complex.mul_im,Complex.ofReal_re,Complex.ofReal_im] <;> ring

theorem synchronous_positive (h : HR a q) (hR : 0 < R)
    (ht : 0 ≤ t) (hL : offset a t ≤ L) (hz : t = 0 → 3+a^2 ≤ L) :
    0 < obRe a q t L ^ 2 + obIm a q R t L ^ 2 := by
  by_cases hr : obRe a q t L = 0
  · have hi : obIm a q R t L ≠ 0 := by
      intro hi
      exact obstruction_nonzero h hR ht hL hz (by rw [hr,hi]; rfl)
    exact add_pos_of_nonneg_of_pos (sq_nonneg _) (sq_pos_of_ne_zero hi)
  · exact add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero hr) (sq_nonneg _)

/-- The input field v has one explicit horizon factor once the composed
image has one. The two Maps hypotheses refer to the unscaled ordinary jets. -/
theorem synchronous_composition (h : HR a q) (hR : 0 < R) (hq : R^2 = q)
    (ht : 0 ≤ t) (hL : offset a t ≤ L) (hz : t = 0 → 3+a^2 ≤ L)
    {v H : ℝ → ℂ}
    (hm : ∀ x : ℝ, 0 < x → x < 1 → ∃ p r s u,
      (spinJet a q R t L x).opp.Maps (v x) p r s ∧
      (spinJet a q R t L x).Maps r s ((1-x : ℂ)*H x) u) :
    ∀ x : ℝ, 0 < x → x < 1 →
      v x = (1-x : ℂ)*(H x/↑(obRe a q t L ^ 2 + obIm a q R t L ^ 2)) := by
  apply compositionFactor _ (Complex.ofReal_ne_zero.mpr (synchronous_positive h hR ht hL hz).ne')
  intro x hx hx'
  obtain ⟨_,_,_,_,hf,hg⟩ := hm x hx hx'
  have hv : (spinJet a q R t L x).v ≠ 0 := by
    rw [spin_coefficients]
    exact Complex.ofReal_ne_zero.mpr (F_pos h hx.le hx').ne'
  have ht' := (Jet.reverse_composition hv hf hg).1
  rw [synchronous_constant h hq] at ht'
  exact ht'.symm

end KerrAdS.Star
