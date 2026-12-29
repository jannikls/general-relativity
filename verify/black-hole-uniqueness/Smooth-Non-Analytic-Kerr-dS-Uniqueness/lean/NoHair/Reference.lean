module

public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring

@[expose] public section
noncomputable section
namespace NoHair
open Complex

def referenceV (Q P S Qr Pp Λ : ℝ) : ℝ :=
  -(Qr ^ 2) / (S * Q) - Pp ^ 2 / (S * P) - 6 * Λ

theorem reference_sign {Q P S Λ : ℝ} (Qr Pp : ℝ)
    (hq : 0 < Q) (hp : 0 < P) (hs : 0 < S) (hl : 0 < Λ) :
    referenceV Q P S Qr Pp Λ ≤ -6 * Λ ∧ -6 * Λ < 0 := by
  have h₁ : 0 ≤ Qr ^ 2 / (S * Q) := by positivity
  have h₂ : 0 ≤ Pp ^ 2 / (S * P) := by positivity
  unfold referenceV
  rw [neg_div]
  constructor <;> linarith

def radial (r a h M : ℝ) := (r ^ 2 + a ^ 2) * (1 - h * r ^ 2) - 2 * M * r
def angular (p a h : ℝ) := (a ^ 2 - p ^ 2) * (1 + h * p ^ 2)
def radialD (r a h M : ℝ) := 2 * r * (1 - h * (2 * r ^ 2 + a ^ 2)) - 2 * M
def angularD (p a h : ℝ) := 2 * p * (-1 + h * (a ^ 2 - 2 * p ^ 2))

/-- The Carter quartic cancellation multiplied by z, with w z³ = -M. -/
theorem quartic (r p a h M : ℝ) :
    let z := (r : ℂ) - I * p
    (radialD r a h M - I * angularD p a h) * z ^ 2 +
      2 * (angular p a h - (radial r a h M : ℂ)) * z +
      2 * (- (M : ℂ) + h * z ^ 3) * (↑(r ^ 2 + p ^ 2 : ℝ) : ℂ) = 0 := by
  dsimp only [radialD, angularD, radial, angular]
  apply Complex.ext <;> simp [pow_succ, Complex.mul_re, Complex.mul_im] <;> ring

/-- S V after evaluating the three contractions in (11) in the Carter coframe.
The y·X and (dz)² terms cancel on the reference only. -/
def scaledV (Q P S q₁ p₁ h M : ℝ) (z : ℂ) : ℂ :=
  let a₀ := -(q₁ : ℂ) / (2 * Q) + 1 / z
  let a₃ := -I * p₁ / (2 * P) + 1 / z
  4 * (-(Q : ℂ) * a₀ ^ 2 + P * a₃ ^ 2) -
  8 * (Q * a₀ - P * a₃) / z + (12 * (-(M : ℂ) / z ^ 3) - 6 * h) * S -
  2 * (q₁ - I * p₁) / z

theorem scaled_reduction (Q P S q₁ p₁ h M : ℝ) (z : ℂ)
    (hq : Q ≠ 0) (hp : P ≠ 0) (hs : S ≠ 0) (hz : z ≠ 0)
    (hc : (q₁ - I * p₁) * z ^ 2 + 2 * (P - (Q : ℂ)) * z +
      2 * (-(M : ℂ) + h * z ^ 3) * S = 0) :
    scaledV Q P S q₁ p₁ h M z / S = (referenceV Q P S q₁ p₁ (3*h) : ℂ) := by
  have iq : (Q : ℂ) ≠ 0 := by exact_mod_cast hq
  have ip : (P : ℂ) ≠ 0 := by exact_mod_cast hp
  have hS : (S : ℂ) ≠ 0 := by exact_mod_cast hs
  unfold scaledV referenceV
  push_cast
  field_simp
  ring_nf
  simp only [I_sq]
  linear_combination 24 * (Q : ℂ) * P * hc

theorem kerr_sign (r p a h M : ℝ) (hq : 0 < radial r a h M)
    (hp : 0 < angular p a h) (hs : 0 < r ^ 2 + p ^ 2) (hh : 0 < h) :
    let z := (r : ℂ) - I * p
    let V := scaledV (radial r a h M) (angular p a h) (r^2+p^2)
      (radialD r a h M) (angularD p a h) h M z / ↑(r^2+p^2 : ℝ)
    V.im = 0 ∧ V.re ≤ -6 * (3*h) ∧ -6 * (3*h) < 0 := by
  have hz : (r : ℂ) - I * p ≠ 0 := by
    intro e
    have hr := congrArg Complex.re e
    have hi := congrArg Complex.im e
    simp at hr hi
    simp [hr, hi] at hs
  dsimp only
  rw [scaled_reduction _ _ _ _ _ _ _ _ hq.ne' hp.ne' hs.ne' hz (quartic r p a h M)]
  exact ⟨rfl, reference_sign _ _ hq hp hs (by positivity)⟩
end NoHair
