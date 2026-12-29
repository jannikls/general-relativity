module

public import Rotscc.Intertwine
public import Mathlib.Tactic.LinearCombination

/-! Elimination and removing the first derivative for the variable adjugate.
No division by the off-diagonal coupling coefficients is used. -/
@[expose] public section
noncomputable section
namespace Rotscc

theorem adjugate_error {H d b R V W f : ℝ → ℂ} {X : ℝ} (e dy : ℂ)
    (hf : f X ≠ 0) (hn : det H d b R X ≠ 0) :
    (f X)^2 * e * V X + f X * dy * W X =
    (f X)^2 * (e*d X + dy*R X) / det H d b R X * psi H V b W f X +
    f X * (e*b X + dy*H X) / det H d b R X * chi f R V d W X := by
  obtain ⟨h₁,h₂⟩ := recover_without_division H d b R V W f X hf
  apply mul_left_cancel₀ hn
  calc
    _ = (f X)^2 * e * (det H d b R X * V X) + f X * dy * (det H d b R X * W X) := by ring
    _ = _ := by
      rw [← h₁, ← h₂]
      field_simp
      ring

def reduced (p S : ℝ → ℂ) (X : ℝ) : ℂ := p X / S X

def velocity (p q S ξ L : ℝ → ℂ) (X : ℝ) : ℂ :=
  q X / S X + (ξ X - L X/2) * reduced p S X

theorem sqrt_deriv {S D : ℝ → ℂ} {X : ℝ} {S' L : ℂ}
    (hne : S X ≠ 0) (hs : HasDerivAt S S' X) (hd : HasDerivAt D (L*D X) X)
    (he : D = fun x => S x * S x) :
    HasDerivAt S (L/2*S X) X := by
  have hh : S' * S X + S X * S' = L * (S X * S X) := by
    subst D
    exact (hs.mul hs).unique hd
  have ht : S' = L/2*S X := by
    apply mul_right_cancel₀ hne
    linear_combination hh/2
  rwa [← ht]

theorem reduced_first {p q S ξ L : ℝ → ℂ} {X : ℝ}
    (hne : S X ≠ 0) (hs : HasDerivAt S (L X/2 * S X) X)
    (hp : HasDerivAt p (ξ X*p X + q X) X) :
    HasDerivAt (reduced p S) (velocity p q S ξ L X) X := by
  convert hp.div hs hne using 1
  · rfl
  unfold velocity reduced
  field_simp
  ring

theorem reduced_second {p q S ξ L : ℝ → ℂ} {X : ℝ} {A ξ' L' : ℂ}
    (hne : S X ≠ 0) (hs : HasDerivAt S (L X/2 * S X) X)
    (hp : HasDerivAt p (ξ X*p X + q X) X)
    (hq : HasDerivAt q (-ξ X*q X + A*p X + L X*q X) X)
    (hξ : HasDerivAt ξ ξ' X) (hL : HasDerivAt L L' X) :
    HasDerivAt (velocity p q S ξ L)
      (((ξ X)^2 + ξ' + A - ξ X*L X - L'/2 + (L X)^2/4) * reduced p S X) X := by
  convert (hq.div hs hne).add ((hξ.sub (hL.div_const 2)).mul (reduced_first hne hs hp)) using 1
  · rfl
  simp only [velocity, reduced, Pi.sub_apply]
  field_simp
  ring

end Rotscc
