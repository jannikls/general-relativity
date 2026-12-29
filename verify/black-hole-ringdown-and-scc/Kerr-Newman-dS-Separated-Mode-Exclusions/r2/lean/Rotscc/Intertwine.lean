module

public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Analysis.Calculus.Deriv.Inv
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Ring

/-! Rotating deformation of the static adjugate. Derivatives are with respect to X.
The suffix y denotes a prescribed derivative in the y coordinate, with dy/dX = f.
The functions and all the coefficient identities are allowed to be complex. -/
@[expose] public section
noncomputable section
namespace Rotscc

def psi (H V b W f : ℝ → ℂ) (X : ℝ) : ℂ :=
  H X * V X - b X * W X / f X

def chi (f R V d W : ℝ → ℂ) (X : ℝ) : ℂ :=
  -(f X * R X * V X) + d X * W X

def det (H d b R : ℝ → ℂ) (X : ℝ) : ℂ :=
  H X * d X - b X * R X

theorem psi_deriv {H V b W f R d : ℝ → ℂ} {X : ℝ} {ξ fy Hy c : ℂ}
    (hne : f X ≠ 0) (hf : HasDerivAt f (f X * fy) X)
    (hH : HasDerivAt H (f X * Hy) X)
    (hb : HasDerivAt b (-(f X * d X)) X)
    (hV : HasDerivAt V (ξ * V X + b X * W X / f X) X)
    (hW : HasDerivAt W ((f X)^2 * c * V X - ξ * W X) X)
    (he : H X = -2 * ξ - fy) (hr : R X = b X * c - Hy) :
    HasDerivAt (psi H V b W f) (ξ * psi H V b W f X + chi f R V d W X) X := by
  convert (hH.mul hV).sub ((hb.mul hW).div hf hne) using 1
  · rfl
  simp only [psi, chi, Pi.mul_apply, he, hr]
  field_simp
  ring

theorem chi_deriv {H V b W f R d : ℝ → ℂ} {X : ℝ} {ξ fy Ry dy c : ℂ}
    (hne : f X ≠ 0) (hf : HasDerivAt f (f X * fy) X)
    (hR : HasDerivAt R (f X * Ry) X) (hd : HasDerivAt d (f X * dy) X)
    (hV : HasDerivAt V (ξ * V X + b X * W X / f X) X)
    (hW : HasDerivAt W ((f X)^2 * c * V X - ξ * W X) X)
    (he : H X = -2 * ξ - fy) :
    HasDerivAt (chi f R V d W)
      (-ξ * chi f R V d W X + f X * R X * psi H V b W f X +
       (f X)^2 * (d X * c - Ry) * V X + f X * dy * W X) X := by
  convert ((hf.mul hR).mul hV).neg.add (hd.mul hW) using 1
  · rfl
  simp only [psi, chi, Pi.mul_apply, he]
  field_simp
  ring

theorem det_deriv {H d b R : ℝ → ℂ} {X : ℝ} {Hy dy Ry c : ℂ}
    (hH : HasDerivAt H Hy X) (hd : HasDerivAt d dy X)
    (hb : HasDerivAt b (-d X) X) (hR : HasDerivAt R Ry X)
    (hr : R X = b X * c - Hy) :
    HasDerivAt (det H d b R) ((d X * c - Ry) * b X + dy * H X) X := by
  convert (hH.mul hd).sub (hb.mul hR) using 1
  · rfl
  rw [hr]
  ring

theorem recover_without_division (H d b R V W f : ℝ → ℂ) (X : ℝ) (hne : f X ≠ 0) :
    d X * psi H V b W f X + b X * chi f R V d W X / f X = det H d b R X * V X ∧
    f X * R X * psi H V b W f X + H X * chi f R V d W X = det H d b R X * W X := by
  unfold psi chi det
  constructor <;> field_simp <;> ring

end Rotscc
