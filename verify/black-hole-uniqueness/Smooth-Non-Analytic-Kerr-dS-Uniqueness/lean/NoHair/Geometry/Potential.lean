module

public import NoHair.Model

@[expose] public section
noncomputable section
namespace NoHair.Geometry
open Complex

/-- Pullback by simultaneous reversal of the two orbit coordinates, in the
adapted orthonormal basis with vertical indices 0,3. -/
def reverseOrbit (v : Cov) : Cov := (-v.1,v.2.1,v.2.2.1,-v.2.2.2)

theorem flip_norm {x y : Cov} (hy : y = reverseOrbit x) : mink x x = mink y y := by
  rw [hy]
  simp [mink, reverseOrbit]

theorem symmetric (x y : Cov) : mink x y = mink y x := by unfold mink; ring

/-- Contractions of ∇U=xF+yH using F·H=-4 and F²=H²=0.
The two coefficients of W(∇U) are w x-f y and w y-f x. -/
def S₁ (x y : Cov) : ℂ := -4*(mink x y + mink y x)

def S₂ (w f : ℂ) (x y : Cov) : ℂ :=
  -4*(mink (scale w x - scale f y) y + mink (scale w y - scale f x) x)

theorem mixed_row (x y : Cov) (w f : ℂ) :
    mink y (scale (3*w) x - scale f y) = 3*w*mink x y - f*mink y y := by
  rw [symmetric, mink_sub, mink_scale, mink_scale]

theorem equal_rows {x y : Cov} (hy : y = reverseOrbit x) (w f : ℂ) :
    mink x (scale (3*w) y - scale f x) = mink y (scale (3*w) x - scale f y) := by
  rw [mixed_row, mixed_row, flip_norm hy, symmetric y x]

/-- Reflection is essential. There is no smallness or division by f here. -/
theorem coupling {x y : Cov} {w : ℂ} (f : ℂ) (hw : w ≠ 0) (hy : y = reverseOrbit x) :
    2*mink y (scale (3*w) x - scale f y)/(3*w) =
      -S₁ x y/6 - S₂ w f x y/(12*w) := by
  unfold S₁ S₂
  rw [mixed_row, mink_sub, mink_sub, mink_scale, mink_scale, mink_scale, mink_scale,
    flip_norm hy, symmetric y x]
  field_simp
  ring

/-- The other projected wave and the chain rule remove the last second
derivative of curvature. dw2 denotes the bilinear contraction (dw)². -/
theorem eliminate_box_z {x y : Cov} {w f h dw2 bw bz z : ℂ}
    (hw : w ≠ 0) (hy : y = reverseOrbit x)
    (huu : 2*bw - 2*(mink y (scale (3*w) x - scale f y) +
      mink x (scale (3*w) y - scale f x)) = 12*h*w + 12*w^2 - 4*f^2)
    (hchain : bz/z = -bw/(3*w) + 4*dw2/(9*w^2)) :
    bz/z = -(6*h*w + 6*w^2 - 2*f^2)/(3*w) + S₁ x y/6 + S₂ w f x y/(12*w)
      + 4*dw2/(9*w^2) := by
  rw [equal_rows hy] at huu
  rw [hchain]
  have hc := coupling f hw hy
  rw [show -(6*h*w + 6*w^2 - 2*f^2)/(3*w) + S₁ x y/6 + S₂ w f x y/(12*w) =
        -(6*h*w + 6*w^2 - 2*f^2)/(3*w) - (-S₁ x y/6 - S₂ w f x y/(12*w)) by ring,
      ← hc]
  congr 1
  field_simp
  linear_combination -huu / 2

/-- Rows of an arbitrary orbit basis written in an orthonormal Lorentz plane. -/
structure Basis where
  a : ℂ
  b : ℂ
  c : ℂ
  d : ℂ
  regular : a*d-b*c ≠ 0

def Basis.g₀₀ (B : Basis) : ℂ := -B.a^2+B.b^2
def Basis.g₀₁ (B : Basis) : ℂ := -B.a*B.c+B.b*B.d
def Basis.g₁₁ (B : Basis) : ℂ := -B.c^2+B.d^2
def Basis.detG (B : Basis) : ℂ := B.g₀₀*B.g₁₁ - B.g₀₁^2
def Basis.eval (B : Basis) (u v : ℂ) : ℂ × ℂ := (B.a*u+B.b*v, B.c*u+B.d*v)

def Basis.contract (B : Basis) (x y : ℂ × ℂ) : ℂ :=
  (B.g₁₁*x.1*y.1 - B.g₀₁*(x.1*y.2+x.2*y.1) + B.g₀₀*x.2*y.2) / B.detG

theorem gram_det (B : Basis) : B.detG = -(B.a*B.d-B.b*B.c)^2 := by
  unfold Basis.detG Basis.g₀₀ Basis.g₀₁ Basis.g₁₁
  ring

theorem gram_contract (B : Basis) (u v p q : ℂ) :
    B.contract (B.eval u v) (B.eval p q) = -u*p+v*q := by
  unfold Basis.contract
  rw [gram_det]
  apply (div_eq_iff (neg_ne_zero.mpr (pow_ne_zero 2 B.regular))).mpr
  simp only [Basis.eval, Basis.g₀₀, Basis.g₀₁, Basis.g₁₁]
  ring

/-- Half the contraction U^{ab}∇ₐL_b for a skew derivative in the
adapted frame. U^{01} = -1 and U^{23} = -i. -/
def halfSkew (d01 d10 d23 d32 : ℂ) : ℂ := (-d01+d10-I*d23+I*d32)/2

theorem connection (u v : ℂ) : halfSkew u (-u) v (-v) = -u-I*v := by
  unfold halfSkew
  ring

theorem connection_limits (s : ℂ) (hs : s^2=1) :
    (halfSkew s (-s) 0 0)^2 = 1 ∧ (halfSkew 0 0 s (-s))^2 = -1 := by
  rw [show halfSkew s (-s) 0 0 = -s by unfold halfSkew; ring,
    show halfSkew 0 0 s (-s) = -I*s by unfold halfSkew; ring,
    neg_sq, mul_pow, neg_sq, I_sq, hs]
  simp

/-- Quadratic orbit term, one term linear in the connection, and the
invariant scalar remainder. No absolute values in either orbit pairing. -/
def remainder (w h z bz dz2 s₁ s₂ : ℂ) : ℂ :=
  12*w - 6*h - 2*bz/z - 2*dz2/z^2 - s₁/6 - s₂/(12*w)

def V (B : Basis) (A J : ℂ × ℂ) (w h z bz dz2 s₁ s₂ : ℂ) : ℂ :=
  4*B.contract A A - 8/z*B.contract A J + remainder w h z bz dz2 s₁ s₂

variable {T : Type*} {p : T} {F : Frame T p} {z f : T → ℂ}

/-- Evaluation map from local jet data to invariant arguments of V.
The covector U(∇z,·) has orthonormal components (-z₁,-i z₂). -/
def atJet (B : Basis) (P : Projection F z f) : ℂ :=
  V B (B.eval P.a₀ P.a₃) (B.eval (-D (z ∘ F.e)) (-I*D (z ∘ F.f)))
    P.w P.h (z p) (box F z) (dotD F z z) (S₁ P.x P.y) (S₂ P.w (f p) P.x P.y)

theorem frame_free (B : Basis) (P : Projection F z f) (hy : P.y = reverseOrbit P.x) :
    potential P = atJet B P := by
  unfold atJet V remainder potential preV
  rw [P.row, coupling _ P.wne hy, gram_contract, gram_contract]
  ring

theorem equation (B : Basis) (P : Projection F z f) (hy : P.y = reverseOrbit P.x) :
    box F (weighted z f) + atJet B P * weighted z f p = 0 := by
  rw [← frame_free B P hy]
  exact projected_equation P

end NoHair.Geometry
