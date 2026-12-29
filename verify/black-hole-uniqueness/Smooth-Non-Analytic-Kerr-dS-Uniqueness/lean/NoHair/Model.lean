module

public import NoHair.Reference
public import NoHair.Chiral

@[expose] public section
noncomputable section
namespace NoHair
open Complex

/-- Type D cancels only the y·X and bilinear dz·dz pair. Both Bianchi rows
are needed here. -/
theorem typeD_coupling (X y : Cov) (r w z u v : ℂ)
    (hr : r^2 = 2) (hw : w ≠ 0) (hz : z ≠ 0)
    (hx : scale r (U X) = rootH (scale (-3*w/z) (0,u,v,0)))
    (hy : scale r (U (scale (3*w) y)) = rootF (scale (-3*w/z) (0,u,v,0))) :
    2*mink y X/(3*w) = 2*(u*u+v*v)/z^2 := by
  have H (a b : Cov) : mink (scale r (U a)) (scale r (U b)) = -2*mink a b := by
    simp only [mink, scale, U]
    ring_nf
    simp only [I_sq, hr]
    ring
  have G (d : ℂ) : mink (rootF (scale d (0,u,v,0))) (rootH (scale d (0,u,v,0))) =
      -2*d^2*(u*u+v*v) := by
    simp only [mink, scale, rootF, rootH]
    ring_nf
    simp only [I_sq]
    ring
  have e := H (scale (3*w) y) X
  rw [hx, hy, G, mink_scale] at e
  field_simp at e ⊢
  linear_combination e

theorem model_contractions (S Q P α β A B z w h R : ℂ)
    (ha : S*α^2 = Q) (hb : S*β^2 = P) :
    S * (4*(-(α*A)^2+(β*B)^2) - 8*(α*(α*A)-I*(-I*β)*(β*B))/z + 12*w-6*h - 2*R/z) =
    4*(-Q*A^2+P*B^2) - 8*(Q*A-P*B)/z + (12*w-6*h)*S - 2*(S*R)/z := by
  rw [← ha, ← hb]
  ring_nf
  simp only [I_sq]
  ring

/-- Evaluation of the very coefficient used on the unknown solution.
The model's frame components and scalar wave are explicit geometric inputs. -/
theorem model_sign {T : Type*} {p : T} {F : Frame T p} {z f : T → ℂ}
    (P : Projection F z f) (r t a M : ℝ) (α β : ℂ)
    (hq : 0 < radial r a P.h M) (hp : 0 < angular t a P.h)
    (hs : 0 < r^2+t^2) (hh : 0 < P.h)
    (hz : z p = (r : ℂ) - I*t) (hw : P.w = -(M : ℂ)/z p^3)
    (ha : ↑(r^2+t^2 : ℝ)*α^2 = radial r a P.h M)
    (hb : ↑(r^2+t^2 : ℝ)*β^2 = angular t a P.h)
    (h₁ : D (z ∘ F.e) = α) (h₂ : D (z ∘ F.f) = -I*β)
    (h₀ : P.a₀ = α*(-(radialD r a P.h M : ℂ)/(2*radial r a P.h M)+1/z p))
    (h₃ : P.a₃ = β*(-I*angularD t a P.h/(2*angular t a P.h)+1/z p))
    (hr : ↑(r^2+t^2 : ℝ)*box F z = radialD r a P.h M - I*angularD t a P.h)
    (hf : f p = 0) (hu : D (f ∘ F.e) = 0) (hv : D (f ∘ F.f) = 0)
    (hy : scale (↑(Real.sqrt 2)) (U (scale (3*P.w) P.y)) =
      rootF (scale (-3*P.w/z p) (0,D (z ∘ F.e),D (z ∘ F.f),0))) :
    (potential P).im = 0 ∧ (potential P).re ≤ -6*(3*P.h) ∧ -6*(3*P.h) < 0 := by
  have hx := P.bianchi
  have hzero : rootF (0,0,0,0) = 0 := by simp [rootF]
  rw [hf, hu, hv, mul_zero, mul_zero, hzero, sub_zero] at hx
  have hsq : (↑(Real.sqrt 2) : ℂ)^2 = 2 := by
    exact_mod_cast Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  have hc := typeD_coupling _ _ _ _ _ _ _ hsq P.wne P.zne hx hy
  have hS : (↑(r^2+t^2 : ℝ) : ℂ) ≠ 0 := ofReal_ne_zero.mpr hs.ne'
  have H : potential P = scaledV (radial r a P.h M) (angular t a P.h) (r^2+t^2)
      (radialD r a P.h M) (angularD t a P.h) P.h M (z p) / ↑(r^2+t^2 : ℝ) := by
    apply (eq_div_iff hS).mpr
    rw [mul_comm]
    unfold potential preV dotD
    rw [hc, add_sub_right_comm, add_sub_cancel_right, h₀, h₃, h₁, h₂]
    rw [model_contractions _ _ _ _ _ _ _ _ _ _ _ ha hb, hr, hw]
    rfl
  rw [H, hz]
  exact kerr_sign r t a P.h M hq hp hs hh
end NoHair
