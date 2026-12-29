module

public import Rotscc.Argument
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Positivity

/-!
The two escape functions, an exact finite-tilt bound and integral
absorption for the pulled-back equation. The contour and the ODE identity
are input hypotheses.
-/

public section
namespace Rotscc
open Complex Filter Topology MeasureTheory

/-- Write Q = s² on a zero-free allowed region and f s = X. -/
theorem escape_no_turn {f s : ℝ → ℝ} {x fp sp : ℝ}
    (hf : HasDerivAt f fp x) (hs : HasDerivAt s sp x)
    (he : ∀ᶠ y in 𝓝 x, f y * s y = y) :
    2 * fp * s x ^ 2 + f x * (2 * s x * sp) = 2 * s x := by
  have hd := (hf.fun_mul hs).unique ((hasDerivAt_id' x).congr_of_eventuallyEq he)
  nlinarith only [congrArg (fun w : ℝ => w * s x) hd]

/-- At either simple turn, f = σ |f|, d' = σ and f² Q = d + d².
The differentiated identity also applies at d = 0. -/
theorem escape_simple_turn {f Q d : ℝ → ℝ} {x fp qp σ : ℝ}
    (hf : HasDerivAt f fp x) (hq : HasDerivAt Q qp x) (hd : HasDerivAt d σ x)
    (he : ∀ᶠ y in 𝓝 x, f y ^ 2 * Q y = d y + d y ^ 2)
    (hsgn : σ * f x = |f x|) (hσ : σ ^ 2 = 1) (hne : f x ≠ 0) :
    2 * fp * Q x + f x * qp = (1 + 2 * d x) / |f x| := by
  have h := ((hf.fun_pow 2).fun_mul hq).unique
    ((hd.fun_add (hd.fun_pow 2)).congr_of_eventuallyEq he)
  norm_num at h
  rw [eq_div_iff (abs_ne_zero.mpr hne), ← hsgn]
  calc
    _ = σ * (2 * f x * fp * Q x + f x ^ 2 * qp) := by ring
    _ = σ * (σ + 2 * d x * σ) := by rw [h]
    _ = σ ^ 2 * (1 + 2 * d x) := by ring
    _ = _ := by rw [hσ, one_mul]

theorem escape_multiplier {f fp q qp c δ : ℝ}
    (hc : c = δ - 2 * fp) (he : δ + δ * q ≤ 2 * fp * q + f * qp) :
    δ ≤ 2 * fp + c ∧ δ ≤ f * qp - c * q := by
  subst c
  constructor <;> linarith

theorem kinetic_exact (α c fp : ℝ) :
    ((I + ofReal (α * c)) / (1 + I * ofReal (α * fp)) ^ 2).re =
      α * (2 * fp + c - c * (α * fp) ^ 2) / (1 + (α * fp) ^ 2) ^ 2 := by
  rw [div_re, map_pow, normSq_apply, ← add_div]
  simp only [sq, add_re, add_im, one_re, one_im, I_re, I_im, ofReal_re, ofReal_im,
    mul_im, mul_re, zero_mul, mul_zero, one_mul, add_zero, zero_add, sub_zero]
  ring

theorem kinetic_lower {α c fp δ : ℝ} (hα : 0 < α) (hδ : 0 < δ)
    (h1 : δ ≤ 2 * fp + c) (h2 : (α * fp) ^ 2 ≤ 1 / 4)
    (h3 : c * (α * fp) ^ 2 ≤ δ / 8) :
    α * δ / 2 ≤ ((I + ofReal (α * c)) / (1 + I * ofReal (α * fp)) ^ 2).re := by
  rw [kinetic_exact, le_div_iff₀ (by positivity)]
  have he : (1 + (α * fp) ^ 2) ^ 2 ≤ (5/4 : ℝ) ^ 2 :=
    pow_le_pow_left₀ (by positivity) (by linarith) 2
  calc
    _ ≤ α * δ / 2 * (5/4 : ℝ) ^ 2 := mul_le_mul_of_nonneg_left he (by positivity)
    _ = α * (25 * δ / 32) := by ring
    _ ≤ α * (2 * fp + c - c * (α * fp) ^ 2) := mul_le_mul_of_nonneg_left (by linarith) hα.le

theorem potential_lower {α c f qp q δ : ℝ} {E : ℂ}
    (hα : 0 < α) (h1 : δ ≤ f * qp - c * q)
    (h2 : (1 + |α * c|) * ‖E‖ ≤ α * δ / 2) :
    α * δ / 2 ≤ -((I + ofReal (α * c)) * (ofReal q + I * ofReal (α * f * qp) + E)).re := by
  have h3 : ((I + ofReal (α * c)) * E).re ≤ α * δ / 2 := by
    refine le_trans (Complex.re_le_norm _) ?_
    rw [norm_mul]
    refine le_trans (mul_le_mul_of_nonneg_right (norm_add_le _ _) (norm_nonneg E)) ?_
    simpa using h2
  have hm : -((I + ofReal (α * c)) * (ofReal q + I * ofReal (α * f * qp))).re =
      α * (f * qp - c * q) := by
    simp only [mul_re, mul_im, add_re, add_im, I_re, I_im, ofReal_re, ofReal_im]
    ring
  rw [mul_add _ _ E, add_re]
  linarith only [hm, h3, mul_le_mul_of_nonneg_left h1 hα.le]

theorem escape_absorb {α δ C ε U V : ℝ} (hα : 0 < α)
    (hc : 0 ≤ C * ε) (hsmall : C * ε < δ)
    (hn : 0 < U ^ 2 + V ^ 2)
    (he : α * δ / 2 * (U ^ 2 + V ^ 2) ≤ C * α * ε * U * V) : False := by
  have h1 := mul_lt_mul_of_pos_left (mul_lt_mul_of_pos_right hsmall hn) hα
  have h2 := mul_nonneg (mul_nonneg hα.le hc) (sq_nonneg (U - V))
  linarith only [h1, h2, he]

theorem escape_integral {α δ C ε U V err : ℝ} {u v A B : ℝ → ℝ}
    (hα : 0 < α) (hc : 0 ≤ C * ε) (hsmall : C * ε < δ)
    (hn : 0 < U ^ 2 + V ^ 2)
    (hu : Integrable (fun x => u x ^ 2)) (hv : Integrable (fun x => v x ^ 2))
    (hU : (∫ x, u x ^ 2) = U ^ 2) (hV : (∫ x, v x ^ 2) = V ^ 2)
    (hA : ∀ x, α * δ / 2 ≤ A x) (hB : ∀ x, α * δ / 2 ≤ B x)
    (hI : Integrable (fun x => A x * u x ^ 2 + B x * v x ^ 2))
    (hid : (∫ x, A x * u x ^ 2 + B x * v x ^ 2) + err = 0)
    (herr : |err| ≤ C * α * ε * U * V) : False := by
  apply escape_absorb hα hc hsmall hn
  calc
    _ = ∫ x, (α * δ / 2 * (u x ^ 2 + v x ^ 2)) := by
      rw [integral_const_mul, integral_add hu hv, hU, hV]
    _ ≤ ∫ x, A x * u x ^ 2 + B x * v x ^ 2 := by
      refine integral_mono ((hu.add hv).const_mul _) hI (fun x => ?_)
      dsimp only [Pi.add_apply, Pi.mul_apply]
      rw [mul_add]
      exact add_le_add (mul_le_mul_of_nonneg_right (hA x) (sq_nonneg _))
        (mul_le_mul_of_nonneg_right (hB x) (sq_nonneg _))
    _ = -err := eq_neg_of_add_eq_zero_left hid
    _ ≤ _ := (neg_le_abs _).trans herr

end Rotscc
