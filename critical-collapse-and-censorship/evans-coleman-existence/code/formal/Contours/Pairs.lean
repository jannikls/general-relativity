module
public import Contours.Current

/-! Regularity of the polynomial multiplier at zero and the two cutoff
factors. E denotes an enclosure of (exp(u)-1)/u at the indicated argument. -/
@[expose] public section
namespace Contours

theorem acoustic_numerator {x r Zm P₁ P₂ Q₁ Q₂ E : ℝ}
    (h₁ : P₁ - 1 = x*Q₁) (h₂ : P₂ - 1 = x*Q₂) :
    let y := r*x
    let h := 1-y
    let w₂ := P₂*(1+7*x*E)
    w₂*(1+x^2*Zm) - P₁*h^3*(1+y) =
      x*(Q₂-Q₁ + 7*P₂*E + w₂*x*Zm + P₁*r*(2-2*y^2+y^3)) := by
  dsimp
  linear_combination h₂ - h₁

theorem acoustic_regular {x r Zm P₁ P₂ Q₁ Q₂ E d : ℝ}
    (h₁ : P₁ - 1 = x*Q₁) (h₂ : P₂ - 1 = x*Q₂)
    (hx : 0 < x) (hr : 0 < r) (hd : 0 < d) (hy : r*x < 1) :
    let y := r*x
    let h := 1-y
    let w₂ := P₂*(1+7*x*E)
    let U := (1+x^2*Zm)/((1+y)*h^2)
    (w₂*U - P₁*h)*(1+y)/(2*d*y) =
      (Q₂-Q₁ + 7*P₂*E + w₂*x*Zm + P₁*r*(2-2*y^2+y^3))/(2*d*r*h^2) := by
  have he := acoustic_numerator (r := r) (Zm := Zm) (E := E) h₁ h₂
  have hh := sub_pos.mpr hy
  dsimp at he ⊢
  field_simp [hh.ne']
  linear_combination (1 / (1-r*x)^2) * he

theorem light_numerator {x Zm P₀ P₃ P₄ Q₃ Q₄ b E₄ Eb : ℝ}
    (h₃ : P₃ - P₀ = x*Q₃) (h₄ : P₄ - P₀ = x*Q₄) :
    let w₃ := -P₃*(1+4*x*E₄)/16
    let w₄ := P₄*(1+b*x*Eb)/16
    16*(w₄*(1+x^2*Zm) + w₃*(1+x)) =
      x*(Q₄-Q₃ + P₄*b*Eb - 4*P₃*E₄ + 16*w₄*x*Zm + 16*w₃) := by
  dsimp
  linear_combination h₄ - h₃

theorem light_regular {x Zm P₀ P₃ P₄ Q₃ Q₄ b E₄ Eb d : ℝ}
    (h₃ : P₃ - P₀ = x*Q₃) (h₄ : P₄ - P₀ = x*Q₄)
    (hx : 0 < x) (hd : 0 < d) :
    let w₃ := -P₃*(1+4*x*E₄)/16
    let w₄ := P₄*(1+b*x*Eb)/16
    (w₄*(1+x^2*Zm) + w₃*(1+x))/(2*d*x) =
      (Q₄-Q₃ + P₄*b*Eb - 4*P₃*E₄ + 16*w₄*x*Zm + 16*w₃)/(32*d) := by
  dsimp
  field_simp
  linear_combination 32*(h₄ - h₃)

noncomputable def clipped (t : ℝ) :=
  if t ≤ 0 then 0 else if 1 ≤ t then 1 else 10*t^3-15*t^4+6*t^5

theorem clipped_range (t : ℝ) : 0 ≤ clipped t ∧ clipped t ≤ 1 := by
  unfold clipped
  split_ifs with h h' <;> try norm_num
  have hp : 0 ≤ t := le_of_not_ge h
  have hn : 0 ≤ 1-t := by linarith
  constructor
  · have hq : 0 ≤ 10-15*t+6*t^2 := by nlinarith [sq_nonneg (4*t-5)]
    linarith only [mul_nonneg (pow_nonneg hp 3) hq]
  have hq : 0 ≤ 1+3*t+6*t^2 := by positivity
  linarith only [mul_nonneg (pow_nonneg hn 3) hq]

theorem clipped_support {x : ℝ} (hh : 1 ≤ Real.sqrt 3*x) :
    clipped (10*x)*clipped ((56-100*x)/6) = 0 := by
  simp [clipped, (cutoff_support hh).2.le]

end Contours
