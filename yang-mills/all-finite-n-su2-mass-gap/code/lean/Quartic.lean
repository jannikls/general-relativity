import Mathlib
namespace YM
open Finset
noncomputable section

-- Weights of a finite-rank projection on the specified low products.
-- Outside energy includes the whole remaining spectral sum.
theorem traceFill {ι : Type} [Fintype ι] (level weight : ι → ℝ)
    (last outside removed energy : ℝ)
    (ordered : ∀ i, level i ≤ last) (cap : ∀ i, weight i ≤ 1)
    (rest : last * (1 + ∑ i, (1 - weight i)) ≤ outside)
    (trace : removed + energy = outside + ∑ i, weight i * level i) :
    last + (∑ i, level i) - removed ≤ energy := by
  have h : (∑ i, (level i - weight i * level i)) ≤ ∑ i, last * (1 - weight i) := by
    apply sum_le_sum
    intro i _
    nlinarith [mul_nonneg (sub_nonneg.mpr (ordered i)) (sub_nonneg.mpr (cap i))]
  rw [← mul_sum, sum_sub_distrib] at h
  linarith

theorem radialQuartic (g r t y a b c e : ℝ)
    (h : 3*g + (2*g+r) + (2*g+t) + (g+2*r) + y -
      (3*a + (2*a+b) + (2*a+c) + (a+2*b)) ≤ e) :
    y + 8*(g-a) + 3*(r-b) + (t-c) ≤ e := by
  linarith

theorem markedQuartic (g r a p y u v s t e : ℝ)
    (h : (2*g+a) + (2*g+p) + (g+r+a) + y -
      ((2*u+s) + (2*u+t) + (u+v+s)) ≤ e) :
    y + 5*(g-u) + (r-v) + 2*(a-s) + (p-t) ≤ e := by
  linarith

theorem antisymmetric (g r t a b c y e : ℝ)
    (two : g+r ≤ a+b) (lower : y+2*(g-a)+(r-b)+(t-c) ≤ e) :
    y+4*(g-a)+3*(r-b)+(t-c) ≤ e := by
  linarith

-- The three pairings in the fourth moment of a uniform S² direction.
def fourth (i j k l : Fin 3) : ℝ :=
  ((if i = j then if k = l then 1 else 0 else 0) +
   (if i = k then if j = l then 1 else 0 else 0) +
   (if i = l then if j = k then 1 else 0 else 0)) / 15

theorem averageFourth (B C : Fin 3 → Fin 3 → ℝ) (sym : ∀ i j, C i j = C j i) :
    (∑ i, ∑ j, ∑ k, ∑ l, B i j * C k l * fourth i j k l) =
    ((∑ i, B i i) * (∑ j, C j j) + 2 * ∑ i, ∑ j, B i j * C i j) / 15 := by
  simp only [Fin.sum_univ_succ, fourth]
  norm_num
  rw [sym 1 0, sym 2 0, sym 2 1]
  ring

theorem colourExclusion {H : Type} [AddCommGroup H] [Module ℝ H]
    (overlap : H →ₗ[ℝ] ℝ) (average : H →ₗ[ℝ] H) (test u v : H)
    (invariant : ∀ t, overlap (average t) = overlap t)
    (formula : average test = (1/15 : ℝ) • (u + (2 : ℝ) • v))
    (hu : overlap u = 0) (hv : overlap v = 0) :
    overlap test = 0 := by
  rw [← invariant test, formula]
  simp [hu,hv]

end
end YM
