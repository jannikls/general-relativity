import Tower
namespace KN
open Real
open scoped InnerProductSpace
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E] [NormedSpace ℝ E]

noncomputable def pair (u v : ℝ → E) (x : ℝ) : ℝ := (inner ℂ (u x) (v x)).re

theorem pair_deriv (u v : ℝ → E) (U V : E) (x : ℝ)
    (hu : HasDerivAt u U x) (hv : HasDerivAt v V x) :
    HasDerivAt (pair u v) (inner ℂ (u x) V + inner ℂ U (v x)).re x := by
  exact Complex.reCLM.hasFDerivAt.comp_hasDerivAt x (HasDerivAt.inner ℂ hu hv)

omit [NormedSpace ℝ E] in
theorem split_pair (u v H K R S : E) (a b : ℂ) :
    (inner ℂ u (b • v + K + S) + inner ℂ (a • u + H + R) v).re =
    ((starRingEnd ℂ) a+b).re*(inner ℂ u v).re + (inner ℂ u K + inner ℂ H v).re +
      (inner ℂ u S+inner ℂ R v).re + (-((starRingEnd ℂ) a+b).im)*(inner ℂ u v).im := by
  simp only [inner_add_left,inner_add_right,inner_smul_left,inner_smul_right,
    Complex.add_re,Complex.add_im,Complex.mul_re]
  ring

theorem pair_system (u v : ℝ → E) (H K R S : E) (a b : ℂ) (x : ℝ)
    (hu : HasDerivAt u (a • u x + H + R) x) (hv : HasDerivAt v (b • v x + K + S) x) :
    HasDerivAt (pair u v)
      (((starRingEnd ℂ) a+b).re*pair u v x + (inner ℂ (u x) K + inner ℂ H (v x)).re +
      (inner ℂ (u x) S+inner ℂ R (v x)).re +
      (-((starRingEnd ℂ) a+b).im)*(inner ℂ (u x) (v x)).im) x := by
  have t := pair_deriv u v _ _ x hu hv
  rw [split_pair] at t
  exact t

omit [NormedSpace ℝ E] in
theorem pair_error (u v R S : E) :
    |(inner ℂ u S+inner ℂ R v).re| ≤ ‖u‖*‖S‖+‖R‖*‖v‖ :=
  (Complex.abs_re_le_norm _).trans ((norm_add_le _ _).trans
    (add_le_add (norm_inner_le_norm _ _) (norm_inner_le_norm _ _)))

omit [NormedSpace ℝ E] in
theorem error_forms (u v R S : E) (a r D B C : ℝ) (ha : 0 ≤ a)
    (hr : 0 < r) (hd : 0 < D) (hl : D ≤ r^2)
    (hR : ‖R‖ ≤ 3*a/r^2*‖u‖+B*‖v‖) (hS : ‖S‖ ≤ 3*a/r^2*‖v‖+C*‖u‖/D) :
    |(inner ℂ u S+inner ℂ R v).re| ≤ (B+3*a/r)*‖v‖^2+(C+3*a/r)*(‖u‖^2/D) := by
  apply (pair_error u v R S).trans
  have g := split_diagonal a r D ‖u‖ ‖v‖ ha hr hd hl
  have l := mul_le_mul_of_nonneg_left hS (norm_nonneg u)
  have k := mul_le_mul_of_nonneg_right hR (norm_nonneg v)
  simp only [div_eq_mul_inv] at g l k ⊢
  linarith

theorem hilbert_barrier {ι : Type*} (z : ι → ℂ) (N : ι → ℝ)
    (u v : ℝ → E) (H K R S : E) (a b : ℂ) (w : ℝ → ℝ) (x μ D e r : ℝ)
    (hm : 0 ≤ μ) (hd : 0 < D) (hw : 0 < w x)
    (hz : Summable (fun i => ‖z i‖)) (hn : Summable N)
    (h : ∀ i, 2*√(μ/D)*‖z i‖ ≤ N i) (he : e ≤ 1) (hr : 0 ≤ r)
    (hb : r ≤ (1-e)*√(μ/D))
    (hpair : inner ℂ (u x) (v x) = ∑' i, z i)
    (hmain : (inner ℂ (u x) K + inner ℂ H (v x)).re = ∑' i, N i)
    (hp : |(inner ℂ (u x) S+inner ℂ R (v x)).re| ≤ e*∑' i, N i)
    (hc : |((starRingEnd ℂ) a+b).im| ≤ 2*r)
    (hu : HasDerivAt u (a • u x + H + R) x) (hv : HasDerivAt v (b • v x + K + S) x)
    (ht : HasDerivAt w (((starRingEnd ℂ) a+b).re*w x) x) :
    2*√((1-e)^2*μ/D-r^2)*|(pair u v/w) x| ≤ deriv (pair u v/w) x := by
  have ht' := pair_system u v H K R S a b x hu hv
  rw [hmain,hpair] at ht'
  apply barrier_deriv z N _ w x _ μ D e _ r _ hm hd hw hz hn h he hr hb hp _ _ ht' ht
  · apply phase_abs
    rw [abs_neg]
    exact hc
  · exact congrArg Complex.re hpair
end KN
