module

public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Rotscc.Phase
public import Mathlib.Analysis.Calculus.LocalExtr.Rolle
public import Mathlib.Analysis.InnerProductSpace.Calculus

/-! Exact signed and positive-metric multiplier identities in rescaled time. -/

@[expose] public section
namespace Rotscc
open Complex
open scoped ComplexConjugate

noncomputable def form (a b : ℝ) (d p q : ℂ) : ℝ :=
  a * ‖p‖ ^ 2 + b * ‖q‖ ^ 2 + 2 * (d * q * conj p).re

theorem form_square (a b : ℝ) (d p q : ℂ) :
    a * form a b d p q =
    ‖ofReal a * p + d * q‖ ^ 2 + (a * b - ‖d‖ ^ 2) * ‖q‖ ^ 2 := by
  simp only [form, Complex.sq_norm, normSq_apply, add_re, add_im, mul_re, mul_im, conj_re,
    conj_im, ofReal_re, ofReal_im]
  ring

theorem form_strict {a b : ℝ} {d p q : ℂ} (ha : a ≠ 0) (hd : 0 < a * b - ‖d‖ ^ 2)
    (hn : p ≠ 0 ∨ q ≠ 0) : 0 < a * form a b d p q := by
  rw [form_square]
  by_cases h : q = 0
  · have hp := hn.resolve_right (not_not.mpr h)
    subst q
    simp only [norm_zero, mul_zero, add_zero, zero_pow (two_ne_zero : (2 : ℕ) ≠ 0)]
    exact sq_pos_of_pos (norm_pos_iff.mpr (mul_ne_zero (ofReal_ne_zero.mpr ha) hp))
  · exact add_pos_of_nonneg_of_pos (sq_nonneg _)
      (mul_pos hd (sq_pos_of_pos (norm_pos_iff.mpr h)))

theorem form_positive {a b : ℝ} {d p q : ℂ} (ha : 0 < a) (hd : 0 < a * b - ‖d‖ ^ 2)
    (hn : p ≠ 0 ∨ q ≠ 0) : 0 < form a b d p q :=
  pos_of_mul_pos_right (form_strict ha.ne' hd hn) ha.le

theorem form_negative {a b : ℝ} {d p q : ℂ} (ha : a < 0) (hd : 0 < a * b - ‖d‖ ^ 2)
    (hn : p ≠ 0 ∨ q ≠ 0) : form a b d p q < 0 := by
  by_contra! h
  exact (not_le_of_gt (form_strict ha.ne hd hn)) (mul_nonpos_of_nonpos_of_nonneg ha.le h)

theorem signed_determinant {z : ℝ} (hz : 0 < z) (b : ℝ) (h k : ℂ) :
    z * (k.re - b) * (1/z + h.re + z * (k.re + b)) -
      ‖-(h + ofReal (2 * z * k.re)) / 2‖ ^ 2 =
    k.re - ‖h‖ ^ 2 / 4 - b * (1 + z * h.re) - z ^ 2 * b ^ 2 := by
  simp only [Complex.sq_norm, normSq_apply, div_ofNat_re, div_ofNat_im, neg_re, neg_im,
    add_re, add_im, ofReal_re, ofReal_im]
  field_simp
  ring

theorem metric_determinant {z : ℝ} (hz : 0 < z) (h k : ℂ) :
    z * k.re * (-1/z - h.re - z * k.re) -
      ‖-(h + I * ofReal (2 * z * k.im)) / 2‖ ^ 2 = -k.re - ‖h / 2 + ofReal z * k‖ ^ 2 := by
  simp only [Complex.sq_norm, normSq_apply, div_ofNat_re, div_ofNat_im, neg_re, neg_im,
    add_re, add_im, ofReal_re, ofReal_im, mul_re, mul_im, I_re, I_im]
  field_simp
  ring

theorem signed_identity {p q : ℝ → ℂ} {c h k : ℂ} {z x : ℝ} (b : ℝ) (hc : c.re = 1)
    (hp : HasDerivAt p (ofReal z * k * p x - (h + ofReal z * k) * q x) x)
    (hq : HasDerivAt q (ofReal z * k * p x - (c / ofReal z + h + ofReal z * k) * q x) x) :
    deriv (fun t => ‖p t‖ ^ 2 - ‖q t‖ ^ 2) x / 2 - z * b * (‖p x‖ ^ 2 - ‖q x‖ ^ 2) =
      form (z * (k.re - b)) (1/z + h.re + z * (k.re + b))
        (-(h + ofReal (2 * z * k.re)) / 2) (p x) (q x) := by
  rw [(hp.norm_sq.fun_sub hq.norm_sq).deriv]
  simp only [form, Complex.inner, Complex.sq_norm, normSq_apply, mul_re, mul_im, sub_re, sub_im,
    add_re, add_im, div_ofNat_re, div_ofNat_im, div_ofReal_re, div_ofReal_im,
    ofReal_re, ofReal_im, neg_re, neg_im, conj_re, conj_im, hc]
  ring

theorem metric_identity {p q : ℝ → ℂ} {c h k : ℂ} {z x : ℝ} (hc : c.re = 1)
    (hp : HasDerivAt p (ofReal z * k * p x - (h + ofReal z * k) * q x) x)
    (hq : HasDerivAt q (ofReal z * k * p x - (c / ofReal z + h + ofReal z * k) * q x) x) :
    deriv (fun t => ‖p t‖ ^ 2 + ‖q t‖ ^ 2) x / 2 =
      form (z * k.re) (-1/z - h.re - z * k.re)
        (-(h + I * ofReal (2 * z * k.im)) / 2) (p x) (q x) := by
  rw [(hp.norm_sq.fun_add hq.norm_sq).deriv]
  simp only [form, Complex.inner, Complex.sq_norm, normSq_apply, mul_re, mul_im, sub_re, sub_im,
    add_re, add_im, div_ofNat_re, div_ofNat_im, div_ofReal_re, div_ofReal_im,
    ofReal_re, ofReal_im, neg_re, neg_im, conj_re, conj_im, hc, I_re, I_im]
  ring

theorem signed_positive {p q : ℝ → ℂ} {c h k : ℂ} {z x b : ℝ} (hz : 0 < z)
    (hc : c.re = 1) (hn : p x ≠ 0 ∨ q x ≠ 0)
    (hp : HasDerivAt p (ofReal z * k * p x - (h + ofReal z * k) * q x) x)
    (hq : HasDerivAt q (ofReal z * k * p x - (c / ofReal z + h + ofReal z * k) * q x) x)
    (hb : 0 < 1/z + h.re + z * (k.re + b))
    (hd : 0 < k.re - ‖h‖ ^ 2 / 4 - b * (1 + z * h.re) - z ^ 2 * b ^ 2) :
    0 < deriv (fun t => ‖p t‖ ^ 2 - ‖q t‖ ^ 2) x / 2 - z * b * (‖p x‖ ^ 2 - ‖q x‖ ^ 2) := by
  rw [signed_identity b hc hp hq]
  rw [← signed_determinant hz b h k] at hd
  refine form_positive ?_ hd hn
  exact pos_of_mul_pos_left (lt_of_le_of_lt (sq_nonneg _) (sub_pos.mp hd)) hb.le

theorem metric_negative {p q : ℝ → ℂ} {c h k : ℂ} {z x : ℝ} (hz : 0 < z)
    (hc : c.re = 1) (hn : p x ≠ 0 ∨ q x ≠ 0)
    (hp : HasDerivAt p (ofReal z * k * p x - (h + ofReal z * k) * q x) x)
    (hq : HasDerivAt q (ofReal z * k * p x - (c / ofReal z + h + ofReal z * k) * q x) x)
    (hd : 0 < -k.re - ‖h / 2 + ofReal z * k‖ ^ 2) :
    deriv (fun t => ‖p t‖ ^ 2 + ‖q t‖ ^ 2) x / 2 < 0 := by
  have ha := neg_pos.mp (lt_of_le_of_lt (sq_nonneg _) (sub_pos.mp hd))
  rw [metric_identity hc hp hq]
  rw [← metric_determinant hz h k] at hd
  exact form_negative (mul_neg_of_pos_of_neg hz ha) hd hn

/-- An integrating factor with equal endpoint values rules out either
strict derivative sign over the entire period. -/
theorem periodic_weighted {l u z : ℝ} {w F b : ℝ → ℝ} (hlu : l < u)
    (hcon : ContinuousOn (fun t => w t * F t) (Set.Icc l u))
    (he : w l * F l = w u * F u)
    (hw : ∀ t ∈ Set.Ioo l u, w t ≠ 0 ∧ HasDerivAt w (-2 * z * b t * w t) t)
    (hf : ∀ t ∈ Set.Ioo l u, DifferentiableAt ℝ F t)
    (hstrict : ∀ t ∈ Set.Ioo l u, deriv F t / 2 - z * b t * F t ≠ 0) : False := by
  obtain ⟨t, ht, hzero⟩ := exists_deriv_eq_zero hlu hcon he
  rw [((hw t ht).2.fun_mul (hf t ht).hasDerivAt).deriv] at hzero
  apply hstrict t ht
  apply (mul_eq_zero.mp (show w t * (deriv F t / 2 - z * b t * F t) = 0 by
    linarith only [hzero])).resolve_left
  exact (hw t ht).1

end Rotscc
