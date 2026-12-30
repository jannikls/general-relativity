module
public import Contours.Local

/-! Signed ray crossing tested by the determinant of two consecutive
vertices. The cut for the endpoint arguments is the positive real ray. -/
@[expose] public section
namespace Contours

open Complex

noncomputable def orient (z w : ℂ) : ℝ := z.re * w.im - z.im * w.re

noncomputable def rayStep (z w : ℂ) : ℤ :=
  if z.im*w.im < 0 ∧ 0 < orient z w * (w.im-z.im) then
    (if 0 < w.im then 1 else -1)
  else 0

theorem wrap_unique {p a b : ℝ} {k n : ℤ} (hp : 0 < p) (h : a = b + k*(2*p))
    (h₁ : b + ((n:ℝ)-1)*(2*p) < a) (h₂ : a < b + ((n:ℝ)+1)*(2*p)) :
    a = b + n*(2*p) := by
  have he : n-1 < k := by
    have hu : (n:ℝ)-1 < k := (mul_lt_mul_iff_left₀ (by positivity : 0 < 2*p)).mp
      (by linarith)
    exact_mod_cast hu
  have hf : k < n+1 := by
    have hu : (k:ℝ) < n+1 := (mul_lt_mul_iff_left₀ (by positivity : 0 < 2*p)).mp
      (by linarith)
    exact_mod_cast hu
  rwa [show k = n by omega] at h

theorem wrap_exists {z w : ℂ} (hz : z ≠ 0) (hw : w ≠ 0) :
    ∃ k : ℤ, (w/z).arg = (-w).arg - (-z).arg + k*(2*Real.pi) := by
  have h : exp (log (w/z)) = exp (log (-w) - log (-z)) := by
    rw [exp_log (div_ne_zero hw hz), exp_sub, exp_log (neg_ne_zero.mpr hw),
      exp_log (neg_ne_zero.mpr hz), neg_div_neg_eq]
  obtain ⟨k,hk⟩ := exp_eq_exp_iff_exists_int.mp h
  refine ⟨k,?_⟩
  have hi := congrArg Complex.im hk
  simpa [log_im] using hi

theorem orient_arg {z w : ℂ} (hz : z ≠ 0) :
    (w/z).arg < 0 ↔ orient z w < 0 := by
  rw [arg_neg_iff,div_im,← sub_div,div_lt_iff₀ (normSq_pos.mpr hz),zero_mul]
  unfold orient
  rw [mul_comm w.im,mul_comm w.re]

theorem vertex_off_cut {z : ℂ} (h : z.im ≠ 0) : (-z).arg < Real.pi := by
  apply lt_of_le_of_ne (arg_le_pi _)
  apply slitPlane_arg_ne_pi
  exact Or.inr (by simpa using h)

theorem signed_chord {z w : ℂ} (hz : z.im ≠ 0) (hw : w.im ≠ 0)
    (hd : z.im*w.im < 0 → orient z w ≠ 0) :
    (w/z).arg = (-w).arg - (-z).arg + rayStep z w * (2*Real.pi) := by
  have hz' : z ≠ 0 := by intro h; exact hz (by rw [h,zero_im])
  have hw' : w ≠ 0 := by intro h; exact hw (by rw [h,zero_im])
  obtain ⟨k,hk⟩ := wrap_exists hz' hw'
  have ha := neg_pi_lt_arg (-z)
  have hb := vertex_off_cut hz
  have hc := neg_pi_lt_arg (-w)
  have he := vertex_off_cut hw
  have hf := neg_pi_lt_arg (w/z)
  have hg := arg_le_pi (w/z)
  have hs := orient_arg (w := w) hz'
  have hu : (-z).arg < 0 ↔ 0 < z.im := by rw [arg_neg_iff,neg_im,neg_lt_zero]
  have hv : (-w).arg < 0 ↔ 0 < w.im := by rw [arg_neg_iff,neg_im,neg_lt_zero]
  apply wrap_unique Real.pi_pos hk
    <;> unfold rayStep
    <;> rcases lt_or_gt_of_ne hz with hm|hm
    <;> rcases lt_or_gt_of_ne hw with hn|hn
  all_goals
    first
    | have hp := mul_pos hm hn
      simp only [hp.not_gt,false_and,ite_false,Int.cast_zero]
      linarith [hu.mpr hm,hv.mpr hn]
    | have hp := mul_pos_of_neg_of_neg hm hn
      simp only [hp.not_gt,false_and,ite_false,Int.cast_zero]
      linarith [not_lt.mp (hu.not.mpr hm.not_gt),not_lt.mp (hv.not.mpr hn.not_gt)]
    | have hp := mul_neg_of_neg_of_pos hm hn
      have h := not_lt.mp (hu.not.mpr hm.not_gt)
      have h' := hv.mpr hn
      have hy : 0 < w.im-z.im := by linarith
      simp only [hp,true_and,mul_pos_iff_of_pos_right hy,hn,ite_true]
      rcases lt_or_gt_of_ne (hd hp) with hq|hq
      · rw [ite_eq_right hq.not_gt,Int.cast_zero]
        linarith [hs.mpr hq]
      rw [ite_eq_left hq,Int.cast_one]
      linarith [not_lt.mp (hs.not.mpr hq.not_gt)]
    | have hp := mul_neg_of_pos_of_neg hm hn
      have h := hu.mpr hm
      have h' := not_lt.mp (hv.not.mpr hn.not_gt)
      have hy : w.im-z.im < 0 := by linarith
      simp only [hp,true_and,hn.not_gt,ite_false]
      rcases lt_or_gt_of_ne (hd hp) with hq|hq
      · rw [ite_eq_left (mul_pos_of_neg_of_neg hq hy), Int.cast_neg,Int.cast_one]
        linarith [hs.mpr hq]
      rw [ite_eq_right (mul_neg_of_pos_of_neg hq hy).not_gt,Int.cast_zero]
      linarith [not_lt.mp (hs.not.mpr hq.not_gt)]

end Contours
