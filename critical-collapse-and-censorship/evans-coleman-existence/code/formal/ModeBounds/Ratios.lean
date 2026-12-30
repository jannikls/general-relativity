module
public import ModeBounds.Bridge

/-!
The transverse and vertical spin actions share the same Casimir
budget. The stronger lower bound retains this dependence.
-/
@[expose] public section
namespace ModeBounds

theorem spin_gap {L S N v a : ℝ} (hl : 0 < L) (hs : 0 ≤ S) (hsl : S ≤ L)
    (budget : v^2+a^2 ≤ (S*N)^2) :
    v^2 + (L*N - S/L*(S*N-a))^2 ≤ (L*N)^2 := by
  have hc : 0 ≤ 1 - (S/L)^2 := by
    exact sub_nonneg.mpr (pow_le_one₀ (div_nonneg hs hl.le) ((div_le_one hl).mpr hsl))
  have eq : (L*N)^2 - (v^2 + (L*N - S/L*(S*N-a))^2) =
      ((S*N)^2 - (v^2+a^2)) + (1 - (S/L)^2)*(S*N-a)^2 := by
    field_simp
    ring
  exact sub_nonneg.mp (eq.symm ▸ add_nonneg (sub_nonneg.mpr budget)
    (mul_nonneg hc (sq_nonneg _)))

theorem sharp_angular {L S N v a R r M : ℝ}
    (hl : 0 < L) (hs : 0 ≤ S) (hsl : S ≤ L) (hn : 0 ≤ N)
    (ha : 0 ≤ a) (hr : 0 ≤ r) (hR : 0 ≤ R) (hm : 0 ≤ M)
    (budget : v^2+a^2 ≤ (S*N)^2)
    (rotation : (L*N)^2 ≤ v^2 + (R*M + r*a)^2)
    (gap : 0 < L - max r (S/L) * S) :
    N ≤ R / (L - max r (S/L) * S) * M := by
  have hb : a ≤ S*N := by
    have := mul_nonneg hs hn
    nlinarith [sq_nonneg v]
  have h1 : L*N - S/L*(S*N-a) ≤ R*M+r*a := by
    have hi := spin_gap hl hs hsl budget
    have hy : 0 ≤ R*M+r*a := by positivity
    by_contra! h
    have ht := mul_pos (sub_pos.mpr h) (add_pos_of_pos_of_nonneg (hy.trans_lt h) hy)
    nlinarith
  have h2 := mul_le_mul_of_nonneg_left (sub_nonneg.mpr hb)
    (show 0 ≤ max r (S/L) - S/L from sub_nonneg.mpr (le_max_right _ _))
  have h3 := mul_le_mul_of_nonneg_right (le_max_left r (S/L)) ha
  rw [div_mul_eq_mul_div, le_div_iff₀ gap]
  linarith

theorem imaginary_floor {s : ℂ} {F : ℝ}
    (hs : HalfPlane s) (hσ : s.re < 89/10) (hf : 100 ≤ F) (ht : F ≤ ‖s‖) :
    F - 1 < |s.im| := by
  unfold HalfPlane at hs
  have hs2 : s.re^2 < 81 := by nlinarith
  have hF : F^2 ≤ ‖s‖^2 := by nlinarith
  rw [← Complex.normSq_eq_norm_sq, Complex.normSq_apply] at hF
  by_contra! h
  have hi := mul_self_le_mul_self (abs_nonneg _) h
  rw [← sq, sq_abs] at hi
  nlinarith

end ModeBounds
