module
public import Contours.Block
public import Contours.Colors

/-! Free radial Young parameter and a spin denominator obtained
before taking the supremum over angular weights. -/
@[expose] public section
namespace Contours

theorem radial_parameter {c x y e : ℝ} (hc : 0 < c)
    (hx : 0 ≤ x) (h : x ≤ y+e) (hy : 0 ≤ y) (he : 0 ≤ e) :
    c/(1+c) * x^2 - c*e^2 ≤ y^2 := by
  have ht := mul_nonneg (sub_nonneg.mpr h) (add_nonneg (add_nonneg hy he) hx)
  field_simp
  nlinarith only [mul_nonneg hc.le ht, sq_nonneg (y-c*e)]

theorem slots_parameter {k : ℕ} {c x N d bonus loss : ℝ} (y e : Fin k → ℝ)
    (hc : 0 < c) (hx : 0 ≤ x) (hN : 0 ≤ N) (hd : 0 ≤ d)
    (he : ∀ i, 0 ≤ e i) (hy : ∀ i, 0 ≤ y i) (h : ∀ i, x ≤ y i + e i*N)
    (hb : bonus ≤ c/(1+c)*((k:ℝ)*d)) (hl : c*d*(∑ i, e i^2) ≤ loss) :
    bonus*x^2 - loss*N^2 ≤ d * ∑ i, y i^2 := by
  have hw := Finset.sum_le_sum (s := Finset.univ)
    (fun i _ ↦ radial_parameter hc hx (h i) (hy i) (mul_nonneg (he i) hN))
  simp only [mul_pow, Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul,
    Finset.card_univ, Fintype.card_fin, ← Finset.mul_sum, ← Finset.sum_mul] at hw
  linarith only [mul_le_mul_of_nonneg_right hb (sq_nonneg x),
    mul_le_mul_of_nonneg_right hl (sq_nonneg N), mul_le_mul_of_nonneg_left hw hd]

theorem spin_gap {L S r m t d : ℝ} (hr : r^2 < 1)
    (ht : t^2 ≤ S^2-m^2) (hd : d^2 ≤ (1-r^2)*(L^2-S^2)) :
    (d+r*t)^2 ≤ L^2-m^2 := by
  have hp := sub_pos.mpr hr
  apply (mul_le_mul_iff_right₀ hp).mp
  linarith only [hd, mul_le_mul_of_nonneg_left ht hp.le,
    sq_nonneg ((1-r^2)*t-r*d)]

theorem spin_ratio {L S r m t N N' R : ℝ}
    (hn : 0 ≤ N) (hn' : 0 ≤ N') (hR : 0 ≤ R) (hr : 0 ≤ r) (ht : 0 ≤ t)
    (hr' : r^2 < 1) (hs : S^2 < L^2) (ht' : t^2 ≤ S^2-m^2)
    (hrot : L^2*N^2 ≤ m^2*N^2 + (R*N'+r*t*N)^2) :
    N ≤ R / Real.sqrt ((1-r^2)*(L^2-S^2)) * N' := by
  have hp := mul_pos (sub_pos.mpr hr') (sub_pos.mpr hs)
  let d := Real.sqrt ((1-r^2)*(L^2-S^2))
  have hd : 0 < d := Real.sqrt_pos.mpr hp
  have he := ModeBounds.angular_ratio hn hn' hR (mul_nonneg hr ht)
    (show r*t < d+r*t by linarith) (spin_gap hr' ht' (Real.sq_sqrt hp.le).le) hrot
  rw [add_sub_cancel_right] at he
  exact he

end Contours
