import Poisson
open Poisson Real
namespace Mut_finite_ratio
theorem finite_ratio {C r F : ℝ} (lo : 1.41635 ≤ r)
    (gap : F ≤ r + 0.000000001) (reverse : C ≤ 1.020137*F + 0.007) :
    C < 1.02*r := by
  linarith
#print axioms finite_ratio
end Mut_finite_ratio

namespace Mut_tail_charge
theorem tail_charge {m p l a loss h : ℝ} (hm : 0 ≤ m) (hp : p ≤ m)
    (rate : 2*a ≤ l) (ha : 0 ≤ a)
    (price : l*m ≤ loss) (flag : loss ≤ h+a*m) :
    loss ≤ h ∧ a*p ≤ h := by
  have t := mul_le_mul_of_nonneg_right rate hm
  have r := mul_le_mul_of_nonneg_left hp ha
  constructor <;> linarith
#print axioms tail_charge
end Mut_tail_charge

namespace Mut_residual
theorem residual (q v d : ℝ) :
    q - 2 * (v*d^2) * v + v^2*d^2 < q := by
  nlinarith [sq_nonneg (v*d)]
#print axioms residual
end Mut_residual

namespace Mut_barrier
theorem barrier {x s r a : ℝ} (hx : 0 < x)
    (h : x*(1-r^2) = 2*s*r) (ha : a*x < r) :
    a > 1 - r^2 - 2*(s-1/2)*r/x := by
  rw [lt_sub_iff_add_lt, add_comm, ← lt_sub_iff_add_lt, div_lt_iff₀ hx]
  nlinarith
#print axioms barrier
end Mut_barrier

namespace Mut_blur_cancel
theorem blur_cancel {k b d : ℝ} (hb : b*(1+k*d) = k) (hk : k ≠ 0) :
    -(k-b)/k + b*d = 1 := by
  field_simp
  nlinarith
#print axioms blur_cancel
end Mut_blur_cancel

namespace Mut_lower_component
theorem lower_component {C A M : ℝ} (hc : 0 ≤ C) (hm : 0 ≤ M)
    (w : 16*A^3 ≤ C^3*M^2)
    (a : 2.36762291 ≤ A) (m : M ≤ 8.64512207) :
    1.42 < C := by
  by_contra! h
  have ha := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 2.36762291) a 3
  have he := mul_le_mul (pow_le_pow_left₀ hc h 3) (pow_le_pow_left₀ hm m 2)
    (sq_nonneg M) (by norm_num)
  linarith
#print axioms lower_component
end Mut_lower_component

namespace Mut_upper_component
theorem upper_component {C R E D : ℝ} (frame : C ≤ R+E+D)
    (record : R ≤ 2.23159483) (integral : E ≤ 3.28945966)
    (low : D ≤ 0.00000001) : C < 5.30 := by
  linarith
#print axioms upper_component
end Mut_upper_component

namespace Mut_enclosure
theorem enclosure {C A M R E D : ℝ} (hc : 0 ≤ C) (hm : 0 ≤ M)
    (w : 16*A^3 ≤ C^3*M^2) (a : 2.36762291 ≤ A) (m : M ≤ 8.64512207)
    (frame : C ≤ R+E+D) (record : R ≤ 2.23159483)
    (integral : E ≤ 3.28945966) (low : D ≤ 0.00000001) :
    1.41635 < C ∧ C < 5.52106 ∧ (5.52106:ℝ)/1.41635 < 2.0 := by
  have h := lower_component hc hm w a m
  exact ⟨by linarith, upper_component frame record integral low, by norm_num⟩
#print axioms enclosure
end Mut_enclosure

namespace Mut_finite_transfer
theorem finite_transfer {W r F C : ℝ} (h : 1.4163538 < W)
    (grid : W*(1-0.0000001) ≤ r) (sub : r ≤ F)
    (sup : F ≤ C) (hi : C < 5.52106) :
    1.41636 < r ∧ r ≤ F ∧ F < 5.52106 := by
  exact ⟨by linarith, sub, by linarith⟩
#print axioms finite_transfer
end Mut_finite_transfer

namespace Mut_clock
theorem clock {S L N : ℝ} (hs : 0 < S) (cube : N^3 = S*L)
    (need : S ≤ 5.52106*N) : S^3 / 5.52106^3 ≤ L := by
  have a := pow_le_pow_left₀ hs.le need 3
  rw [mul_pow, cube] at a
  rw [div_le_iff₀ (by norm_num)]
  apply le_of_mul_le_mul_left _ hs
  linarith
#print axioms clock
end Mut_clock

namespace Mut_exponent
theorem exponent :
    (0.02:ℝ) < 1 / 5.52106^3 ∧
    (1.4061:ℝ) < (6.18531119/5.52106)^3 := by norm_num
#print axioms exponent
end Mut_exponent

namespace Mut_green_cap
theorem green_cap {x y t : ℝ} (hx : |x| ≤ 1) (hy : |y| ≤ 1)
    (ht : t^2 = (1-x^2)*(1-y^2)) : 1 - x*y + t ≤ 1 := by
  have bound : |x*y| ≤ 1 := by
    rw [abs_mul]
    exact (mul_le_mul hx hy (abs_nonneg _) zero_le_one).trans (by norm_num)
  have nonneg : 0 ≤ 1+x*y := by linarith [(abs_le.mp bound).1]
  by_contra! h
  have hlt : 1+x*y < t := by linarith
  have hs := pow_lt_pow_left₀ hlt nonneg (by decide : (2:ℕ) ≠ 0)
  nlinarith [sq_nonneg (x+y)]
#print axioms green_cap
end Mut_green_cap

namespace Mut_local_clock
theorem local_clock {S L N Q k : ℝ} (hs : 0 < S) (cube : N^3 = S*Q)
    (need : S ≤ 5.52106*N) (cost : Q ≤ L+k) :
    S^2 / 5.52106^3 + k ≤ L := by
  linarith [clock hs cube need]
#print axioms local_clock
end Mut_local_clock

namespace Mut_sector_escape
theorem sector_escape (B : ℝ) : ∃ n : ℕ, 0 < n ∧ B > log (n:ℝ) := by
  obtain ⟨n, hn⟩ := exists_nat_gt (exp B)
  have hp := lt_trans (exp_pos B) hn
  exact ⟨n, by exact_mod_cast hp, (lt_log_iff_exp_lt hp).mpr hn⟩
#print axioms sector_escape
end Mut_sector_escape

namespace Mut_uniform_entropy
theorem uniform_entropy (n : ℕ) (hn : 0 < n) :
    (∑ _i : Fin n, -((n:ℝ)⁻¹ * log ((n:ℝ)⁻¹))) = 2 * log (n:ℝ) := by
  have hn' : 0 < (n:ℝ) := by exact_mod_cast hn
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, log_inv]
  field_simp
#print axioms uniform_entropy
end Mut_uniform_entropy

namespace Mut_detection
theorem detection {I N S L Q k : ℝ} (hs : 0 < S) (hi : 0 ≤ I)
    (access : I ≤ 5.52106*N) (norm : N^3 = S*Q) (bound : Q ≤ L+k) :
    I^3 ≤ 5.52106^3*S*L := by
  have h := pow_le_pow_left₀ hi access 3
  rw [mul_pow, norm] at h
  nlinarith [mul_le_mul_of_nonneg_left bound (show 0 ≤ (5.52106 : ℝ)^3*S by positivity)]
#print axioms detection
end Mut_detection

namespace Mut_variance_weight
theorem variance_weight {s n d : ℝ} (hs : 0 < s) (hn : 0 < n) (hd : 0 < d)
    {k : ℕ} (p a : Fin k → ℝ) (mass : ∑ i, p i * (a i)^2 = d) :
    (∑ i, s*n*p i * (a i)^2)/(s*n*d)^2 = 1/(s*n*d^2) := by
  simp_rw [mul_assoc (s*n)]
  rw [← Finset.mul_sum, mass]
  exact prediction hs hn hd
#print axioms variance_weight
end Mut_variance_weight

