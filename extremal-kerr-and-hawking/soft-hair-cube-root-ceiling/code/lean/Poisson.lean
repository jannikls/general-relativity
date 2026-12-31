import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

open Real
namespace Poisson

-- Orthogonalizing a second disk test removes a nonnegative amount of energy.
theorem residual (q v d : ℝ) :
    q - 2 * (v*d^2) * v + v^2*d^2 ≤ q := by
  nlinarith [sq_nonneg (v*d)]

-- Product spectrum after a classical erasure flag of probability 1-t.
theorem bonus_identity (e b p t : ℝ) :
    b - p + (1-t)*e = e + (b-p-t*e) := by ring

-- The crossing argument for the angular multiplier, with s = ℓ+1/2.
theorem barrier {x s r a : ℝ} (hx : 0 < x)
    (h : x*(1-r^2) = 2*s*r) (ha : a*x < r) :
    a < 1 - r^2 - 2*(s-1/2)*r/x := by
  rw [lt_sub_iff_add_lt, add_comm, ← lt_sub_iff_add_lt, div_lt_iff₀ hx]
  nlinarith

-- Entropy cost of using a broader conditional vMF reference.
theorem blur_cancel {k b d : ℝ} (hb : b*(1+k*d) = k) (hk : k ≠ 0) :
    -(k-b)/k + b*d = 0 := by
  field_simp
  nlinarith

-- Second moment at one degree after conditionally independent marked sampling.
theorem prediction {s n d : ℝ} (hs : 0 < s) (hn : 0 < n) (hd : 0 < d) :
    s*n*d/(s*n*d)^2 = 1/(s*n*d) := by
  field_simp

theorem lower_component {C A M : ℝ} (hc : 0 ≤ C) (hm : 0 ≤ M)
    (w : 16*A^3 ≤ C^3*M^2)
    (a : 2.36762291 ≤ A) (m : M ≤ 8.64512207) :
    1.4163538 < C := by
  by_contra! h
  have ha := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 2.36762291) a 3
  have he := mul_le_mul (pow_le_pow_left₀ hc h 3) (pow_le_pow_left₀ hm m 2)
    (sq_nonneg M) (by norm_num)
  linarith

theorem upper_component {C R E D : ℝ} (frame : C ≤ R+E+D)
    (record : R ≤ 2.23159483) (integral : E ≤ 3.28945966)
    (low : D ≤ 0.00000001) : C < 5.52106 := by
  linarith

theorem enclosure {C A M R E D : ℝ} (hc : 0 ≤ C) (hm : 0 ≤ M)
    (w : 16*A^3 ≤ C^3*M^2) (a : 2.36762291 ≤ A) (m : M ≤ 8.64512207)
    (frame : C ≤ R+E+D) (record : R ≤ 2.23159483)
    (integral : E ≤ 3.28945966) (low : D ≤ 0.00000001) :
    1.41635 < C ∧ C < 5.52106 ∧ (5.52106:ℝ)/1.41635 < 3.89810 := by
  have h := lower_component hc hm w a m
  exact ⟨by linarith, upper_component frame record integral low, by norm_num⟩

theorem finite_transfer {W r F C : ℝ} (h : 1.4163538 < W)
    (grid : W*(1-0.0000001) ≤ r) (sub : r ≤ F)
    (sup : F ≤ C) (hi : C < 5.52106) :
    1.41635 < r ∧ r ≤ F ∧ F < 5.52106 := by
  exact ⟨by linarith, sub, by linarith⟩

theorem clock {S L N : ℝ} (hs : 0 < S) (cube : N^3 = S*L)
    (need : S ≤ 5.52106*N) : S^2 / 5.52106^3 ≤ L := by
  have a := pow_le_pow_left₀ hs.le need 3
  rw [mul_pow, cube] at a
  rw [div_le_iff₀ (by norm_num)]
  apply le_of_mul_le_mul_left _ hs
  linarith

theorem exponent :
    (0.00594199:ℝ) < 1 / 5.52106^3 ∧
    (1.4061:ℝ) < (6.18531119/5.52106)^3 := by norm_num

-- Interval Green numerator after rescaling the half width to one.
theorem green_cap {x y t : ℝ} (hx : |x| ≤ 1) (hy : |y| ≤ 1)
    (ht : t^2 = (1-x^2)*(1-y^2)) : 1 - x*y + t ≤ 2 := by
  have bound : |x*y| ≤ 1 := by
    rw [abs_mul]
    exact (mul_le_mul hx hy (abs_nonneg _) zero_le_one).trans (by norm_num)
  have nonneg : 0 ≤ 1+x*y := by linarith [(abs_le.mp bound).1]
  by_contra! h
  have hlt : 1+x*y < t := by linarith
  have hs := pow_lt_pow_left₀ hlt nonneg (by decide : (2:ℕ) ≠ 0)
  nlinarith [sq_nonneg (x+y)]

theorem green_log {a b d : ℝ} (ha : 0 < a) (hd : 0 < d) (cap : a ≤ b) :
    log (a/d) ≤ log (b/d) := by
  exact log_le_log (by positivity) (div_le_div_of_nonneg_right cap hd.le)

theorem local_clock {S L N Q k : ℝ} (hs : 0 < S) (cube : N^3 = S*Q)
    (need : S ≤ 5.52106*N) (cost : Q ≤ L+k) :
    S^2 / 5.52106^3 - k ≤ L := by
  linarith [clock hs cube need]

-- Orthogonal extension in the real homogeneous norm.
theorem minimal_norm {e r y : ℝ} (h : y = e+r) (hr : 0 ≤ r) : e ≤ y := by
  linarith

theorem sector_injective {n : ℕ} :
    Function.Injective (fun i : Fin n => (i.val:ℝ)/((n:ℝ)+1)) := by
  intro i j h
  have h0 : (n:ℝ)+1 ≠ 0 := by positivity
  have h1 : (i.val:ℝ) = j.val := (div_left_inj₀ h0).mp h
  apply Fin.ext
  exact_mod_cast h1

theorem sector_escape (B : ℝ) : ∃ n : ℕ, 0 < n ∧ B < log (n:ℝ) := by
  obtain ⟨n, hn⟩ := exists_nat_gt (exp B)
  have hp := lt_trans (exp_pos B) hn
  exact ⟨n, by exact_mod_cast hp, (lt_log_iff_exp_lt hp).mpr hn⟩

theorem register {A B E u : ℝ} (sub : B ≤ A+E) (al : A-E ≤ B) (he : E ≤ u) :
    |B-A| ≤ u := by
  rw [abs_le]
  constructor <;> linarith

theorem uniform_entropy (n : ℕ) (hn : 0 < n) :
    (∑ _i : Fin n, -((n:ℝ)⁻¹ * log ((n:ℝ)⁻¹))) = log (n:ℝ) := by
  have hn' : 0 < (n:ℝ) := by exact_mod_cast hn
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, log_inv]
  field_simp

theorem finite_label_obstruction (B : ℝ) :
    ∃ n : ℕ, Function.Injective (fun i : Fin n => (i.val:ℝ)/((n:ℝ)+1)) ∧
    B < ∑ _i : Fin n, -((n:ℝ)⁻¹ * log ((n:ℝ)⁻¹)) := by
  obtain ⟨n, hn, h⟩ := sector_escape B
  exact ⟨n, sector_injective, by rw [uniform_entropy n hn]; exact h⟩

theorem detection {I N S L Q k : ℝ} (hs : 0 < S) (hi : 0 ≤ I)
    (access : I ≤ 5.52106*N) (norm : N^3 = S*Q) (bound : Q ≤ L+k) :
    I^3 ≤ 5.52106^3*S*(L+k) := by
  have h := pow_le_pow_left₀ hi access 3
  rw [mul_pow, norm] at h
  nlinarith [mul_le_mul_of_nonneg_left bound (show 0 ≤ (5.52106 : ℝ)^3*S by positivity)]

theorem variance_weight {s n d : ℝ} (hs : 0 < s) (hn : 0 < n) (hd : 0 < d)
    {k : ℕ} (p a : Fin k → ℝ) (mass : ∑ i, p i * (a i)^2 = d) :
    (∑ i, s*n*p i * (a i)^2)/(s*n*d)^2 = 1/(s*n*d) := by
  simp_rw [mul_assoc (s*n)]
  rw [← Finset.mul_sum, mass]
  exact prediction hs hn hd

theorem tail_charge {m p l a loss h : ℝ} (hm : 0 ≤ m) (hp : p ≤ m)
    (rate : 2*a ≤ l) (ha : 0 ≤ a)
    (price : l*m ≤ loss) (flag : loss ≤ h+a*m) :
    loss ≤ 2*h ∧ a*p ≤ h := by
  have t := mul_le_mul_of_nonneg_right rate hm
  have r := mul_le_mul_of_nonneg_left hp ha
  constructor <;> linarith

theorem finite_ratio {C r F : ℝ} (lo : 1.41635 ≤ r)
    (gap : F ≤ r + 0.000000001) (reverse : C ≤ 1.020137*F + 0.007) :
    C < 1.02508*r := by
  linarith

end Poisson
#print axioms Poisson.residual
#print axioms Poisson.bonus_identity
#print axioms Poisson.barrier
#print axioms Poisson.blur_cancel
#print axioms Poisson.prediction
#print axioms Poisson.lower_component
#print axioms Poisson.upper_component
#print axioms Poisson.enclosure
#print axioms Poisson.finite_transfer
#print axioms Poisson.clock
#print axioms Poisson.exponent
#print axioms Poisson.green_cap
#print axioms Poisson.green_log
#print axioms Poisson.local_clock
#print axioms Poisson.minimal_norm
#print axioms Poisson.sector_injective
#print axioms Poisson.sector_escape
#print axioms Poisson.register
#print axioms Poisson.uniform_entropy
#print axioms Poisson.finite_label_obstruction
#print axioms Poisson.detection
#print axioms Poisson.variance_weight
#print axioms Poisson.tail_charge
#print axioms Poisson.finite_ratio
