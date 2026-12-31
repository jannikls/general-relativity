import Coupled
open Coupled Real
namespace Mut_tail_charge
theorem tail_charge {m p l a t h : ℝ} (hm : t*p ≤ m)
    (rate : a ≤ l) (price : l*m ≤ h+a*m) :
    (l+a)*t*p ≤ h := by
  linarith [mul_le_mul_of_nonneg_left hm (sub_nonneg.mpr rate)]
#print axioms tail_charge
end Mut_tail_charge

namespace Mut_binary_event
theorem binary_event {p q d B : ℝ} (hp : 0 < p) (hq : 0 < q)
    (test : -p*log q - log 2 ≤ d) (cap : d ≤ B) :
    exp (-(B-log 2)/p) ≤ q := by
  rw [← le_log_iff_exp_le hq, div_le_iff₀ hp]
  linarith
#print axioms binary_event
end Mut_binary_event

namespace Mut_price_chords
theorem price_chords {u v l : ℝ}
    (left : 0.9981^2 ≤ (1.00000040*u)^3)
    (right : 1.0019^2 ≤ (1.00000040*v)^3)
    (back : u ≤ 1 - 0.0019*l) (front : v ≤ 1 + 0.0019*l)
    (hu : 0 ≤ u) (hv : 0 ≤ v) :
    0.6663 < l ∧ l < 0.66709 := by
  constructor
  · by_contra! h
    have r : 1.00000040*v ≤ 1.00000040*(1+0.0019*0.66624) := by linarith
    linarith [pow_le_pow_left₀ (by positivity) r 3]
  · by_contra! h
    have r : 1.00000040*u ≤ 1.00000040*(1-0.0019*0.66709) := by linarith
    linarith [pow_le_pow_left₀ (by positivity) r 3]
#print axioms price_chords
end Mut_price_chords

namespace Mut_scaled_price
theorem scaled_price {l c g : ℝ}
    (hl : 0.66624 ≤ l) (hh : l ≤ 0.66709)
    (cl : 1.53795 ≤ c) (ch : c ≤ 4.65461)
    (hg : 0 ≤ g) (eq : 16*g^3 = (l*c)^3) :
    0.40670 < g ∧ g < 1.23224 := by
  have a : (0.66624:ℝ)*1.53795 ≤ l*c :=
    mul_le_mul hl cl (by norm_num) (by linarith)
  have b : l*c ≤ (0.66709:ℝ)*4.65461 :=
    mul_le_mul hh ch (by linarith) (by norm_num)
  constructor
  · by_contra! h
    linarith [pow_le_pow_left₀ hg h 3, pow_le_pow_left₀ (by norm_num) a 3]
  · by_contra! h
    linarith [pow_le_pow_left₀ (by norm_num) h 3, pow_le_pow_left₀ (by linarith) b 3]
#print axioms scaled_price
end Mut_scaled_price

namespace Mut_round_mean
theorem round_mean (n t : ℝ) :
    (1-t)*n + t*(n+1) = n-t := by ring
#print axioms round_mean
end Mut_round_mean

namespace Mut_round_var
theorem round_var (n t : ℝ) :
    (1-t)*(n-(n+t))^2 + t*(n+1-(n+t))^2 = t*(1+t) := by ring
#print axioms round_var
end Mut_round_var

namespace Mut_dense_saving
theorem dense_saving {n t : ℝ} (hn : 1 ≤ n) :
    t*(1-t) ≤ 0.15*(n+t) := by
  nlinarith [sq_nonneg (t-0.41)]
#print axioms dense_saving
end Mut_dense_saving

namespace Mut_count_variance
theorem count_variance (m v a b : ℝ) :
    m*(b-a^2)+v*a^2 = m*b+(m-v)*a^2 := by ring
#print axioms count_variance
end Mut_count_variance

namespace Mut_sparse_saving
theorem sparse_saving (x : ℝ) : x - x*(1-x) = x^3 := by ring
#print axioms sparse_saving
end Mut_sparse_saving

namespace Mut_tangent
theorem tangent {z x a : ℝ} (ha : z*a ≤ 1) :
    1-(z*a)^2 - 2*z*(1-z*a)*x < (max 0 (1-z*x))^2 := by
  rcases le_total 0 (1-z*x) with h | h
  · rw [max_eq_right h]
    nlinarith [sq_nonneg (z*a-z*x)]
  · rw [max_eq_left h]
    have h' := mul_nonneg (sub_nonneg.mpr ha) (neg_nonneg.mpr h)
    nlinarith [sq_nonneg (1-z*a)]
#print axioms tangent
end Mut_tangent

namespace Mut_slab
theorem slab {x k x₀ k₀ t t₀ H H₀ : ℝ}
    (xl : 0 ≤ x₀) (kl : 0 ≤ k₀) (h : H₀ ≤ H) (i : x₀ ≤ x)
    (j : k₀ ≤ k) (s : t₀ ≤ t)
    (test : 3.068 < H₀+x₀*k₀+0.204*(t₀-1)) :
    3.07 < H+x*k+0.204*(t-1) := by
  linarith [mul_le_mul i j kl (xl.trans i)]
#print axioms slab
end Mut_slab

namespace Mut_dual_average
theorem dual_average {n : ℕ} (p h k t : Fin n → ℝ)
    (hp : ∀ i, 0 ≤ p i) (one : ∑ i, p i = 1) (budget : ∑ i, p i * t i ≤ 1)
    (cell : ∀ i, 3.068 ≤ h i+k i+0.204*(t i-1)) :
    3.07 ≤ ∑ i, p i * (h i+k i) := by
  have a : ∑ i, p i * 3.272 ≤ ∑ i, (p i * (h i+k i) + p i*t i * 0.204) := by
    apply Finset.sum_le_sum
    intro i _
    have c := mul_le_mul_of_nonneg_left (cell i) (hp i)
    linarith
  rw [← Finset.sum_mul, one, Finset.sum_add_distrib, ← Finset.sum_mul] at a
  linarith
#print axioms dual_average
end Mut_dual_average

namespace Mut_predictor
theorem predictor {r e s a L p Z D : ℝ}
    (hz : Z = 1-p*e*L) (hd : D = s*Z^2 + r*e*Z) :
    s*Z^2 + r*e*(1-e*a) = D + r*e^2*(p*L+a) := by
  rw [hd,hz]
  ring
#print axioms predictor
end Mut_predictor

namespace Mut_blur_cancel
theorem blur_cancel {k b d : ℝ} (hb : b*(1+k*d) = k) (hk : k ≠ 0) :
    -(k-b)/k + b*d = 1 := by
  field_simp
  nlinarith
#print axioms blur_cancel
end Mut_blur_cancel

namespace Mut_barrier
theorem barrier {x s r a : ℝ} (hx : 0 < x)
    (h : x*(1-r^2) = 2*s*r) (ha : a*x < r) :
    a > 1 - r^2 - 2*(s-1/2)*r/x := by
  rw [lt_sub_iff_add_lt, add_comm, ← lt_sub_iff_add_lt, div_lt_iff₀ hx]
  nlinarith
#print axioms barrier
end Mut_barrier

namespace Mut_gain_norm
theorem gain_norm {v d a q : ℝ} (unit : a*d^2 = 1) :
    q-2*(v*d^2)*v + (v*d^2)^2*a = q+v^2*d^2 := by
  linear_combination (v^2*d^2)*unit
#print axioms gain_norm
end Mut_gain_norm

namespace Mut_gain_upgrade
theorem gain_upgrade {q v d : ℝ} (hv : v ≠ 0) (hd : d ≠ 0) :
    q - v^2*d^2 > q := by
  have h := sq_pos_of_ne_zero (mul_ne_zero hv hd)
  nlinarith
#print axioms gain_upgrade
end Mut_gain_upgrade

namespace Mut_bonus_identity
theorem bonus_identity (e b p t : ℝ) :
    b - p + (1-t)*e = e + (b-p+t*e) := by ring
#print axioms bonus_identity
end Mut_bonus_identity

namespace Mut_lower_component
theorem lower_component {C A M : ℝ} (hc : 0 ≤ C) (hm : 0 ≤ M)
    (w : 16*A^3 ≤ C^3*M^2)
    (a : 5.15360170 ≤ A) (m : M ≤ 24.53641830) :
    1.537955 < C := by
  by_contra! h
  have ha := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 5.15360170) a 3
  have he := mul_le_mul (pow_le_pow_left₀ hc h 3) (pow_le_pow_left₀ hm m 2)
    (sq_nonneg M) (by norm_num)
  linarith
#print axioms lower_component
end Mut_lower_component

namespace Mut_upper_component
theorem upper_component {C R E D P : ℝ}
    (frame : C ≤ R+E+D-0.342*(3.068-0.354*P))
    (record : R ≤ 2.67376995) (integral : E ≤ 2.60831000)
    (low : D ≤ 0.00000002) (price : P ≤ 3.48386887) :
    C < 4.44486 := by
  linarith
#print axioms upper_component
end Mut_upper_component

namespace Mut_envelope
theorem envelope {r F C W : ℝ} (w : 1.5379541 < W)
    (grid : W*(1-0.0000001) ≤ r) (sub : r ≤ F)
    (sup : F ≤ C) (hi : C < 4.65461) :
    1.53795 < r ∧ r ≤ F ∧ F ≤ C ∧ C < 4.65461 ∧
    (4.65461:ℝ)/1.53795 < 1.5 := by
  exact ⟨by linarith, sub, sup, hi, by norm_num⟩
#print axioms envelope
end Mut_envelope

namespace Mut_overlap
theorem overlap {x y : ℝ} (h : x^2+y^2 = 1) :
    (x+y)^2 ≤ 1 := by
  nlinarith [sq_nonneg (x-y)]
#print axioms overlap
end Mut_overlap

namespace Mut_cancellation
theorem cancellation (f a u v : ℝ) (h : a*u+f*v = 0) :
    (a+u)^2+(f+v)^2 = a^2+f^2+u^2+v^2 + 1 := by
  linarith
#print axioms cancellation
end Mut_cancellation

namespace Mut_localization
theorem localization {v : ℝ} (hv : 0 ≤ v) (hh : v ≤ 1/22500) :
    1+120*v^2+1000*v^4 ≤ (1.00000010:ℝ)^2 := by
  linarith [pow_le_pow_left₀ hv hh 2, pow_le_pow_left₀ hv hh 4]
#print axioms localization
end Mut_localization

namespace Mut_finite_ratio
theorem finite_ratio {C r F : ℝ} (lo : 1.53795 ≤ r)
    (gap : F ≤ r + 0.00000000001)
    (reverse : C ≤ 1.000000283*F + 0.0000001756) :
    C < 1.00000039*r := by
  linarith
#print axioms finite_ratio
end Mut_finite_ratio

namespace Mut_threshold
theorem threshold {S N H : ℝ} (hs : 10^26 ≤ S) (need : S ≤ H)
    (small : N < 10^24 → H ≤ 4.65461*10^24)
    (large : 10^24 ≤ N → H ≤ 4.65461*N) :
    S ≤ 4.4*N := by
  rcases lt_or_ge N (10^24) with h | h
  · linarith [small h]
  · exact need.trans (large h)
#print axioms threshold
end Mut_threshold

namespace Mut_kerr_clock
theorem kerr_clock {S L N f : ℝ} (hs : 0 < S) (hf : 0 < f)
    (cube : f*N^3 = S*L) (need : S ≤ 4.65461*N) :
    S^2 / 4.65461^3 ≤ L := by
  have a := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hs.le need 3) hf.le
  rw [mul_pow, mul_left_comm, cube] at a
  rw [div_le_iff₀ (by norm_num)]
  apply le_of_mul_le_mul_left _ hs
  linarith
#print axioms kerr_clock
end Mut_kerr_clock

namespace Mut_schwarzschild_clock
theorem schwarzschild_clock {S L N : ℝ} (hs : 0 < S) (cube : N^3 = S*L)
    (need : S ≤ 4.65461*N) : S^3 / 4.65461^3 ≤ L := by
  simpa using kerr_clock hs (show (0:ℝ) < 1 by norm_num) (by simpa using cube : 1*N^3 = S*L) need
#print axioms schwarzschild_clock
end Mut_schwarzschild_clock

namespace Mut_clock_exp
theorem clock_exp {L S f : ℝ} (h : f*S^2 / 4.65461^3 ≤ L) :
    exp (f*S^2 / 4.65461^3) ≥ exp L := exp_le_exp.mpr h
#print axioms clock_exp
end Mut_clock_exp

namespace Mut_exponent
theorem exponent :
    (0.00991631:ℝ) < 1 / 4.65461^3 ∧
    (1.66885:ℝ) < (5.52106/4.65461)^3 ∧
    (25000:ℝ) < (110.329517/4.65461)^3 := by norm_num
#print axioms exponent
end Mut_exponent

