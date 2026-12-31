import Ceiling
open Memory Real Finset
set_option maxHeartbeats 800000
namespace Mut_coefficient
theorem coefficient (G h L F W n c : ℝ) (hp : 0 < G) (hh : 0 < h) (hw : 0 < W)
    (hc : W * c^2 = 2 * (16 * π * G * F)^2)
    (hn : 32 * π^2 * G * h * n = c^2 * L) :
    n = 8 * G * F^2 * L / (h * W) := by
  have hp' := Real.pi_pos
  apply (eq_div_iff (by positivity : h*W ≠ 0)).2
  apply mul_left_cancel₀ (show 32 * π^2 * G ≠ 0 by positivity)
  linear_combination W * hn + L * hc
end Mut_coefficient

namespace Mut_spectrum
theorem spectrum (l : ℝ) (hl : 2 ≤ l) :
    2*l^4 ≤ (l-1)*l*(l+1)*(l+2) ∧
    (l^2+l-2)^2 ≤ (l-1)*l*(l+1)*(l+2) := by
  constructor
  · have h : 0 ≤ l * ((2*l+3)*(l-2)+4) := by
      have : 0 ≤ l := by linarith
      have : 0 ≤ l-2 := by linarith
      positivity
    linarith
  · nlinarith
end Mut_spectrum

namespace Mut_tile
theorem tile (l : ℝ) :
    (l^2+l-2) - (2*l+1)/2 = l^2-3/2 ∧
    (l^2+l-2) + (2*l+1)/2 = (l+1)^2-5/2 := by
  constructor <;> ring
end Mut_tile

namespace Mut_finite_ceiling
theorem finite_ceiling (B D : ℝ) (b : 0 ≤ B) (d : 0 ≤ D)
    (hi lo : ℕ → ℝ) (n : ℕ)
    (h : ∀ k, hi k ≤ B/2^k * log (1+8^k) + 3*D*4^k * log (1+1/8^k))
    (l : ∀ k, lo k ≤ B*2^k * log (1+1/8^k) + 3*D/4^k * log (1+8^k)) :
    ∑ k ∈ range n, (hi k+lo k) ≤ 1/3*B+14*D := by
  have a : ∑ k ∈ range n, (hi k+lo k) ≤
      ∑ k ∈ range n, (budget B D k - budget B D (k+1)) :=
    sum_le_sum (fun k _ => pair_bound B D b d k _ _ (h k) (l k))
  rw [sum_range_sub' ] at a
  have u : 0 ≤ budget B D n := by unfold budget; positivity
  have z : budget B D 0 = 28/3*B + 14*D := by unfold budget; norm_num; ring
  linarith
end Mut_finite_ceiling

namespace Mut_charge_variance
theorem charge_variance (v : ℝ) (hv : v^2 ≤ 1) :
    16*v^4/5 + 16*v^2/3 ≤ 8 := by nlinarith [sq_nonneg v, mul_le_mul_of_nonneg_left hv (sq_nonneg v)]
end Mut_charge_variance

namespace Mut_kerr
theorem kerr (x : ℝ) (hx : x^2 ≤ 1) :
    3/4 ≤ (1+√(1-x^2))/2 ∧ (1+√(1-x^2))/2 ≤ 1 := by
  constructor
  · linarith [Real.sqrt_nonneg (1-x^2)]
  · nlinarith [Real.sq_sqrt (sub_nonneg.mpr hx), sq_nonneg x]
end Mut_kerr

namespace Mut_waiting
theorem waiting (H S L U f : ℝ) (hs : 0 < S) (hu : 0 < U) (hf : 0 ≤ f)
    (target : f*S ≤ H) (bound : H^3 ≤ U^3*(S*L)) :
    2*f^3*S^2/U^3 ≤ L := by
  apply (div_le_iff₀ (by positivity : (0:ℝ)<U^3)).2
  apply le_of_mul_le_mul_left _ hs
  have d : (f*S)^3 ≤ H^3 := by gcongr
  linarith
end Mut_waiting

namespace Mut_separated
theorem separated (K X j q n : ℝ) (hk : 0 < K) (hj : 0 < j) (hn : 0 ≤ n)
    (cost : q ≤ j * (1024*π*K/3))
    (dual : 16*π*X*j^2 ≤ n*q*K^2) :
    j * (3*X/(32*K^3)) ≤ n := by
  have a := mul_le_mul_of_nonneg_left cost (show 0 ≤ n*K^2 by positivity)
  rw [← mul_div_assoc, div_le_iff₀ (by positivity)]
  apply le_of_mul_le_mul_left _ (show 0 < π*j by positivity)
  linarith
end Mut_separated

namespace Mut_collision
theorem collision (u : ℝ) (K : ℕ) :
    (∑ A ∈ (range K).powerset, u^A.card) / 2^K = ((1+u)/3)^K := by
  have a := Finset.prod_one_add (s := range K) (f := fun _ => u)
  simp only [prod_const, card_range] at a
  rw [div_pow,a]
end Mut_collision

namespace Mut_continuous_cube
theorem continuous_cube (A D R U H X : ℝ) (h : 0 ≤ H) (hr : 0 < R)
    (ratio : A = 3*D*R^3) (mass : A^2 = 9*D*X) (d : 0 < D)
    (bound : H ≤ U*(2*A/R + 3*D*R^2)) :
    H^3 ≤ (8*U)^3*D^2*X := by
  have m : X = D*R^6 := by
    apply mul_left_cancel₀ (show 9*D ≠ 0 by positivity)
    rw [ratio] at mass
    linarith
  have t := pow_le_pow_left₀ h bound 3
  rw [m]; rw [ratio] at t
  apply t.trans
  apply le_of_eq
  field_simp
  ring
end Mut_continuous_cube

namespace Mut_photon_tail
theorem photon_tail (n : ℕ) :
    ∑ k ∈ range n, (2*((k:ℝ)+1)+1) / (((k:ℝ)+1)*(k+2))^2 = 1-2/((n:ℝ)+1)^2 := by
  induction n with
  | zero => norm_num
  | succ n ih =>
    rw [sum_range_succ, ih]
    push_cast
    field_simp
    ring
end Mut_photon_tail
