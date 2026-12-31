import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

open MeasureTheory Real Set
namespace Hair

theorem angular_loss (η c N : ℝ) :
    η * (4 * π / (c * N)) / 12 = η * π / (3 * c * N) := by
  ring

theorem cancel_charge (k d : ℝ) (hk : 0 < k) (hd : 0 ≤ d) :
    -(k - k/(1+k*d))/k + k/(1+k*d)*d = 0 := by
  field_simp
  ring

theorem planar_charge (t σ z : ℝ) (ht : 0 < t) (_hs : 0 < σ) :
    log (t^2/σ^2) - 1 + (2*σ^2 + z)/(2*t^2) =
    2 * log (t/σ) - 1 + (σ/t)^2 + z/(2*t^2) := by
  rw [← div_pow, Real.log_pow]
  push_cast
  field_simp
  ring

theorem mark_mean (p ρ : ℝ) (hr : 1 < ρ) :
    (1-p) + p * (3/(4*ρ)) / (1-1/(4*ρ)) = 1-p + p*3/(4*ρ-1) := by
  have h : 0 < ρ := by linarith
  have : 0 < 4*ρ-1 := by linarith
  field_simp

theorem born_variance (m n v : ℝ) (hv : v = n*(1+n)) (hm : m = 1+2*n) :
    m^2 = 1+4*v := by rw [hv, hm]; ring

theorem occupation (y r : ℝ) (hy : 0 < y) (hr : 0 < r) (e : r^2 = 1+y^2) :
    (1/(2*y*(r+y)))*(1+1/(2*y*(r+y))) = 1/(4*y^2) := by
  field_simp
  nlinarith

theorem bose_ratio (y r : ℝ) (e : r^2 = 1+y^2) :
    1+2*y*(r+y) = (r+y)^2 := by nlinarith

theorem tangent_intercept (n L : ℝ) (h : 0 < n) :
    n*L - n*(n+1)*(L/(1+2*n)) = n^2*L/(1+2*n) := by
  field_simp
  ring

theorem weight_identity (S y r L : ℝ) (hy : 0 < y) (hr : 0 < r) (hS : 0 < S) :
    (2*L/(r/y))/(4*S*y^2) = L/(2*S*y*r) := by
  field_simp
  ring

theorem lorentz (b : ℝ) (hb : 0 < b) :
    (∫ x : ℝ in Ioi 0, (1+(b*x)^2)⁻¹) = b⁻¹ * (π/2) := by
  have e := integral_comp_mul_left_Ioi (fun x : ℝ => (1+x^2)⁻¹) 0 hb
  simpa only [mul_zero, integral_Ioi_inv_one_add_sq, arctan_zero, sub_zero, smul_eq_mul] using e

theorem arcsine_area :
    (∫ x : ℝ in (0:ℝ)..1, 1 / √(1-x^2)) = π/2 := by
  have hd : ∀ x ∈ Ioo (0:ℝ) 1, HasDerivAt arcsin (1 / √(1-x^2)) x := by
    intro x hx
    exact Real.hasDerivAt_arcsin (by linarith [hx.1]) (ne_of_lt hx.2)
  have hi : IntervalIntegrable (fun x : ℝ => 1 / √(1-x^2)) volume 0 1 := by
    apply intervalIntegral.intervalIntegrable_deriv_of_nonneg continuous_arcsin.continuousOn
    · simpa only [min_eq_left zero_le_one, max_eq_right zero_le_one] using hd
    · intro x _
      positivity
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le zero_le_one
       continuous_arcsin.continuousOn hd hi, arcsin_one, arcsin_zero, sub_zero]

/-- Iterated kernel after integration by parts and Tonelli, R = sqrt(S). -/
theorem kernel_integral (R : ℝ) (hR : 0 < R) :
    (∫ t : ℝ in (0:ℝ)..1, ∫ u : ℝ in Ioi 0,
        (1+((π*√(1-t^2)/(2*R))*u)^2)⁻¹) = π/2*R := by
  calc
    _ = ∫ t : ℝ in (0:ℝ)..1, R * (1 / √(1-t^2)) := by
      apply intervalIntegral.integral_congr_Ioo_of_le zero_le_one
      intro t ht
      have hh : 0 < 1-t^2 := by nlinarith [ht.1, ht.2]
      have hp := Real.sqrt_pos.mpr hh
      dsimp only
      rw [lorentz _ (by positivity)]
      have := Real.pi_pos
      field_simp
    _ = _ := by rw [intervalIntegral.integral_const_mul, arcsine_area, mul_comm]

theorem normalized_integral (R I W : ℝ) (hr : 0 < R) (h : I = 2*R^2*W)
    (hw : W = π/(4*R)) : I = π/2*R := by
  rw [h, hw]
  field_simp
  ring

/-- Bounded affine contact contradicts growth of the mean-divergence lower bound. -/
theorem no_quadratic_contact (a b c : ℝ) (ha : 0 < a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    ¬ ∀ t : ℝ, 0 ≤ t → a*t^2 ≤ b*t+c := by
  intro h
  let t := 1 + (b+c+1)/a
  have ht : 1 ≤ t := by unfold t; exact le_add_of_nonneg_right (by positivity)
  have he : a*t = a+b+c+1 := by unfold t; field_simp; ring
  have hv := h t (by linarith)
  nlinarith [congrArg (fun u : ℝ => u*t) he, mul_nonneg hc (sub_nonneg.mpr ht),
    mul_nonneg ha.le (show 0 ≤ t by linarith)]

theorem no_gaussian (g m V p L : ℝ) (hg : 0 < g) (hv : 0 < V)
    (hp : 0 ≤ p) (hL : 0 ≤ L)
    (h : ∀ t : ℝ, 0 ≤ t → (g*t-m)^2 / (2*V) ≤ p + L*t) : False := by
  apply no_quadratic_contact (g^2) (2*V*L+2*g*|m|) (2*V*p)
    (by positivity) (by positivity) (by positivity)
  intro t ht
  have he := (div_le_iff₀ (by positivity : 0 < 2*V)).mp (h t ht)
  nlinarith [mul_le_mul_of_nonneg_left (le_abs_self m) (show 0 ≤ 2*g*t by positivity),
    sq_nonneg m]

theorem rounded_mean (n u : ℝ) : (1-u)*n+u*(n+1) = n+u := by ring

theorem rounded_var (n u : ℝ) :
    (1-u)*n^2+u*(n+1)^2-(n+u)^2 = u*(1-u) := by ring

theorem rounded_pair (n u : ℝ) :
    (n+u)^2-((1-u)*n*(n-1)+u*(n+1)*n) = n+u^2 := by ring

theorem thinning (x u : ℝ) (hx : 0 < x) :
    x*(1-u*(1-u)/x) = x-u*(1-u) := by field_simp

theorem deblur (D A B : ℝ) (h : 0 < D) :
    D*((A/D)^2) - 2*B*(A/D)*D = A^2/D - 2*B*A := by field_simp

theorem tail_d (x u : ℝ) (hx : 26 ≤ x) : 1-1/104 ≤ 1-u*(1-u)/x := by
  have h : u*(1-u)/x ≤ 1/104 := by
    rw [div_le_iff₀ (by linarith)]
    nlinarith [sq_nonneg (u-1/2)]
  linarith

theorem edge_split (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    (max 0 (1-(p+q)))^2 ≤ (max 0 (1-p))^2*(max 0 (1-q))^2 := by
  rw [← mul_pow]
  apply pow_le_pow_left₀ (le_max_left _ _)
  by_cases he : 1-(p+q) ≤ 0
  · rw [max_eq_left he]; positivity
  · rw [max_eq_right (by linarith : 0 ≤ 1-(p+q)), max_eq_right (by linarith : 0 ≤ 1-p),
        max_eq_right (by linarith : 0 ≤ 1-q)]
    nlinarith [mul_nonneg hp hq]

theorem diagonal_projection (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem pair_split (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]

theorem pair_spread (m v : ℝ) : 2*(v-m^2) ≤ 2*v := by nlinarith [sq_nonneg m]

theorem chord (l x r : ℝ) : (r-x)*l^2 + (x-l)*r^2 - (r-l)*x^2 =
    (r-l)*(x-l)*(r-x) := by ring

theorem chord_loss (l x r : ℝ) : (x-l)*(r-x) ≤ (r-l)^2/4 := by
  nlinarith [sq_nonneg (2*x-l-r)]

theorem affine_rate (L A x : ℝ) (hx : 26 ≤ x) :
    (A+L*(x-26))/x ≤ max (A/26) L := by
  rw [div_le_iff₀ (by linarith)]
  nlinarith [le_max_left (A/26) L, mul_le_mul_of_nonneg_right (le_max_right (A/26) L)
    (sub_nonneg.mpr hx)]

theorem weighted (ι : Type) (F : Finset ι) (m r : ι → ℝ) (L : ℝ)
    (hm : ∀ i ∈ F, 0 ≤ m i) (hr : ∀ i ∈ F, r i ≤ L) :
    ∑ i ∈ F, m i*r i ≤ L*∑ i ∈ F, m i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  rw [mul_comm L]
  exact mul_le_mul_of_nonneg_left (hr i hi) (hm i hi)

theorem cancellation (a b c : ℝ) (h : a+b=0) :
    (a+c)^2+(b+c)^2=a^2+b^2+2*c^2 := by
  nlinarith [congrArg (fun t : ℝ => t*c) h]

theorem high_bound : (3.479151:ℝ)^3 * 1.004^2 * 1.0007 < 3.48924^3 := by norm_num

theorem planar : (0.914494220:ℝ)+0.247081061+2.317574823 < 3.479151 := by norm_num

theorem threshold : (3.492:ℝ)*(25*10^24) < 10^26 := by norm_num

theorem transfer : (3.48924:ℝ)+0.0014 < 3.492 := by norm_num

theorem clock (S U N f L : ℝ) (hS : 0 < S) (hU : 0 < U) (_hn : 0 ≤ N) (hf : 0 ≤ f)
    (h : S ≤ U*N) (hl : f*N^3=S*L) : f*S^2/U^3 ≤ L := by
  rw [div_le_iff₀ (by positivity)]
  have he := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hS.le h 3) hf
  apply le_of_mul_le_mul_left _ hS
  calc
    S*(f*S^2) = f*S^3 := by ring
    _ ≤ f*(U*N)^3 := he
    _ = (f*N^3)*U^3 := by ring
    _ = S*(L*U^3) := by rw [hl]; ring

theorem finite_gain : (31539:ℝ) < (110.3295168/3.492)^3 := by norm_num

theorem limiting_gain : (31890:ℝ) < (110.3295168/3.479151)^3 := by norm_num

theorem finite_exponent : (0.02348428:ℝ) < 1/3.492^3 := by norm_num

theorem limiting_exponent : (0.02374543:ℝ) < 1/3.479151^3 := by norm_num

theorem original_gain : (25099:ℝ) < (110.3295168/3.76823)^3 := by norm_num

theorem repaired_gain : (13317:ℝ) < (110.3295168/4.65461)^3 := by norm_num

end Hair
