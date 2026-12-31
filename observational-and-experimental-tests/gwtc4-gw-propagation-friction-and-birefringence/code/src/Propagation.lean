import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Ring

open Real
noncomputable section
namespace GW
-- x = log(1+z). log-derivative and integrability are hypotheses, not a cosmological fit.
theorem bridge (F w : ℝ → ℝ) (z : ℝ) (h0 : 0 < F 0) (hz : 0 < F z)
    (hd : ∀ t ∈ Set.uIcc 0 z, HasDerivAt (fun u => -log (F u)) (w t) t)
    (hi : IntervalIntegrable w MeasureTheory.volume 0 z) :
    √(F 0 / F z) = exp ((∫ t in (0:ℝ)..z, w t) / 2) := by
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd hi, Real.exp_half]
  congr 1
  rw [show -log (F z) - -log (F 0) = log (F 0 / F z) by
        rw [Real.log_div h0.ne' hz.ne']; ring, Real.exp_log (by positivity)]

def xi (b n x : ℝ) := b + (1-b) * exp (-n*x)
def run (b n x : ℝ) := 2*n*(b-1)*exp (-n*x) / xi b n x

theorem xi_derivative (b n x : ℝ) :
    HasDerivAt (xi b n) (n*(b-1)*exp (-n*x)) x := by
  have h := ((((hasDerivAt_id' x).const_mul (-n)).exp).const_mul (1-b)).const_add b
  convert h using 1
  · rfl
  · ring

theorem xi_zero (b n : ℝ) : xi b n 0 = 1 := by simp [xi]

theorem xi_gap (b n x : ℝ) :
    xi b n x - 1 = (b-1)*(1-exp (-n*x)) := by unfold xi; ring

theorem xi_bounds {b n x : ℝ} (hb : 0 < b) (hn : 0 < n) (hx : 0 ≤ x) :
    0 < xi b n x ∧ exp (-n*x) ≤ xi b n x := by
  have h : exp (-n*x) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith)
  have he := Real.exp_pos (-n*x)
  unfold xi
  constructor <;> nlinarith [mul_nonneg hb.le (sub_nonneg.mpr h)]

theorem at_origin (b n : ℝ) : run b n 0 = 2*n*(b-1) := by
  simp [run, xi_zero]

theorem maximum_run {b n x : ℝ} (hb : 0 < b) (hn : 0 < n) (hx : 0 ≤ x) :
    |run b n x| ≤ 2*n*|b-1| := by
  obtain ⟨hp,he⟩ := xi_bounds hb hn hx
  unfold run
  rw [abs_div, abs_of_pos hp, abs_mul, abs_of_pos (exp_pos _), abs_mul,
      abs_of_pos (show 0 < 2*n by positivity), div_le_iff₀ hp]
  exact mul_le_mul_of_nonneg_left he (by positivity)

theorem necessary_and_sufficient {b n T a : ℝ} (hb : 0 < b) (hn : 0 < n) (ht : 0 ≤ T) :
    (∃ x ∈ Set.Icc (0:ℝ) T, a < |run b n x|) ↔ a/(2*n) < |b-1| := by
  rw [div_lt_iff₀ (by positivity : 0 < 2*n), mul_comm |b-1|]
  constructor
  · rintro ⟨x, ⟨hx,_⟩, ha⟩
    exact ha.trans_le (maximum_run hb hn hx)
  · intro h
    refine ⟨0, ⟨le_rfl,ht⟩, ?_⟩
    rwa [at_origin, abs_mul, abs_of_pos (show 0 < 2*n by positivity)]

-- Analytic, endpoint-cancelling examples for the maximum-only premise.
def bump (A K T x : ℝ) := A*x*(1-x/T)*exp (-K*x)

theorem bump_origin (A K T : ℝ) : HasDerivAt (bump A K T) A 0 := by
  have h := (((hasDerivAt_id' (0:ℝ)).const_mul A).mul
    (((hasDerivAt_id' (0:ℝ)).div_const T).const_sub 1)).mul
    (((hasDerivAt_id' (0:ℝ)).const_mul (-K)).exp)
  convert h using 1
  · rfl
  · simp

theorem bump_ends (A K T : ℝ) (ht : 0 < T) :
    bump A K T 0 = 0 ∧ bump A K T T = 0 := by simp [bump, div_self ht.ne']

theorem small_everywhere {A K T x : ℝ} (ha : 0 < A) (hk : 0 < K) (ht : 0 < T)
    (hx : 0 ≤ x) (hxt : x ≤ T) : 0 ≤ bump A K T x ∧ bump A K T x ≤ A/K := by
  have h1 : 0 ≤ 1-x/T := sub_nonneg.mpr ((div_le_iff₀ ht).mpr (by simpa))
  have h2 : 1-x/T ≤ 1 := sub_le_self _ (by positivity)
  have h3 : K*x ≤ exp (K*x) := by linarith [Real.add_one_le_exp (K*x)]
  unfold bump
  constructor
  · positivity
  rw [neg_mul, Real.exp_neg, ← div_eq_mul_inv, div_le_div_iff₀ (exp_pos _) hk]
  calc
    _ ≤ A*x*1*K := by gcongr
    _ = A*(K*x) := by ring
    _ ≤ _ := by gcongr

theorem no_floor {a T ε : ℝ} (ha : 0 < a) (ht : 0 < T) (he : 0 < ε) :
    ∃ f : ℝ → ℝ, HasDerivAt f (2*a) 0 ∧ f 0 = 0 ∧ f T = 0 ∧
      ∀ x ∈ Set.Icc (0:ℝ) T, |f x / 2| < ε := by
  have h := bump_ends (2*a) (2*a/ε) T ht
  refine ⟨bump (2*a) (2*a/ε) T, bump_origin _ _ _, h.1, h.2, ?_⟩
  intro x hx
  obtain ⟨hp,hq⟩ := small_everywhere (show 0 < 2*a by positivity)
    (show 0 < 2*a/ε by positivity) ht hx.1 hx.2
  rw [show 2*a/(2*a/ε) = ε by field_simp] at hq
  rw [abs_of_nonneg (by positivity : 0 ≤ bump (2*a) (2*a/ε) T x / 2)]
  linarith

theorem constant_history (a x : ℝ) :
    √(1 / exp (-a*x)) = exp (a*x/2) := by
  rw [neg_mul, exp_neg, one_div, inv_inv, exp_half]

theorem threshold_distance {a n x d : ℝ} (hn : 0 < n) (hx : 0 < x)
    (hd : a/(2*n) < |d-1|) :
    a/(2*n)*(1-exp (-n*x)) < |xi d n x - 1| := by
  have h : 0 < 1-exp (-n*x) := sub_pos.mpr (exp_lt_one_iff.mpr (by nlinarith))
  rw [xi_gap, abs_mul, abs_of_pos h]
  exact mul_lt_mul_of_pos_right hd h

theorem cm_max {c m u : ℝ} (hm : 0 < m) (hu : 1 ≤ u) :
    |c/(m*u+1-m)| ≤ |c| := by
  have h : 1 ≤ m*u+1-m := by nlinarith
  have hp : 0 < m*u+1-m := by linarith
  rw [abs_div, abs_of_pos hp, div_le_iff₀ hp]
  exact le_mul_of_one_le_right (abs_nonneg _) h

theorem fisher_scale {d σ k : ℝ} (hs : 0 < σ) :
    k ≤ |d| / σ ↔ k*σ ≤ |d| := le_div_iff₀ hs

theorem stacked {d σ N : ℝ} (hn : 0 ≤ N) :
    (√N*|d|/σ)^2 = N*(d/σ)^2 := by
  rw [div_pow, mul_pow, Real.sq_sqrt hn, sq_abs, div_pow, mul_div_assoc]

theorem envelope {l a u : ℝ} (hl : l ≤ a) (hu : a ≤ u) :
    |a| ≤ max |l| |u| := by
  apply abs_le.mpr
  constructor
  · linarith [le_max_left |l| |u|,neg_le_abs l]
  · exact hu.trans ((le_abs_self _).trans (le_max_right _ _))

-- Squaring A permits all half-integer exponents without fractional powers.
theorem ultraviolet {A B E L : ℝ} {k : ℕ} (hk : 0 < k)
    (ha : 0 < |A|) (hb : |A| ≤ B) (he : 0 ≤ E) (hl : 0 ≤ L)
    (hE : |A|^2 * E^k = 1) (hL : B^2 * L^k = 1) : L ≤ E := by
  by_contra! h
  have t := pow_lt_pow_left₀ h he hk.ne'
  have s := mul_lt_mul_of_pos_left t (sq_pos_of_pos ha)
  have u : |A|^2 * L^k ≤ B^2 * L^k := by gcongr
  linarith

theorem infrared {A B E U : ℝ} {k : ℕ} (hk : 0 < k)
    (hb : |A| ≤ B) (hu : 0 ≤ U) (hE : E^k = |A|^2) (hU : U^k = B^2) : E ≤ U := by
  by_contra! h
  have t := pow_lt_pow_left₀ h hu hk.ne'
  have s : |A|^2 ≤ B^2 := by gcongr
  linarith

theorem group_linear_null (c : ℝ) : ((1:ℝ)-1)*c/2 = 0 := by ring

theorem mass_square {m B : ℝ} (hm : 0 ≤ m) (hb : m ≤ B) : m^2 ≤ B^2 := by gcongr

theorem comparison {p g r : ℝ} (hg : 0 < g) : r < p/g ↔ r*g < p := lt_div_iff₀ hg

theorem opposite_helicities (t : ℝ) : exp t * exp (-t) = 1 := by
  rw [← exp_add,add_neg_cancel,exp_zero]

theorem chiral_envelope {a b k : ℝ} (ha : 0 ≤ a) (hk : |k| ≤ b) :
    exp (a*k) ≤ exp (a*b) ∧ exp (-(a*k)) ≤ exp (a*b) := by
  rw [exp_le_exp, exp_le_exp, ← mul_neg]
  exact ⟨mul_le_mul_of_nonneg_left ((le_abs_self _).trans hk) ha,
         mul_le_mul_of_nonneg_left ((neg_le_abs _).trans hk) ha⟩
end GW

namespace GW
theorem tangent (u v : ℝ) : exp u * (1+(v-u)) ≤ exp v := by
  calc
    _ ≤ exp u * exp (v-u) :=
      mul_le_mul_of_nonneg_left (by linarith [Real.add_one_le_exp (v-u)]) (exp_pos u).le
    _ = exp v := by rw [← exp_add]; ring_nf

theorem finite_index_floor {n N x a : ℝ} (hn : 0 < n) (hN : n ≤ N) (ha : 0 < a) :
    a/(2*N)*(1-exp (-N*x)) ≤ a/(2*n)*(1-exp (-n*x)) := by
  have hp := hn.trans_le hN
  have h := tangent (-n*x) 0
  rw [exp_zero] at h
  have p := mul_le_mul_of_nonneg_left h (sub_nonneg.mpr hN)
  have q := mul_le_mul_of_nonneg_left (tangent (-n*x) (-N*x)) hn.le
  have s : n*(1-exp (-N*x)) ≤ N*(1-exp (-n*x)) := by linarith only [p,q]
  rw [div_mul_eq_mul_div, div_mul_eq_mul_div, div_le_div_iff₀ (by positivity) (by positivity)]
  linarith only [mul_le_mul_of_nonneg_left s ha.le]

theorem normalized_lensing {R s : ℝ} (hp : 0 < R) (hs : 0 < s) (h : s < |R^2-1|) :
    √(1+s)-1 < |R-1| := by
  have hq : (√(1+s))^2 = 1+s := Real.sq_sqrt (by positivity)
  have h0 := Real.sqrt_nonneg (1+s)
  rcases lt_or_ge R 1 with hR|hR
  · rw [abs_of_neg (by nlinarith : R^2-1 < 0)] at h
    rw [abs_of_neg (by linarith : R-1 < 0)]
    have t : √(1+s) < 2-R := by
      apply (sq_lt_sq₀ h0 (by linarith : 0 ≤ 2-R)).mp
      nlinarith [sq_nonneg (R-1)]
    linarith
  · rw [abs_of_nonneg (by nlinarith : 0 ≤ R^2-1)] at h
    rw [abs_of_nonneg (by linarith : 0 ≤ R-1)]
    exact sub_lt_sub_right ((sq_lt_sq₀ h0 hp.le).mp (by linarith)) 1

theorem representative_mass :
    (1.92:ℝ) < 2.23 ∧ (2.23:ℝ) < 2.42 ∧
    (1.92:ℝ)^2 = 3.6864 := by norm_num

theorem slope_cut (n a : ℝ) (hn : 0 < n) (ha : 0 < a) :
    a/(2*n) < |(1 + 1.01*a/(2*n))-1| := by
  rw [add_sub_cancel_left, abs_of_pos (by positivity : 0 < 1.01*a/(2*n))]
  exact div_lt_div_of_pos_right (by linarith) (by positivity)

theorem photon_gaps : (1.1:ℝ)*10^29 * (3.42/10^9) > 10^20 ∧
    (1:ℝ)*10^29 * (1.08/10^9) > 10^20 ∧
    ((7.2:ℝ)*10^20)^2 * 620 > (10^22)^2 ∧
    ((7:ℝ)*10^20)^2 * 190 > (9*10^21)^2 := by norm_num

theorem fractional_scales :
    ((1.22:ℝ)*10^28) * (1.22/10^14)^2 > 1 ∧
    ((1.22:ℝ)*10^28) * (0.15/10^14)^2 < 1 ∧
    ((1.22:ℝ)*10^28) * (1.067352771210361/10^14)^2 > 1 := by norm_num
end GW

namespace GW
-- Chain rule in log-redshift coordinates. F is the tensor kinetic scale.
theorem xi_kinetic_identity {b n x : ℝ} (hb : 0 < b) (hn : 0 < n) (hx : 0 ≤ x) :
    run b n x * xi b n x = 2 * (n*(b-1)*exp (-n*x)) := by
  have hp := (xi_bounds hb hn hx).1
  unfold run
  rw [div_mul_cancel₀ _ hp.ne']
  ring

-- The closed-form dark energy profile in exponential coordinates.
theorem cm_primitive {m c x : ℝ} (hm : 0 < m) (hl : m < 1) :
    (c / (6*(1-m))) * (3*(1-m)*exp (-3*x)) / (m+(1-m)*exp (-3*x))
    = (c / (m*exp (3*x)+1-m)) / 2 := by
  rw [neg_mul, exp_neg]
  have h := Real.exp_pos (3*x)
  have he : 0 < 1-m := sub_pos.mpr hl
  have hq : 0 < m*exp (3*x)+1-m := by
    linarith [mul_pos hm h]
  field_simp
  ring

-- The exact derivative (1 + α y/2)/sqrt(1+y) has a quadratic remainder.
theorem group_remainder {α r y : ℝ} (hr : 0 < r) (hy : r^2 = 1+y) :
    (1+α*y/2)/r - (1+(α-1)*y/2) =
    (r-1)^2 * (1-(α-1)*(r+1)) / (2*r) := by
  rw [show y = r^2-1 by linarith]
  field_simp
  ring

theorem group_error {α r y : ℝ} (hr : 1/2 ≤ r) (hy : r^2 = 1+y) :
    |(1+α*y/2)/r - (1+(α-1)*y/2)| ≤ (1+|α-1|)*y^2 := by
  have h : 0 < r := by linarith
  have hs : 1 ≤ r+1 := by linarith
  have ht := abs_sub (1:ℝ) ((α-1)*(r+1))
  rw [abs_one, abs_mul, abs_of_pos (by linarith : 0 < r+1)] at ht
  have hu : |1-(α-1)*(r+1)| ≤ (1+|α-1|)*(r+1)^2 := by
    calc
      _ ≤ 1 + |α-1| *(r+1) := ht
      _ ≤ (1+|α-1|)*(r+1) := by linarith
      _ ≤ _ := by gcongr; nlinarith
  rw [group_remainder h hy, abs_div, abs_of_pos (by positivity : 0 < 2*r),
      abs_mul, abs_of_nonneg (sq_nonneg _), div_le_iff₀ (by positivity)]
  calc
    _ ≤ (r-1)^2 * ((1+|α-1|)*(r+1)^2) := mul_le_mul_of_nonneg_left hu (sq_nonneg _)
    _ = (1+|α-1|)*y^2 := by rw [show y = r^2-1 by linarith]; ring
    _ ≤ _ := le_mul_of_one_le_right (by positivity) (by linarith)
end GW
