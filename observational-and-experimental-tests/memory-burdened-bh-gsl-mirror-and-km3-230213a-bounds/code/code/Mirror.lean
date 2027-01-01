import Mathlib
open Real
set_option autoImplicit false
set_option maxHeartbeats 800000
namespace Audit
/-- z is occupation divided by the final-state factor, r = exp(-x).
The factor removed from the current is strictly positive. -/
theorem balance (A E r : ℝ) (ha : 0 ≤ A) (hr : 0 < r) (ht : r < 1) :
    (∀ z : ℝ, 0 < z → z < 1 → 0 ≤ (A*z-E)*(log z-log r)) ↔ E = A*r := by
  constructor
  · intro test
    rcases lt_trichotomy E (A*r) with h|h|h
    · by_cases hp : 0 < A
      · have hb := (div_lt_iff₀ hp).mpr (show E < r*A by linarith)
        obtain ⟨z,hz,hzr⟩ := exists_between (max_lt hr hb)
        have h0 := (max_lt_iff.mp hz).1
        have h1 := (div_lt_iff₀ hp).mp (max_lt_iff.mp hz).2
        exact False.elim ((not_lt_of_ge (test z h0 (hzr.trans ht)))
          (mul_neg_of_pos_of_neg (by linarith) (sub_neg.mpr (Real.log_lt_log h0 hzr))))
      · have hA : A = 0 := by linarith
        subst A
        obtain ⟨z,h0,hzr⟩ := exists_between hr
        exact False.elim ((not_lt_of_ge (test z h0 (hzr.trans ht)))
          (mul_neg_of_pos_of_neg (by linarith) (sub_neg.mpr (Real.log_lt_log h0 hzr))))
    · exact h
    · by_cases hp : 0 < A
      · have hb := (lt_div_iff₀ hp).mpr (show r*A < E by linarith)
        obtain ⟨z,hrz,hz⟩ := exists_between (lt_min ht hb)
        have h1 := (lt_div_iff₀ hp).mp (lt_min_iff.mp hz).2
        exact False.elim ((not_lt_of_ge (test z (hr.trans hrz) (lt_min_iff.mp hz).1))
          (mul_neg_of_neg_of_pos (by linarith) (sub_pos.mpr (Real.log_lt_log hr hrz))))
      · have hA : A = 0 := by linarith
        subst A
        obtain ⟨z,hrz,hz⟩ := exists_between ht
        exact False.elim ((not_lt_of_ge (test z (hr.trans hrz) hz))
          (mul_neg_of_neg_of_pos (by linarith) (sub_pos.mpr (Real.log_lt_log hr hrz))))
  · rintro rfl z hz _
    rw [← mul_sub]
    rcases le_total z r with h|h
    · exact mul_nonneg_of_nonpos_of_nonpos
        (mul_nonpos_of_nonneg_of_nonpos ha (sub_nonpos.mpr h))
        (sub_nonpos.mpr (Real.log_le_log hz h))
    · exact mul_nonneg (mul_nonneg ha (sub_nonneg.mpr h))
        (sub_nonneg.mpr (Real.log_le_log hr h))

theorem occupation (z e : ℝ) (hz : 0 < z) (hu : z < 1) (hs : e = 1 ∨ e = -1) :
    let n := z / (1-e*z)
    0 < n ∧ 0 < 1+e*n ∧ n/(1+e*n) = z := by
  have hd : 0 < 1-e*z := by rcases hs with rfl|rfl <;> linarith
  have h : 1+e*(z/(1-e*z)) = 1/(1-e*z) := by field_simp; ring
  dsimp
  rw [h]
  exact ⟨div_pos hz hd, by positivity, by rw [div_div_div_cancel_right₀ hd.ne', div_one]⟩

theorem physical (A E x e n : ℝ) (hn : 0 < n) (hb : 0 < 1+e*n) :
    (A*n-E*(1+e*n))*(x-log ((1+e*n)/n)) =
    (1+e*n)*((A*(n/(1+e*n))-E)*(log (n/(1+e*n))-log (exp (-x)))) := by
  rw [Real.log_div hb.ne' hn.ne',Real.log_div hn.ne' hb.ne',Real.log_exp]
  have h : (1+e*n)*(A*(n/(1+e*n))-E) = A*n-E*(1+e*n) := by
    rw [mul_sub, mul_left_comm (1+e*n) A, mul_div_cancel₀ _ hb.ne']
    ring
  rw [← mul_assoc (1+e*n), h]
  ring

theorem mirror (A E A₀ E₀ s e x : ℝ) (hx : 0 < x) (ha : 0 ≤ A)
    (base : E₀ = A₀*exp (-x)) (law : E = s*E₀)
    (gsl : ∀ z : ℝ, 0 < z → z < 1 → 0 ≤ (A*z-E)*(log z-log (exp (-x)))) :
    A = s*A₀ ∧ A-e*E = s*(A₀-e*E₀) := by
  have h := (balance A E (exp (-x)) ha (exp_pos _) (Real.exp_lt_one_iff.mpr (by linarith))).mp gsl
  have a : A = s*A₀ := mul_right_cancel₀ (Real.exp_pos (-x)).ne' (by rw [← h,law,base];ring)
  exact ⟨a,by rw [a,law];ring⟩

theorem dilute : (46:ℝ) < log (10^20-1) ∧ log (10^20-1) < 47 := by
  rw [Real.lt_log_iff_exp_lt (by norm_num : (0:ℝ) < 10^20-1),
      Real.log_lt_iff_lt_exp (by norm_num : (0:ℝ) < 10^20-1)]
  have l := pow_le_pow_left₀ (Real.exp_pos 1).le Real.exp_one_lt_d9.le 46
  have u := pow_le_pow_left₀ (by norm_num) Real.exp_one_gt_d9.le 47
  rw [← Real.exp_natCast_mul] at l u
  norm_num at l u
  constructor <;> linarith

theorem violation (n x s r gamma : ℝ) (h : s*r < n) (hg : 0 < gamma)
    (hx : x < log ((1-n)/n)) :
    gamma*(n-s*r)*(x-log ((1-n)/n)) < 0 :=
  mul_neg_of_pos_of_neg (mul_pos hg (sub_pos.mpr h)) (sub_neg.mpr hx)

theorem oneZero (a b : ℝ) (h : 0 ≤ a) (ht : 0 < a+b) :
    a * exp (-(a+b)) ≤ a/(a+b)*exp (-1) := by
  have he : a+b ≤ exp (a+b-1) := by linarith [Real.add_one_le_exp (a+b-1)]
  have he' := mul_le_mul_of_nonneg_right he (Real.exp_pos (-(a+b))).le
  rw [← Real.exp_add,show a+b-1+ -(a+b) = -1 by ring] at he'
  calc
    _ = a/(a+b)*((a+b)*exp (-(a+b))) := by field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_left he' (div_nonneg h ht.le)

theorem conditional (a b : ℝ) (ht : 0 < a+b) :
    (a*exp (-(a+b)))/((a+b)*exp (-(a+b))) = a/(a+b) := by
  have hh := Real.exp_pos (-(a+b))
  field_simp

theorem share (ι : Type) [Fintype ι] (u a b : ι → ℝ) (c : ℝ)
    (hu : ∀ i, 0 ≤ u i) (hs : ∀ i, a i ≤ c*(a i+b i))
    (ht : 0 < ∑ i, u i * (a i+b i)) :
    (∑ i, u i*a i)/(∑ i, u i*(a i+b i)) ≤ c := by
  rw [div_le_iff₀ ht,Finset.mul_sum]
  exact Finset.sum_le_sum fun i _ => by
    have := mul_le_mul_of_nonneg_left (hs i) (hu i)
    linarith

theorem photon (f s G N L : ℝ) (hf : 0 < f) (hs : 0 < s) (hn : 0 < N) (hl : 0 < L) :
    (f*s*G)/(f*s*N*L) = G/(N*L) := by field_simp

theorem cap (s f G N L : ℝ) (hg : 0 < G) (hn : 0 ≤ N) (h : f*s*G ≤ L) :
    f*s*N ≤ L*N/G := by
  rw [le_div_iff₀ hg]
  nlinarith [mul_le_mul_of_nonneg_right h hn]

theorem fluence (s R P : ℝ) (hs : 0 < s) (hp : 0 < P) : (s*R)/(s*P) = R/P := by field_simp

/-- Uniform suppression of both vacuum currents. A common bath can hide
redistribution of absorption between degenerate channels of GR rates s and 1. -/
theorem commonBath (s n r force : ℝ) (hs : 0 < s) (hu : s < 1)
    (hf : 0 ≤ (n-r)*force) :
    s ≠ s*s ∧ 0 ≤ ((s*n-s*s*r)+(s*s*n-s*r))*force := by
  constructor
  · exact (show s*s < s by nlinarith).ne'
  · rw [show ((s*n-s*s*r)+(s*s*n-s*r))*force = (s+s*s)*((n-r)*force) by ring]
    exact mul_nonneg (by positivity) hf

/-- Dual lower bound for nonnegative mixtures, including weights obtained
by changing the abundance or exponent separately in each bin. -/
theorem mixture (ι : Type) [Fintype ι] (u a b : ι → ℝ) (l t : ℝ)
    (hl : 0 ≤ l) (hu : l ≤ 1) (hw : ∀ i, 0 ≤ u i) (hs : ∑ i, u i = 1)
    (h : ∀ i, t ≤ l*a i + (1-l)*b i) :
    t ≤ max (∑ i, u i*a i) (∑ i, u i*b i) := by
  let m := max (∑ i, u i*a i) (∑ i, u i*b i)
  calc
    t = (∑ i, u i)*t := by rw [hs,one_mul]
    _ ≤ l*(∑ i, u i*a i)+(1-l)*(∑ i, u i*b i) := by
      rw [Finset.sum_mul,Finset.mul_sum,Finset.mul_sum,← Finset.sum_add_distrib]
      exact Finset.sum_le_sum fun i _ => by
        have := mul_le_mul_of_nonneg_left (h i) (hw i)
        linarith
    _ ≤ l*m + (1-l)*m := add_le_add (mul_le_mul_of_nonneg_left (le_max_left _ _) hl)
      (mul_le_mul_of_nonneg_left (le_max_right _ _) (by linarith))
    _ = m := by ring

/-- This positive-rational bracket suffices to show loss greater than 46 nats. -/
theorem witness (x : ℝ) (hx : 0 ≤ x) (hb : x ≤ 1/10000) :
    -47 < x-log (10^20-1) ∧ x-log (10^20-1) < -46 := by
  have ha : exp (46+1/10000) < (10:ℝ)^20-1 := by
    have l := pow_le_pow_left₀ (Real.exp_pos 1).le Real.exp_one_lt_d9.le 46
    rw [← Real.exp_natCast_mul] at l
    norm_num at l
    have h : exp (1/10000) ≤ (10000:ℝ)/9999 := by
      have u := Real.add_one_le_exp (-(1/10000))
      rw [Real.exp_neg] at u
      have v := mul_le_mul_of_nonneg_right u (Real.exp_pos (1/10000)).le
      rw [inv_mul_cancel₀ (Real.exp_pos _).ne'] at v
      linarith
    rw [Real.exp_add]
    have v := mul_le_mul_of_nonneg_left h (Real.exp_pos 46).le
    linarith
  have h := (Real.lt_log_iff_exp_lt (by norm_num : (0:ℝ) < 10^20-1)).mpr ha
  constructor
  · linarith [dilute.2]
  · have hh : (46:ℝ) + x < log (10^20-1) := lt_of_le_of_lt (by gcongr) h
    linarith only [hh]

#print axioms commonBath
#print axioms mixture
#print axioms witness

#print axioms balance
#print axioms occupation
#print axioms physical
#print axioms mirror
#print axioms dilute
#print axioms violation
#print axioms oneZero
#print axioms conditional
#print axioms share
#print axioms photon
#print axioms cap
#print axioms fluence
end Audit
