import Mathlib
open Real MeasureTheory Set
namespace Horizons

theorem exp_lt_one' {x : ℝ} (h : x < 0) : exp x < 1 := by
  simpa using Real.exp_lt_exp.mpr h

/-! ### A. Kerr-Newman-dS (l = 1): entropy gap -/
theorem roots_E1 (x y a Q m : ℝ) (hne : x ≠ y)
    (h1 : (x^2+a^2)*(1-x^2) - 2*m*x + Q^2 = 0) (h2 : (y^2+a^2)*(1-y^2) - 2*m*y + Q^2 = 0) :
    (1 - a^2 - x^2 - y^2)*(x*y) = (x*y)^2 + (a^2+Q^2) := by
  have h : (y-x)*((1 - a^2 - x^2 - y^2)*(x*y) - ((x*y)^2 + (a^2+Q^2))) = 0 := by
    linear_combination x*h2 - y*h1
  rcases mul_eq_zero.mp h with h | h
  · exact absurd (by linarith) hne
  · linarith

theorem roots_E2 (x y a Q m : ℝ) (hne : x ≠ y)
    (h1 : (x^2+a^2)*(1-x^2) - 2*m*x + Q^2 = 0) (h2 : (y^2+a^2)*(1-y^2) - 2*m*y + Q^2 = 0) :
    2*m*(x*y) = (x+y)*((x*y)^2 + (a^2+Q^2)) := by
  have h : (y-x)*(2*m*(x*y) - (x+y)*((x*y)^2 + (a^2+Q^2))) = 0 := by
    linear_combination x^2*h2 - y^2*h1
  rcases mul_eq_zero.mp h with h | h
  · exact absurd (by linarith) hne
  · linarith

/-- D² - q²D - J² is a perfect square times D. -/
theorem square_identity (p a Q m s : ℝ) (hp : 0 < p)
    (E2 : 2*m*p = s*(p^2+(a^2+Q^2))) (E3 : s^2*p = (1-a^2)*p + p^2 - (a^2+Q^2)) :
    (((p^2+(a^2+Q^2))/(2*p*(1+a^2)))^2)^2 - (Q/(1+a^2))^2*((p^2+(a^2+Q^2))/(2*p*(1+a^2)))^2
      - (a*m/(1+a^2)^2)^2
    = ((p^2+(a^2+Q^2))/(2*p*(1+a^2)))^2 * ((p^2-(a^2+Q^2))/p - 2*a^2)^2/(4*(1+a^2)^2) := by
  have hX : (1+a^2) ≠ 0 := by positivity
  have hp' : p ≠ 0 := hp.ne'
  have hm : m = s*(p^2+(a^2+Q^2))/(2*p) := by field_simp; linarith
  have hs : s^2 = ((1-a^2)*p + p^2 - (a^2+Q^2))/p := by field_simp; linarith
  have hJ : (a*m/(1+a^2)^2)^2 = a^2*s^2*(p^2+(a^2+Q^2))^2/(4*p^2*(1+a^2)^4) := by
    rw [hm]; field_simp; ring
  rw [hJ, hs]; field_simp; ring

/-- the positive root of D² - q²D - J² is the flat extremal Kerr-Newman mass squared -/
theorem extremal_mass_root (q2 J : ℝ) :
    ((q2+√(q2^2+4*J^2))/2)^2 - q2*((q2+√(q2^2+4*J^2))/2) - J^2 = 0 := by
  have := Real.sq_sqrt (show 0 ≤ q2^2+4*J^2 by positivity)
  nlinarith

theorem mext_le (D q2 J : ℝ) (hD : 0 < D) (h : 0 ≤ D^2 - q2*D - J^2) :
    (q2+√(q2^2+4*J^2))/2 ≤ D := by
  have h1 : q2 ≤ D := by
    by_contra hc
    nlinarith [sq_nonneg J, mul_pos hD (sub_pos.mpr (not_le.mp hc))]
  have : √(q2^2+4*J^2) ≤ 2*D - q2 :=
    Real.sqrt_le_iff.mpr ⟨by linarith, by nlinarith⟩
  linarith

/-- MAIN: 1 - (S₊+S_c)/S_dS ≥ 2 M_ext(J,Q) for any two distinct positive roots -/
theorem entropy_gap (x y a Q m : ℝ) (hx : 0 < x) (hxy : x < y)
    (h1 : (x^2+a^2)*(1-x^2) - 2*m*x + Q^2 = 0) (h2 : (y^2+a^2)*(1-y^2) - 2*m*y + Q^2 = 0) :
    2*√(((Q/(1+a^2))^2+√(((Q/(1+a^2))^2)^2+4*(a*m/(1+a^2)^2)^2))/2)
      ≤ 1 - (x^2+y^2+2*a^2)/(1+a^2) := by
  have hy : 0 < y := hx.trans hxy
  have hp : 0 < x*y := mul_pos hx hy
  have hX : 0 < 1+a^2 := by positivity
  have e1 := roots_E1 x y a Q m hxy.ne h1 h2
  have e2 := roots_E2 x y a Q m hxy.ne h1 h2
  have e3 : (x+y)^2*(x*y) = (1-a^2)*(x*y) + (x*y)^2 - (a^2+Q^2) := by linarith [e1]
  have hsq := square_identity (x*y) a Q m (x+y) hp e2 e3
  set d := ((x*y)^2+(a^2+Q^2))/(2*(x*y)*(1+a^2)) with hd
  have hb : 0 < (x*y)^2+(a^2+Q^2) := by positivity
  have hdpos : 0 < d := by rw [hd]; positivity
  have hdef : 1 - (x^2+y^2+2*a^2)/(1+a^2) = 2*d := by
    rw [hd, ← e1]; field_simp; ring
  have key : 0 ≤ (d^2)^2 - (Q/(1+a^2))^2*d^2 - (a*m/(1+a^2)^2)^2 := by
    rw [hsq]; positivity
  have := mext_le (d^2) ((Q/(1+a^2))^2) (a*m/(1+a^2)^2) (by positivity) key
  rw [hdef]
  have h3 := Real.sqrt_le_sqrt this
  rw [Real.sqrt_sq hdpos.le] at h3
  linarith

/-- equality in the square identity is exactly the lukewarm condition p + w = 2a² -/
theorem equality_iff (p a b D : ℝ) (hp : 0 < p) (hD : 0 < D) :
    D * ((p^2-b)/p - 2*a^2)^2/(4*(1+a^2)^2) = 0 ↔ p + -b/p = 2*a^2 := by
  have hX : (4*(1+a^2)^2) ≠ 0 := by positivity
  have e : (p^2-b)/p - 2*a^2 = p + -b/p - 2*a^2 := by field_simp; ring
  rw [e, div_eq_zero_iff]
  constructor
  · rintro (h | h)
    · rcases mul_eq_zero.mp h with h | h
      · exact absurd h hD.ne'
      · have := pow_eq_zero_iff (two_ne_zero) |>.mp h; linarith
    · exact absurd h hX
  · intro h; left; rw [h]; ring

theorem lukewarm_iff_equal_T (x y a w : ℝ) (hx : 0 < x) (hxy : x < y) :
    (x^2+(x+y)*x+w)*(y^2+a^2) = (y^2+(x+y)*y+w)*(x^2+a^2) ↔ x*y + w = 2*a^2 := by
  have key : (x^2+(x+y)*x+w)*(y^2+a^2) - (y^2+(x+y)*y+w)*(x^2+a^2)
      = (y-x)*(x+y)*(x*y+w-2*a^2) := by ring
  have h1 : (y-x)*(x+y) ≠ 0 := (mul_pos (by linarith) (by linarith)).ne'
  constructor
  · intro h
    have h0 : (y-x)*(x+y)*(x*y+w-2*a^2) = 0 := by rw [← key]; linarith
    rcases mul_eq_zero.mp h0 with h' | h'
    · exact absurd h' h1
    · linarith
  · intro h
    have : (y-x)*(x+y)*(x*y+w-2*a^2) = 0 := by rw [show x*y+w-2*a^2 = 0 by linarith]; ring
    linarith [key]

/-- on the lukewarm Kerr-dS line the deficit is 2√J with J = a²/(1+a²) -/
theorem lukewarm_closed (a s : ℝ) (ha : 0 < a) (hs : 0 < s) (h : s^2 = 1+a^2) :
    1 - (s^2 - 2*(a^2+a*s) + 2*a^2)/(1+a^2) = 2*√(a^2/(1+a^2)) := by
  rw [← h, Real.sqrt_div (sq_nonneg a), Real.sqrt_sq ha.le, Real.sqrt_sq hs.le]
  field_simp; ring

/-! ### B. Modular mismatch and type -/
theorem omega_gap (x y a : ℝ) (ha : 0 < a) (hx : 0 < x) (hxy : x < y) :
    a*(1-y^2)/(y^2+a^2) < a*(1-x^2)/(x^2+a^2) := by
  rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  have : 0 < a*(1+a^2)*((y-x)*(y+x)) := by
    have := sub_pos.mpr hxy; have : 0 < y + x := by linarith
    positivity
  nlinarith

/-- for a ≠ 0 the two horizon modular flows never coincide: no trace with one clock and gyroscope -/
theorem mismatch_ne_zero (x y a bp bc : ℝ) (ha : 0 < a) (hx : 0 < x) (hxy : x < y) (hb : 0 < bp) :
    ¬ (bp = bc ∧ bp*(a*(1-x^2)/(x^2+a^2)) = bc*(a*(1-y^2)/(y^2+a^2))) := by
  rintro ⟨h1, h2⟩
  have := omega_gap x y a ha hx hxy
  rw [← h1] at h2
  exact absurd (mul_left_cancel₀ hb.ne' h2) this.ne'

theorem stabilizer_unequal (bp bc s : ℝ) (h : bp ≠ bc) : bp*s = bc*s ↔ s = 0 := by
  constructor
  · intro e
    have : (bp-bc)*s = 0 := by linarith
    rcases mul_eq_zero.mp this with h' | h'
    · exact absurd (by linarith) h
    · exact h'
  · rintro rfl; ring

theorem stabilizer_periodic (w s : ℝ) (hw : 0 < w) :
    (∃ n : ℤ, w*s = 2*π*n) ↔ ∃ n : ℤ, s = n*(2*π/w) := by
  constructor
  · rintro ⟨n, h⟩; exact ⟨n, by field_simp; linarith⟩
  · rintro ⟨n, h⟩; exact ⟨n, by rw [h]; field_simp⟩

/-- flat Kerr: β Ω_H = 2π a/√(M²-a²) -/
theorem kerr_weight (M a b : ℝ) (hM : 0 < M) (hb : 0 < b) :
    (2*π/(b/(2*M*(M+b))))*(a/(2*M*(M+b))) = 2*π*a/b := by
  have : 0 < M + b := by linarith
  field_simp

/-! ### C. Traces -/
theorem exchange_diverges (c : ℝ) : ¬ Integrable (fun x : ℝ => exp (c*x)) := by
  intro h
  rcases le_total 0 c with hc | hc
  · have h1 : IntegrableOn (fun _ : ℝ => (1:ℝ)) (Ioi 0) := by
      refine Integrable.mono' (h.integrableOn) (by fun_prop) ?_
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
      simpa using mul_nonneg hc (le_of_lt hx)
    simp [IntegrableOn, integrable_const_iff, isFiniteMeasure_restrict] at h1
  · have h1 : IntegrableOn (fun _ : ℝ => (1:ℝ)) (Iio 0) := by
      refine Integrable.mono' (h.integrableOn) (by fun_prop) ?_
      filter_upwards [ae_restrict_mem measurableSet_Iio] with x hx
      simpa using mul_nonneg_of_nonpos_of_nonpos hc (le_of_lt hx)
    simp [IntegrableOn, integrable_const_iff, isFiniteMeasure_restrict] at h1

theorem spin_exchange_diverges (c : ℝ) : ¬ Summable (fun j : ℤ => exp (c*j)) := by
  intro h
  rcases le_total 0 c with hc | hc
  · have h1 := (h.comp_injective Nat.cast_injective).tendsto_atTop_zero
    have h2 := ge_of_tendsto' (b := (1:ℝ)) h1 (fun n => by
      simpa using mul_nonneg hc (Nat.cast_nonneg n))
    linarith
  · have inj : Function.Injective (fun n : ℕ => -(n:ℤ)) := fun a b h => by simpa using h
    have h1 := (h.comp_injective inj).tendsto_atTop_zero
    have h2 := ge_of_tendsto' (b := (1:ℝ)) h1 (fun n => by
      simpa using mul_nonpos_of_nonpos_of_nonneg hc (Nat.cast_nonneg n))
    linarith

/-- a gyroscope with rotational energy ∝ j² has a finite trace, for any frame rotation c -/
theorem gyro_summable (b c : ℝ) (hb : 0 < b) : Summable (fun j : ℤ => exp (-b*j^2 + c*j)) := by
  have hbound : ∀ t : ℝ, 0 ≤ t → ∀ e : ℝ, |e| ≤ |c| →
      -b*t^2 + e*t ≤ (|c|+1)^2/(4*b) + -t := by
    intro t ht e he
    have h1 : e*t ≤ (|c|)*t := mul_le_mul_of_nonneg_right ((le_abs_self e).trans he) ht
    have h2 : (|c|+1)*t - b*t^2 ≤ (|c|+1)^2/(4*b) := by
      rw [le_div_iff₀ (by positivity)]
      nlinarith [sq_nonneg (2*b*t - (|c|+1))]
    linarith
  have hs : Summable (fun n : ℕ => exp ((|c|+1)^2/(4*b)) * exp (-(n:ℝ))) :=
    Real.summable_exp_neg_nat.mul_left _
  refine Summable.of_nat_of_neg ?_ ?_
  · refine Summable.of_nonneg_of_le (fun n => (exp_pos _).le) (fun n => ?_) hs
    rw [← exp_add]; apply exp_le_exp.mpr
    simpa using hbound n (Nat.cast_nonneg n) c le_rfl
  · refine Summable.of_nonneg_of_le (fun n => (exp_pos _).le) (fun n => ?_) hs
    rw [← exp_add]; apply exp_le_exp.mpr
    have := hbound n (Nat.cast_nonneg n) (-c) (by simp)
    push_cast; nlinarith

theorem clock_trace : ∫ e in Ioi (0:ℝ), exp (-e) = 1 := integral_exp_neg_Ioi_zero

/-! ### D. Entropy production -/
/-- s(n) - x n ≥ log(1+n) whenever e^x ≤ 1 + 1/n -/
theorem rate_lower (n x : ℝ) (hn : 0 < n) (hx : x ≤ log (1+n) - log n) :
    log (1+n) ≤ (n+1)*log (1+n) - n*log n - x*n := by nlinarith

theorem superradiant_rate (n x : ℝ) (hn : 0 < n) (hx : x ≤ 0) :
    log (1+n) + (|x|)*n ≤ (n+1)*log (1+n) - n*log n - x*n := by
  rw [abs_of_nonpos hx]
  have : log n ≤ log (1+n) := log_le_log hn (by linarith)
  nlinarith

/-- a non-superradiant mode (0<Γ≤1, x>0) always satisfies the hypothesis of rate_lower -/
theorem beam_splitter_ok (G x : ℝ) (hG : 0 < G) (hG1 : G ≤ 1) (hx : 0 < x) :
    x ≤ log (1+G/(exp x-1)) - log (G/(exp x-1)) := by
  have he : 0 < exp x - 1 := by linarith [add_one_lt_exp hx.ne']
  have hn : 0 < G/(exp x-1) := by positivity
  rw [← log_div (by positivity) hn.ne', le_log_iff_exp_le (by positivity)]
  rw [le_div_iff₀ hn, mul_div_assoc', div_le_iff₀ he, add_mul, div_mul_cancel₀ _ he.ne']
  nlinarith

theorem superradiant_occupation_pos (G x : ℝ) (hG : G < 0) (hx : x < 0) : 0 < G/(exp x-1) :=
  div_pos_of_neg_of_neg hG (by linarith [exp_lt_one' hx])

/-- one formula covers both the beam splitter and the amplifier -/
theorem amplifier_formula (G x Nc : ℝ) (hx : x < 0) :
    (1-G)*Nc + ((1-G)-1)*(1/(exp (-x)-1)+1) = (1-G)*Nc + G*(1/(exp x-1)) := by
  have h1 : exp x - 1 ≠ 0 := by linarith [exp_lt_one' hx] |> fun h : exp x - 1 < 0 => h.ne
  have h2 : exp (-x) - 1 ≠ 0 := by
    have : 1 < exp (-x) := Real.one_lt_exp_iff.mpr (by linarith)
    linarith [this] |> fun h : 0 < exp (-x) - 1 => h.ne'
  have h3 : exp (-x) * exp x = 1 := by rw [← exp_add]; simp
  field_simp
  linear_combination (-G)*h3

/-- Clausius form: force (xc - xh) times current G (f xh - f xc) is nonnegative, both signs of xh -/
theorem clausius (G xh xc : ℝ) (hc : 0 < xc) (hh : xh ≠ 0) (hG : 0 ≤ G*xh) :
    0 ≤ (xc-xh)*(G*(1/(exp xh-1) - 1/(exp xc-1))) := by
  have ec : 0 < exp xc - 1 := by linarith [add_one_lt_exp hc.ne']
  rcases lt_or_gt_of_ne hh with h | h
  · have eh : exp xh - 1 < 0 := by linarith [exp_lt_one' h]
    have hG' : G ≤ 0 := by by_contra hc'; nlinarith [mul_neg_of_pos_of_neg (not_le.mp hc') h]
    have : 1/(exp xh-1) - 1/(exp xc-1) ≤ 0 := by
      have := one_div_neg.mpr eh; have := one_div_pos.mpr ec; linarith
    exact mul_nonneg (by linarith) (mul_nonneg_of_nonpos_of_nonpos hG' this)
  · have eh : 0 < exp xh - 1 := by linarith [add_one_lt_exp h.ne']
    have hG' : 0 ≤ G := by by_contra hc'; nlinarith [mul_neg_of_neg_of_pos (not_le.mp hc') h]
    rw [mul_left_comm]
    refine mul_nonneg hG' ?_
    rcases le_total xh xc with hle | hle
    · exact mul_nonneg (by linarith) (sub_nonneg.mpr
        (one_div_le_one_div_of_le eh (by linarith [exp_le_exp.mpr hle])))
    · exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (sub_nonpos.mpr
        (one_div_le_one_div_of_le ec (by linarith [exp_le_exp.mpr hle])))

end Horizons
