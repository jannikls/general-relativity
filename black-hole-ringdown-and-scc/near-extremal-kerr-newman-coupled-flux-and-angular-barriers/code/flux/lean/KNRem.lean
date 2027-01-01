import Mathlib
/-! Uniform remainder envelope for the near-extremal Kerr-Newman cone.  M=1. -/
namespace KNRem
open Real

/-! ### A. The exact first-order factor and thermal integration by parts -/
noncomputable def bose (x : ℝ) : ℝ := 1/(exp (2*π*x) - 1)

theorem exp_sub_one_ne (x : ℝ) (hx : x ≠ 0) : exp (2*π*x) - 1 ≠ 0 := by
  intro h
  have h1 : exp (2*π*x) = 1 := by linarith
  rw [Real.exp_eq_one_iff] at h1
  have hp := Real.pi_pos
  rcases mul_eq_zero.mp h1 with h2 | h2
  · linarith
  · exact hx h2

theorem bose_deriv (x : ℝ) (hx : x ≠ 0) :
    HasDerivAt bose (-(2*π)*bose x*(1+bose x)) x := by
  have hne := exp_sub_one_ne x hx
  have h : HasDerivAt (fun y : ℝ => exp (2*π*y) - 1) (exp (2*π*x)*(2*π)) x := by
    have := (((hasDerivAt_id' x).const_mul (2*π)).exp).sub_const 1
    simpa using this
  have h2 := h.fun_inv hne
  have e : bose = fun y : ℝ => (exp (2*π*y) - 1)⁻¹ := by funext y; simp [bose, one_div]
  rw [e]
  refine h2.congr_deriv ?_
  field_simp
  ring

theorem coth_bose (x : ℝ) (hx : x ≠ 0) : cosh (π*x)/sinh (π*x) = 1 + 2*bose x := by
  have hne := exp_sub_one_ne x hx
  have e2 : exp (2*π*x) = exp (π*x) * exp (π*x) := by rw [← exp_add]; ring_nf
  have hpos := exp_pos (π*x)
  have hs : sinh (π*x) ≠ 0 := by
    rw [Ne, Real.sinh_eq_zero]; exact mul_ne_zero Real.pi_pos.ne' hx
  have hn2 : exp (π*x)^2 - 1 ≠ 0 := by rw [e2] at hne; simpa [sq] using hne
  rw [div_eq_iff hs, bose, cosh_eq, sinh_eq, exp_neg, e2, ← sq]
  generalize exp (π*x) = y at hpos hn2 ⊢
  have hy : y ≠ 0 := hpos.ne'
  have k : (1/(y^2-1))*(y^2-1) = 1 := by field_simp
  have k2 : y*y⁻¹ = 1 := mul_inv_cancel₀ hy
  field_simp
  ring

/-- Coulomb factor times near-zone factor: slope at d=0 is 4 pi sigma (1+n(x)). -/
theorem near_factor (s x : ℝ) (hx : x ≠ 0) :
    HasDerivAt (fun d : ℝ => exp (2*π*s*d) * (sinh (π*(x+2*s*d))/sinh (π*x)))
      (4*π*s*(1+bose x)) 0 := by
  have h1 : HasDerivAt (fun d : ℝ => exp (2*π*s*d)) (exp (2*π*s*0)*(2*π*s)) 0 := by
    have := ((hasDerivAt_id' (0:ℝ)).const_mul (2*π*s)).exp
    simpa using this
  have h2 : HasDerivAt (fun d : ℝ => π*(x+2*s*d)) (π*(2*s)) 0 := by
    have := (((hasDerivAt_id' (0:ℝ)).const_mul (2*s)).const_add x).const_mul π
    simpa using this
  have h3 := (h2.sinh).div_const (sinh (π*x))
  refine (h1.fun_mul h3).congr_deriv ?_
  have hs : sinh (π*x) ≠ 0 := by
    rw [Ne, Real.sinh_eq_zero]; exact mul_ne_zero Real.pi_pos.ne' hx
  have hc := coth_bose x hx
  rw [div_eq_iff hs] at hc
  simp only [mul_zero, add_zero, exp_zero, one_mul]
  rw [hc]; field_simp; ring

/-- First-order flux integrand: n(x-2sd) and the transmission factor combine. -/
theorem flux_first_order (s x L : ℝ) (hx : x ≠ 0) :
    HasDerivAt (fun d : ℝ => -(1/4)*L*(x-2*s*d)*(1+4*d)*(bose (x-2*s*d) *
        (exp (2*π*s*d) * (sinh (π*(x+2*s*d))/sinh (π*x)))))
      (-(1/4)*L*bose x*(4*x-2*s+8*π*s*x*(1+bose x))) 0 := by
  have hs : sinh (π*x) ≠ 0 := by
    rw [Ne, Real.sinh_eq_zero]; exact mul_ne_zero Real.pi_pos.ne' hx
  have a1 : HasDerivAt (fun d : ℝ => x-2*s*d) (-(2*s)) 0 := by
    have := ((hasDerivAt_id' (0:ℝ)).const_mul (2*s)).const_sub x
    simpa using this
  have a2 : HasDerivAt (fun d : ℝ => 1+4*d) 4 0 := by
    have := ((hasDerivAt_id' (0:ℝ)).const_mul 4).const_add 1
    simpa using this
  have b0 : HasDerivAt bose (-(2*π)*bose x*(1+bose x)) (x-2*s*0) := by
    simpa using bose_deriv x hx
  have b1 := b0.comp (0:ℝ) a1
  have c1 := near_factor s x hx
  have t := ((a1.const_mul (-(1/4)*L)).fun_mul a2).fun_mul (b1.fun_mul c1)
  refine t.congr_deriv ?_
  simp only [Function.comp, mul_zero, sub_zero, add_zero, exp_zero, one_mul, mul_one, div_self hs]
  ring

/-- The n(1+n) term is a total derivative minus a polynomial times n. -/
theorem by_parts (W : ℝ → ℝ) (W' s h : ℝ) (hW : HasDerivAt W W' s) (hx : s - h ≠ 0) :
    HasDerivAt (fun t => W t * bose (t-h))
      (W' * bose (s-h) - 2*π*W s*bose (s-h)*(1+bose (s-h))) s := by
  have b := (bose_deriv (s-h) hx).comp s ((hasDerivAt_id' s).sub_const h)
  refine (hW.fun_mul b).congr_deriv ?_
  simp only [Function.comp, mul_one]; ring

/-! ### B. Exact relations behind the thermal-suppression lemma -/
/-- Flux balance on both sides of r_- fixes the regular part of the continued solution. -/
theorem continuation_solve (p q v w r a b : ℝ) (hp : p ≠ 0) (hb : 1 < b)
    (h1 : p*(v-w) = q*(r-a)) (h2 : p*(v-b*w) = -(q*(1-r)*(a*b))) :
    v = q/p*r*(1-a)/(1-1/b) := by
  have hb0 : b ≠ 0 := by linarith
  have hb1 : b - 1 ≠ 0 := by linarith
  have key : p*v*(b-1) = q*b*r*(1-a) := by linear_combination b*h1 - h2
  have e : 1 - 1/b = (b-1)/b := by field_simp
  rw [e]; field_simp; linear_combination key

/-- Unruh covariance rewritten through V = D R + a E (one channel). -/
theorem covariance_identity (D E R a : ℝ) (ha : 1 - a^2 ≠ 0) :
    D^2*(1-R^2) + (1+a^2)/(1-a^2)*(D^2*R^2+E^2) + 2*(2*a/(1-a^2))*(D*R*E)
      = 2*D^2*(1-R^2) - (D^2-E^2) + 2/(1-a^2)*(D*R+a*E)^2 := by
  field_simp; ring

theorem occupation_split (k X Z : ℝ) :
    k*(1-exp (-2*X))/(1-exp (-2*Z)) - k/(1-exp (-2*Z)) = -(k*exp (-2*X)/(1-exp (-2*Z))) := by
  ring

/-- Interior conversion is thermally small whenever the exterior does not transmit fully. -/
theorem conversion_bound (e c η r : ℝ) (hη0 : 0 ≤ η) (hη : η < 1)
    (h : e^2 + r ≤ (c+η*e)^2) :
    e ≤ (c*η + sqrt (c^2*η^2+(1-η^2)*(c^2-r)))/(1-η^2) := by
  have h1 : 0 < 1-η^2 := by nlinarith
  rw [le_div_iff₀ h1]
  have : e*(1-η^2) - c*η ≤ sqrt (c^2*η^2+(1-η^2)*(c^2-r)) := by
    apply Real.le_sqrt_of_sq_le
    have h2 : (1-η^2)*(e^2+r) ≤ (1-η^2)*(c+η*e)^2 := mul_le_mul_of_nonneg_left h h1.le
    nlinarith [h2]
  linarith

theorem eta_small (a τ : ℝ) (hτ : τ ≤ 1/2) : a^2/(1-τ) ≤ 2*a^2 := by
  have h : 0 < 1-τ := by linarith
  rw [div_le_iff₀ h]; nlinarith [sq_nonneg a]

/-! ### C. Exact polynomials -/
noncomputable def F0 (a : ℝ) : ℝ := -59/5544 - 223/3240*a^2 - 1457/11340*a^4 + 1/135*a^6 + 671/3780*a^8 + 52/567*a^10
noncomputable def F2 (a : ℝ) : ℝ := -(113/3780)*a^2 - 31/324*a^4 + 1/270*a^6 + 641/3780*a^8 + 205/2268*a^10
noncomputable def E0 (a : ℝ) : ℝ := -1019/2772 - 2153/756*a^2 - 39677/5670*a^4 - 23/5*a^6 + 3319/1890*a^8 + 1816/2835*a^10
noncomputable def E2 (a : ℝ) : ℝ := -(757/567)*a^2 - 10063/1890*a^4 - 1139/270*a^6 + 3193/1890*a^8 + 239/378*a^10
noncomputable def P (a : ℝ) : ℝ := F0 a + F2 a
noncomputable def Q (a : ℝ) : ℝ := F0 a - F2 a/2
noncomputable def P1 (a : ℝ) : ℝ := E0 a + E2 a
noncomputable def Q1 (a : ℝ) : ℝ := E0 a - E2 a/2

theorem pole_first (a : ℝ) : P1 a = -1019/2772 - 9487/2268*a^2 - 34933/2835*a^4 - 2381/270*a^6 + 3256/945*a^8 + 1031/810*a^10 := by
  unfold P1 E0 E2; ring
theorem equator_first (a : ℝ) : Q1 a = -1019/2772 - 4945/2268*a^2 - 9833/2268*a^4 - 269/108*a^6 + 689/756*a^8 + 3679/11340*a^10 := by
  unfold Q1 E0 E2; ring
/-- Coefficients of F1 (average) from the Bose moments 1/504, 1/480, 1/264, ... and the superradiant steps. -/
theorem F1_average_coeffs :
    ((-104/3)*(1/504) + (-680/9)*(1/480) + (-112/3)*(1/264) : ℚ) = -1019/2772 ∧
    ((-256/3)*(1/240) + (-600)*(1/504) + (-5624/9)*(1/480) : ℚ) = -2153/756 ∧
    ((-16/3)*(1/24) + (-8536/9)*(1/240) + (-12808/9)*(1/504) : ℚ) = -39677/5670 ∧
    ((-272/3)*(1/24) + (-1904/9)*(1/240) + (8/135)*1 : ℚ) = -23/5 ∧
    ((17/270)*1 + (320/189)*1 : ℚ) = 3319/1890 ∧
    ((8/945)*1 + (256/405)*1 : ℚ) = 1816/2835 := by norm_num
/-- Coefficients of F1 (p2) from the Bose moments 1/504, 1/480, 1/264, ... and the superradiant steps. -/
theorem F1_p2_coeffs :
    ((-128/3)*(1/240) + (-2528/9)*(1/504) + (-288)*(1/480) : ℚ) = -757/567 ∧
    ((-8/3)*(1/24) + (-728)*(1/240) + (-3296/3)*(1/504) : ℚ) = -10063/1890 ∧
    ((-248/3)*(1/24) + (-1736/9)*(1/240) + (4/135)*1 : ℚ) = -1139/270 ∧
    ((-1/270)*1 + (320/189)*1 : ℚ) = 3193/1890 ∧
    ((1/5670)*1 + (256/405)*1 : ℚ) = 239/378 := by norm_num

/-! ### D. Envelope -/
theorem log_env (d d0 : ℝ) (hd : 0 < d) (h : d ≤ d0) (h1 : d0 ≤ 1) :
    d*(1+log (1/d)) ≤ d0*(1+log (1/d0)) := by
  have h0 : 0 < d0 := lt_of_lt_of_le hd h
  have e : log (1/d) = log (1/d0) + log (d0/d) := by
    rw [← Real.log_mul (by positivity) (by positivity)]; congr 1; field_simp
  have l : log (d0/d) ≤ d0/d - 1 := Real.log_le_sub_one_of_pos (by positivity)
  have l0 : 0 ≤ log (1/d0) := Real.log_nonneg (by rw [le_div_iff₀ h0]; linarith)
  have m : d*log (d0/d) ≤ d0 - d := by
    have := mul_le_mul_of_nonneg_left l hd.le
    have e2 : d*(d0/d-1) = d0 - d := by field_simp
    linarith
  rw [e]
  nlinarith [mul_le_mul_of_nonneg_right h l0]

theorem log_two_hundred : log 200 ≤ 53269/10000 := by
  have e : (200:ℝ) = 2^8 * (200/256) := by norm_num
  have h1 : log (200/256:ℝ) ≤ 200/256 - 1 := Real.log_le_sub_one_of_pos (by norm_num)
  rw [e, Real.log_mul (by norm_num) (by norm_num), Real.log_pow]
  have := Real.log_two_lt_d9
  push_cast; norm_num at h1 ⊢; linarith

noncomputable def err (d : ℝ) : ℝ := 100*d^2*(1+log (1/d))

theorem err_linear (d : ℝ) (hd : 0 < d) (h : d ≤ 1/200) : err d ≤ 16/5*d := by
  have h1 := log_env d (1/200) hd h (by norm_num)
  have h2 : log (1/(1/200:ℝ)) ≤ 53269/10000 := by
    have : (1/(1/200:ℝ)) = 200 := by norm_num
    rw [this]; exact log_two_hundred
  have h3 : d*(1+log (1/d)) ≤ 16/500 := by nlinarith
  unfold err; nlinarith

/-- The hypothesis tested numerically: second-order envelope at the pole (gp) and equator (ge). -/
def Env (gp ge : ℝ → ℝ → ℝ) : Prop := ∀ d a, 0 < d → d ≤ 1/200 → 17/20 ≤ a → a ≤ 107/100 →
  |gp d a - (P a + d*P1 a)| ≤ err d ∧ |ge d a - (Q a + d*Q1 a)| ≤ err d

theorem sq_shift (a l : ℝ) (hl : 0 ≤ l) (h : l ≤ a) : ∃ v, 0 ≤ v ∧ a^2 = l^2 + v :=
  ⟨a^2-l^2, by nlinarith, by ring⟩

theorem P_pos (a : ℝ) (h : 49/50 ≤ a) : 0 < P a := by
  obtain ⟨v, hv, e⟩ := sq_shift a (49/50) (by norm_num) h
  have : P a = -59/5544 - 2239/22680*(a^2) - 1271/5670*(a^2)^2 + 1/90*(a^2)^3 + 328/945*(a^2)^4 + 59/324*(a^2)^5 := by
    unfold P F0 F2; ring
  rw [this, e]
  nlinarith [hv, pow_nonneg hv 2, pow_nonneg hv 3, pow_nonneg hv 4, pow_nonneg hv 5]

theorem P_comb_pos (a : ℝ) (h : 49/50 ≤ a) : 0 < P a + 1/200*(P1 a - 16/5) := by
  obtain ⟨v, hv, e⟩ := sq_shift a (49/50) (by norm_num) h
  have : P a + 1/200*(P1 a - 16/5) = -59/5544 - 2239/22680*(a^2) - 1271/5670*(a^2)^2 + 1/90*(a^2)^3 + 328/945*(a^2)^4 + 59/324*(a^2)^5
     + 1/200*(-1019/2772 - 9487/2268*(a^2) - 34933/2835*(a^2)^2 - 2381/270*(a^2)^3 + 3256/945*(a^2)^4 + 1031/810*(a^2)^5 - 16/5) := by
    unfold P P1 F0 F2 E0 E2; ring
  rw [this, e]
  nlinarith [hv, pow_nonneg hv 2, pow_nonneg hv 3, pow_nonneg hv 4, pow_nonneg hv 5]

theorem Q_neg (a : ℝ) (h : 17/20 ≤ a) (h2 : a ≤ 49/50) : Q a < 0 := by
  obtain ⟨v, hv, e⟩ := sq_shift a (17/20) (by norm_num) h
  have hv2 : v ≤ 2379/10000 := by nlinarith
  have : Q a = -59/5544 - 611/11340*(a^2) - 1829/22680*(a^2)^2 + 1/180*(a^2)^3 + 701/7560*(a^2)^4 + 211/4536*(a^2)^5 := by
    unfold Q F0 F2; ring
  rw [this, e]
  nlinarith [pow_le_pow_left₀ hv hv2 2, pow_le_pow_left₀ hv hv2 3, pow_le_pow_left₀ hv hv2 4, pow_le_pow_left₀ hv hv2 5]

theorem Q1_neg (a : ℝ) (h : 17/20 ≤ a) (h2 : a ≤ 49/50) : Q1 a + 16/5 < 0 := by
  obtain ⟨v, hv, e⟩ := sq_shift a (17/20) (by norm_num) h
  have hv2 : v ≤ 2379/10000 := by nlinarith
  have : Q1 a = -1019/2772 - 4945/2268*(a^2) - 9833/2268*(a^2)^2 - 269/108*(a^2)^3 + 689/756*(a^2)^4 + 3679/11340*(a^2)^5 := by
    unfold Q1 E0 E2; ring
  rw [this, e]
  nlinarith [hv, pow_nonneg hv 2, pow_le_pow_left₀ hv hv2 3, pow_le_pow_left₀ hv hv2 4, pow_le_pow_left₀ hv hv2 5]

variable {gp ge : ℝ → ℝ → ℝ}

/-- Pole flux positive on the whole window above alpha = 0.98. -/
theorem pole_pos (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (h : d ≤ 1/200) (h1 : 49/50 ≤ a) (h2 : a ≤ 107/100) :
    0 < gp d a := by
  have b := (abs_le.mp (H d a hd h (by linarith) h2).1).1
  have e := err_linear d hd h
  have p0 := P_pos a h1
  have p1 := P_comb_pos a h1
  rcases le_total 0 (P1 a - 16/5) with c | c
  · nlinarith [mul_nonneg hd.le c]
  · nlinarith [mul_le_mul_of_nonpos_right h c]

/-- Equator flux negative on the whole window below alpha = 0.98. -/
theorem equator_neg (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (h : d ≤ 1/200) (h1 : 17/20 ≤ a) (h2 : a ≤ 49/50) :
    ge d a < 0 := by
  have b := (abs_le.mp (H d a hd h h1 (by linarith)).2).2
  have e := err_linear d hd h
  nlinarith [Q_neg a h1 h2, mul_neg_of_pos_of_neg hd (Q1_neg a h1 h2)]

theorem pole_neg_low (H : Env gp ge) (d : ℝ) (hd : 0 < d) (h : d ≤ 1/200) : gp d (17/20) < 0 := by
  have b := (abs_le.mp (H d (17/20) hd h (by norm_num) (by norm_num)).1).2
  have e := err_linear d hd h
  have p0 : P (17/20) < -(6/100) := by unfold P F0 F2; norm_num
  have p1 : P1 (17/20) < -(11:ℝ) := by unfold P1 E0 E2; norm_num
  nlinarith

theorem equator_pos_high (H : Env gp ge) (d : ℝ) (hd : 0 < d) (h : d ≤ 1/200) : 0 < ge d (107/100) := by
  have b := (abs_le.mp (H d (107/100) hd h (by norm_num) (by norm_num)).2).1
  have e := err_linear d hd h
  have p0 : 81/1000 < Q (107/100) := by unfold Q F0 F2; norm_num
  have p1 : -(101/10:ℝ) < Q1 (107/100) := by unfold Q1 E0 E2; norm_num
  nlinarith

/-- Explicit d0 = 1/200: on the single ray alpha = 0.98 the pole focuses and the equator defocuses. -/
theorem bipolar_ray (H : Env gp ge) (d : ℝ) (hd : 0 < d) (h : d ≤ 1/200) : 0 < gp d (49/50) ∧ ge d (49/50) < 0 :=
  ⟨pole_pos H d _ hd h le_rfl (by norm_num), equator_neg H d _ hd h (by norm_num) le_rfl⟩

theorem all_pole_flips_below (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (h : d ≤ 1/200) (h2 : a ≤ 107/100)
    (hz : gp d a = 0) : a < 49/50 := by
  by_contra hc
  have := pole_pos H d a hd h (not_lt.mp hc) h2
  linarith

theorem all_equator_flips_above (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (h : d ≤ 1/200) (h1 : 17/20 ≤ a)
    (hz : ge d a = 0) : 49/50 < a := by
  by_contra hc
  have := equator_neg H d a hd h h1 (not_lt.mp hc)
  linarith

/-- Strict separation: every pole flip precedes every equator flip, for all 0 < d <= 1/200. -/
theorem strict_separation (H : Env gp ge) (d a b : ℝ) (hd : 0 < d) (h : d ≤ 1/200)
    (ha2 : a ≤ 107/100) (hb1 : 17/20 ≤ b) (hza : gp d a = 0) (hzb : ge d b = 0) : a < b :=
  (all_pole_flips_below H d a hd h ha2 hza).trans (all_equator_flips_above H d b hd h hb1 hzb)

theorem pole_flip_exists (H : Env gp ge) (d : ℝ) (hd : 0 < d) (h : d ≤ 1/200)
    (hc : ContinuousOn (gp d) (Set.Icc (17/20) (49/50))) : ∃ a ∈ Set.Ioo (17/20:ℝ) (49/50), gp d a = 0 := by
  have := intermediate_value_Ioo (by norm_num : (17/20:ℝ) ≤ 49/50) hc
  obtain ⟨a, ha, hz⟩ := this ⟨pole_neg_low H d hd h, (bipolar_ray H d hd h).1⟩
  exact ⟨a, ha, hz⟩

theorem equator_flip_exists (H : Env gp ge) (d : ℝ) (hd : 0 < d) (h : d ≤ 1/200)
    (hc : ContinuousOn (ge d) (Set.Icc (49/50) (107/100))) : ∃ a ∈ Set.Ioo (49/50:ℝ) (107/100), ge d a = 0 := by
  have := intermediate_value_Ioo (by norm_num : (49/50:ℝ) ≤ 107/100) hc
  obtain ⟨a, ha, hz⟩ := this ⟨(bipolar_ray H d hd h).2, equator_pos_high H d hd h⟩
  exact ⟨a, ha, hz⟩

/-- Uniform O(d) remainder with an explicit constant (q = 1). -/
theorem remainder_uniform (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (h : d ≤ 1/200) (h1 : 17/20 ≤ a) (h2 : a ≤ 107/100) :
    |gp d a - P a| ≤ 40*d ∧ |ge d a - Q a| ≤ 40*d := by
  obtain ⟨b1, b2⟩ := H d a hd h h1 h2
  have e := err_linear d hd h
  obtain ⟨v, hv, ev⟩ := sq_shift a (17/20) (by norm_num) h1
  have hv2 : v ≤ 42240/100000 := by nlinarith
  have k2 := pow_le_pow_left₀ hv hv2 2
  have k3 := pow_le_pow_left₀ hv hv2 3
  have k4 := pow_le_pow_left₀ hv hv2 4
  have k5 := pow_le_pow_left₀ hv hv2 5
  have n2 := pow_nonneg hv 2
  have n3 := pow_nonneg hv 3
  have n4 := pow_nonneg hv 4
  have n5 := pow_nonneg hv 5
  have p : |P1 a| ≤ 36 := by
    have : P1 a = -1019/2772 - 9487/2268*(a^2) - 34933/2835*(a^2)^2 - 2381/270*(a^2)^3 + 3256/945*(a^2)^4 + 1031/810*(a^2)^5 := by
      unfold P1 E0 E2; ring
    rw [this, ev, abs_le]; constructor <;> nlinarith
  have q : |Q1 a| ≤ 36 := by
    have : Q1 a = -1019/2772 - 4945/2268*(a^2) - 9833/2268*(a^2)^2 - 269/108*(a^2)^3 + 689/756*(a^2)^4 + 3679/11340*(a^2)^5 := by
      unfold Q1 E0 E2; ring
    rw [this, ev, abs_le]; constructor <;> nlinarith
  rw [abs_le] at b1 b2 p q
  constructor <;> rw [abs_le] <;> constructor <;> nlinarith

/-- Upward drift: at the limiting pole root the exact flux is still negative. -/
theorem pole_drift_up (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (h : d ≤ 1/200) (h1 : 9139/10000 ≤ a) (h2 : a ≤ 9140/10000)
    (hr : P a = 0) : gp d a < 0 := by
  have b := (abs_le.mp (H d a hd h (by linarith) (by linarith)).1).2
  have e := err_linear d hd h
  obtain ⟨v, hv, ev⟩ := sq_shift a (9139/10000) (by norm_num) h1
  have hv2 : v ≤ 1/1000 := by nlinarith
  have p : P1 a < -(15:ℝ) := by
    have : P1 a = -1019/2772 - 9487/2268*(a^2) - 34933/2835*(a^2)^2 - 2381/270*(a^2)^3 + 3256/945*(a^2)^4 + 1031/810*(a^2)^5 := by
      unfold P1 E0 E2; ring
    rw [this, ev]
    nlinarith [hv, pow_nonneg hv 2, pow_nonneg hv 3, pow_le_pow_left₀ hv hv2 4, pow_le_pow_left₀ hv hv2 5]
  nlinarith

theorem equator_drift_up (H : Env gp ge) (d a : ℝ) (hd : 0 < d) (h : d ≤ 1/200) (h1 : 10004/10000 ≤ a) (h2 : a ≤ 10005/10000)
    (hr : Q a = 0) : ge d a < 0 := by
  have b := (abs_le.mp (H d a hd h (by linarith) (by linarith)).2).2
  have e := err_linear d hd h
  obtain ⟨v, hv, ev⟩ := sq_shift a (10004/10000) (by norm_num) h1
  have hv2 : v ≤ 1/1000 := by nlinarith
  have p : Q1 a < -(8:ℝ) := by
    have : Q1 a = -1019/2772 - 4945/2268*(a^2) - 9833/2268*(a^2)^2 - 269/108*(a^2)^3 + 689/756*(a^2)^4 + 3679/11340*(a^2)^5 := by
      unfold Q1 E0 E2; ring
    rw [this, ev]
    nlinarith [hv, pow_nonneg hv 2, pow_nonneg hv 3, pow_le_pow_left₀ hv hv2 4, pow_le_pow_left₀ hv hv2 5]
  nlinarith

/-! ### E. Massive neutrinos and pair creation -/
/-- Above threshold s >= alpha/2 no mode of a massive flavour is superradiant: every mode is negative. -/
theorem massive_mode_negative (σ s α m w n : ℝ) (hσ : s ≤ σ) (hs : α/2 ≤ s) (hα : 0 ≤ α) (hm : m ≤ 1/2)
    (hw : 0 ≤ w) (hn : 0 ≤ n) : -((σ-m*α)*n*w) ≤ 0 := by
  have : 0 ≤ σ - m*α := by nlinarith
  have := mul_nonneg (mul_nonneg this hn) hw
  linarith

/-- Freeze-out: a flavour of mass mu>0 is eventually below any d^5, hence below the d^4-suppressed graviton-photon term. -/
theorem massive_freeze (μ : ℝ) (hμ : 0 < μ) : ∃ d1 > 0, ∀ d, 0 < d → d < d1 → exp (-(2*π*μ/d)) < d^5 := by
  have hc : 0 < 2*π*μ := by positivity
  refine ⟨(2*π*μ)^6/720, by positivity, fun d hd h => ?_⟩
  have hy : 0 ≤ 2*π*μ/d := by positivity
  have k := Real.pow_div_factorial_le_exp (2*π*μ/d) hy 6
  have f : ((Nat.factorial 6 : ℕ) : ℝ) = 720 := by norm_num [Nat.factorial]
  rw [f] at k
  rw [exp_neg, inv_lt_comm₀ (exp_pos _) (by positivity)]
  refine lt_of_lt_of_le ?_ k
  rw [inv_eq_one_div, div_pow, div_div, div_lt_div_iff₀ (by positivity) (by positivity)]
  have : d*720 < (2*π*μ)^6 := by rw [lt_div_iff₀ (by norm_num)] at h; exact h
  nlinarith [mul_lt_mul_of_pos_right this (pow_pos hd 5)]

/-- Any fixed positive pair-creation flux closes the electric island close enough to extremality. -/
theorem electron_closes (T C : ℝ) (hT : 0 < T) (hC : 0 < C) : ∃ d1 > 0, ∀ d, 0 < d → d < d1 → 0 < T - C*d^10 := by
  refine ⟨min 1 (T/C), by positivity, fun d hd h => ?_⟩
  have h1 : d < 1 := lt_of_lt_of_le h (min_le_left _ _)
  have h2 : d < T/C := lt_of_lt_of_le h (min_le_right _ _)
  have h3 : d^10 ≤ d := by
    have := pow_le_pow_of_le_one hd.le h1.le (show 1 ≤ 10 by norm_num); simpa using this
  rw [lt_div_iff₀ hC] at h2
  nlinarith [mul_le_mul_of_nonneg_left h3 hC.le]

/-- Without charged pair creation (magnetic hole, no light monopoles) the corner sign is that of F. -/
theorem magnetic_sign (F C d : ℝ) (hF : F < 0) (hC : 0 < C) (hd : 0 < d) (h : d < -F/C) : d^10*(F + C*d) < 0 := by
  rw [lt_div_iff₀ hC] at h
  exact mul_neg_of_pos_of_neg (by positivity) (by linarith)
end KNRem
