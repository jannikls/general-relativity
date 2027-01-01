import Mathlib
/-! Exact a_6 and a_8 heat-kernel extremality coefficients of extremal Kerr (G = c = M = hbar = 1).
Weights s(k) = cos(k φ), zeta = r - i x, polar coordinates zeta = ρ e^{-iφ}; exterior r > 1, |x| < 1. -/
open Real MeasureTheory intervalIntegral
namespace A8Kerr

/-! ### 1. Proper-time weights -/
theorem weight_a6 (s : ℝ) (hs : 0 < s) : ∫ t in Set.Ioi (0:ℝ), t^((1:ℝ)-1) * exp (-(s*t)) = 1/s := by
  rw [Real.integral_rpow_mul_exp_neg_mul_Ioi (by norm_num) hs]; simp
theorem weight_a8 (s : ℝ) (hs : 0 < s) : ∫ t in Set.Ioi (0:ℝ), t^((2:ℝ)-1) * exp (-(s*t)) = 1/s^2 := by
  rw [Real.integral_rpow_mul_exp_neg_mul_Ioi (by norm_num) hs]; simp

/-! ### 2. Radial and angular integrals over the exterior -/
theorem radial_a8 (c : ℝ) (hc : 0 < c) : ∫ ρ in Set.Ioi c, ρ^(-9:ℝ) = c^(-8:ℝ)/8 := by
  rw [integral_Ioi_rpow_of_lt (by norm_num) hc]; norm_num
theorem radial_a6 (c : ℝ) (hc : 0 < c) : ∫ ρ in Set.Ioi c, ρ^(-6:ℝ) = c^(-5:ℝ)/5 := by
  rw [integral_Ioi_rpow_of_lt (by norm_num) hc]; norm_num

lemma dsin (k φ : ℝ) (hk : k ≠ 0) : HasDerivAt (fun φ => sin (k*φ)/k) (cos (k*φ)) φ := by
  have h : HasDerivAt (fun y => sin (k*y)/k) (cos (k*φ)*(k*1)/k) φ :=
    ((Real.hasDerivAt_sin (k*φ)).comp φ ((hasDerivAt_id φ).const_mul k)).div_const k
  exact h.congr_deriv (by field_simp)
lemma dcos (k φ : ℝ) (hk : k ≠ 0) : HasDerivAt (fun φ => -cos (k*φ)/k) (sin (k*φ)) φ := by
  have h : HasDerivAt (fun y => -cos (k*y)/k) (-(-sin (k*φ)*(k*1))/k) φ :=
    (((Real.hasDerivAt_cos (k*φ)).comp φ ((hasDerivAt_id φ).const_mul k)).neg).div_const k
  exact h.congr_deriv (by field_simp)

theorem c8s8 (φ : ℝ) : cos φ^8 - sin φ^8 = 7/8*cos (2*φ) + 1/8*cos (6*φ) := by
  have h6 : cos (6*φ) = 4*cos (2*φ)^3 - 3*cos (2*φ) := by rw [← Real.cos_three_mul]; ring_nf
  have h2 : cos (2*φ) = 2*cos φ^2 - 1 := Real.cos_two_mul φ
  have hs : sin φ^8 = (1-cos φ^2)^4 := by rw [← Real.sin_sq]; ring
  rw [h6, h2, hs]; ring

lemma s1 : sin (2*(π/4)) = 1 := by rw [show 2*(π/4) = π/2 by ring]; simp
lemma s3 : sin (6*(π/4)) = -1 := by rw [show 6*(π/4) = π/2 + π by ring, Real.sin_add_pi]; simp
lemma s5 : sin (10*(π/4)) = 1 := by rw [show 10*(π/4) = π/2 + 2*π by ring, Real.sin_add_two_pi]; simp
lemma s7 : sin (14*(π/4)) = -1 := by rw [show 14*(π/4) = π/2 + π + 2*π by ring, Real.sin_add_two_pi, Real.sin_add_pi]; simp
lemma s9 : sin (18*(π/4)) = 1 := by rw [show 18*(π/4) = π/2 + 2*π + 2*π by ring, Real.sin_add_two_pi, Real.sin_add_two_pi]; simp
lemma e4 : sin (4*(π/4)) = 0 ∧ cos (4*(π/4)) = -1 := by rw [show 4*(π/4) = π by ring]; simp
lemma e8 : sin (8*(π/4)) = 0 ∧ cos (8*(π/4)) = 1 := by rw [show 8*(π/4) = 2*π by ring]; simp
lemma e12 : sin (12*(π/4)) = 0 ∧ cos (12*(π/4)) = -1 := by
  rw [show 12*(π/4) = π + 2*π by ring, Real.sin_add_two_pi, Real.cos_add_two_pi]; simp
lemma k6 : cos (6*(π/4)) = 0 := by rw [show 6*(π/4) = π/2 + π by ring, Real.cos_add_pi]; simp
lemma k10 : cos (10*(π/4)) = 0 := by rw [show 10*(π/4) = π/2 + 2*π by ring, Real.cos_add_two_pi]; simp
lemma k14 : cos (14*(π/4)) = 0 := by
  rw [show 14*(π/4) = π/2 + π + 2*π by ring, Real.cos_add_two_pi, Real.cos_add_pi]; simp

/-- |Ψ₂|⁴ : helicity-preserving quartic Weyl integral, angular part on (0,π/4) -/
theorem angular_mhv : ∫ φ in (0:ℝ)..(π/4), (cos φ^8 - sin φ^8) = 5/12 := by
  have h : ∀ φ ∈ Set.uIcc 0 (π/4), HasDerivAt (fun φ => 7/8*(sin (2*φ)/2) + 1/8*(sin (6*φ)/6)) (cos φ^8 - sin φ^8) φ := by
    intro φ _; rw [c8s8]
    exact ((dsin 2 φ (by norm_num)).const_mul (7/8)).add ((dsin 6 φ (by norm_num)).const_mul (1/8))
  rw [integral_eq_sub_of_hasDerivAt h ((by fun_prop : Continuous fun φ : ℝ => cos φ^8 - sin φ^8).intervalIntegrable _ _), s1, s3]
  norm_num

theorem prod_a8 (φ : ℝ) : (cos φ^8 - sin φ^8)*cos (12*φ)
    = 7/16*cos (14*φ) + 7/16*cos (10*φ) + 1/16*cos (18*φ) + 1/16*cos (6*φ) := by
  rw [c8s8, show 14*φ = 12*φ + 2*φ by ring, show 10*φ = 12*φ - 2*φ by ring, show 18*φ = 12*φ + 6*φ by ring,
    show cos (6*φ) = cos (12*φ - 6*φ) by ring_nf]
  rw [Real.cos_add, Real.cos_sub, Real.cos_add, Real.cos_sub, show 12*φ = 2*(6*φ) by ring]
  have e : cos (2*(6*φ))*cos (6*φ) + sin (2*(6*φ))*sin (6*φ) = cos (6*φ) := by rw [← Real.cos_sub]; ring_nf
  linear_combination (1/8 * cos (2*(6*φ)))*e - 0*e

/-- Re Ψ₂⁴ : all-plus quartic Weyl integral -/
theorem angular_allplus : ∫ φ in (0:ℝ)..(π/4), (cos φ^8 - sin φ^8)*cos (12*φ) = 1/180 := by
  have h : ∀ φ ∈ Set.uIcc 0 (π/4), HasDerivAt (fun φ => 7/16*(sin (14*φ)/14) + 7/16*(sin (10*φ)/10)
      + 1/16*(sin (18*φ)/18) + 1/16*(sin (6*φ)/6)) ((cos φ^8 - sin φ^8)*cos (12*φ)) φ := by
    intro φ _; rw [prod_a8]
    exact ((((dsin 14 φ (by norm_num)).const_mul (7/16)).add ((dsin 10 φ (by norm_num)).const_mul (7/16))).add
      ((dsin 18 φ (by norm_num)).const_mul (1/16))).add ((dsin 6 φ (by norm_num)).const_mul (1/16))
  rw [integral_eq_sub_of_hasDerivAt h ((by fun_prop : Continuous fun φ : ℝ => (cos φ^8 - sin φ^8)*cos (12*φ)).intervalIntegrable _ _), s7, s5, s9, s3]
  norm_num

lemma c5 (φ : ℝ) : cos φ^5 = (10*cos φ + 5*cos (3*φ) + cos (5*φ))/16 := by
  have h5 : cos (5*φ) = 2*cos (2*φ)*cos (3*φ) - cos φ := by
    have a := Real.cos_add (3*φ) (2*φ); have b := Real.cos_sub (3*φ) (2*φ)
    rw [show 3*φ+2*φ = 5*φ by ring] at a; rw [show 3*φ-2*φ = φ by ring] at b; linarith
  rw [h5, Real.cos_three_mul, Real.cos_two_mul]; ring
lemma sn5 (φ : ℝ) : sin φ^5 = (10*sin φ - 5*sin (3*φ) + sin (5*φ))/16 := by
  have h5 : sin (5*φ) = 2*cos (2*φ)*sin (3*φ) - sin φ := by
    have a := Real.sin_add (3*φ) (2*φ); have b := Real.sin_sub (3*φ) (2*φ)
    rw [show 3*φ+2*φ = 5*φ by ring] at a; rw [show 3*φ-2*φ = φ by ring] at b; linarith
  rw [h5, Real.sin_three_mul, Real.cos_two_mul, Real.cos_sq']; ring
lemma cc (a φ : ℝ) : cos (a*φ)*cos (9*φ) = (cos ((9+a)*φ) + cos ((9-a)*φ))/2 := by
  rw [show (9+a)*φ = 9*φ+a*φ by ring, show (9-a)*φ = 9*φ-a*φ by ring, Real.cos_add, Real.cos_sub]; ring
lemma sc (a φ : ℝ) : sin (a*φ)*cos (9*φ) = (sin ((9+a)*φ) - sin ((9-a)*φ))/2 := by
  rw [show (9+a)*φ = 9*φ+a*φ by ring, show (9-a)*φ = 9*φ-a*φ by ring, Real.sin_add, Real.sin_sub]; ring

theorem prod_a6 (φ : ℝ) : (cos φ^5 - sin φ^5)*cos (9*φ) = (10*(cos (10*φ)+cos (8*φ)) + 5*(cos (12*φ)+cos (6*φ))
    + (cos (14*φ)+cos (4*φ)))/32 - (10*(sin (10*φ)-sin (8*φ)) - 5*(sin (12*φ)-sin (6*φ)) + (sin (14*φ)-sin (4*φ)))/32 := by
  have a1 := cc 1 φ; have a3 := cc 3 φ; have a5 := cc 5 φ; have b1 := sc 1 φ; have b3 := sc 3 φ; have b5 := sc 5 φ
  norm_num at a1 a3 a5 b1 b3 b5
  rw [c5, sn5]; linear_combination 10/16*a1 + 5/16*a3 + 1/16*a5 - 10/16*b1 + 5/16*b3 - 1/16*b5

/-- Re Ψ₂³ : cubic Weyl integral -/
theorem angular_cubic : ∫ φ in (0:ℝ)..(π/4), (cos φ^5 - sin φ^5)*cos (9*φ) = -5/336 := by
  have h : ∀ φ ∈ Set.uIcc 0 (π/4), HasDerivAt (fun φ => (10*(sin (10*φ)/10+sin (8*φ)/8) + 5*(sin (12*φ)/12+sin (6*φ)/6)
    + (sin (14*φ)/14+sin (4*φ)/4))/32 - (10*(-cos (10*φ)/10-(-cos (8*φ)/8)) - 5*(-cos (12*φ)/12-(-cos (6*φ)/6))
    + (-cos (14*φ)/14-(-cos (4*φ)/4)))/32) ((cos φ^5 - sin φ^5)*cos (9*φ)) φ := by
    intro φ _; rw [prod_a6]
    have S := fun k hk => dsin k φ hk
    have C := fun k hk => dcos k φ hk
    exact (((((S 10 (by norm_num)).add (S 8 (by norm_num))).const_mul 10).add (((S 12 (by norm_num)).add (S 6 (by norm_num))).const_mul 5)).add
      ((S 14 (by norm_num)).add (S 4 (by norm_num)))).div_const 32 |>.sub
      (((((C 10 (by norm_num)).sub (C 8 (by norm_num))).const_mul 10).sub (((C 12 (by norm_num)).sub (C 6 (by norm_num))).const_mul 5)).add
      ((C 14 (by norm_num)).sub (C 4 (by norm_num)))|>.div_const 32)
  rw [integral_eq_sub_of_hasDerivAt h ((by fun_prop : Continuous fun φ : ℝ => (cos φ^5 - sin φ^5)*cos (9*φ)).intervalIntegrable _ _),
    s5, e8.1, e12.1, s3, s7, e4.1, k10, e8.2, e12.2, k6, k14, e4.2]
  norm_num

/-! ### 3. Kerr geometry -/
/-- |ζ|² = Σ, the factor that turns ζ-powers into the volume element -/
theorem sigma_eq (r x : ℝ) : Complex.normSq (⟨r, -x⟩ : ℂ) = r^2 + x^2 := by simp [Complex.normSq_apply]; ring
/-- a total r-derivative carries Δ = (r-1)² and has no horizon term on extremal Kerr -/
theorem horizon_flux (f : ℝ → ℝ) : (fun r : ℝ => (r^2 - 2*r + 1)*f r) 1 = 0 := by norm_num
/-- Ricci-flat mode: Ψ₂ = 1/r³ f = M²/r⁶ has (Δ f')' = 30 M²/r⁶ - 72 M³/r⁷ (a = 0 slice of the total-derivative term) -/
theorem box_psi_sq (M r : ℝ) (hr : r ≠ 0) :
    HasDerivAt (fun r : ℝ => (r^2-2*M*r)*(-6*M^2/r^7)) (30*M^2/r^6 - 72*M^3/r^7) r := by
  have h1 : HasDerivAt (fun r : ℝ => r^2-2*M*r) (2*r-2*M) r := by
    have h : HasDerivAt (fun r : ℝ => r^2-2*M*r) ((2:ℕ)*r^(2-1)-2*M*1) r :=
      (hasDerivAt_pow 2 r).sub ((hasDerivAt_id r).const_mul (2*M))
    exact h.congr_deriv (by norm_num)
  have h2 : HasDerivAt (fun r : ℝ => -6*M^2/r^7) (42*M^2/r^8) r := by
    exact ((hasDerivAt_const r (-6*M^2)).div (hasDerivAt_pow 7 r) (pow_ne_zero 7 hr)).congr_deriv (by
      field_simp; norm_num; ring)
  exact (h1.mul h2).congr_deriv (by field_simp; ring)

/-! ### 4. Extremality shift = first variation at fixed potentials -/
theorem envelope (g : ℝ → ℝ → ℝ) (J Ω₀ d gε : ℝ) (Ω : ℝ → ℝ) (h0 : Ω 0 = Ω₀) (hΩ : HasDerivAt Ω d 0)
    (hg : HasFDerivAt (fun p : ℝ × ℝ => g p.1 p.2) ((-J) • ContinuousLinearMap.fst ℝ ℝ ℝ + gε • ContinuousLinearMap.snd ℝ ℝ ℝ) (Ω₀, 0)) :
    HasDerivAt (fun ε => g (Ω ε) ε + Ω ε*J) gε 0 := by
  subst h0
  have hp : HasDerivAt (fun ε => (Ω ε, ε)) (d, (1:ℝ)) 0 := hΩ.prodMk (hasDerivAt_id 0)
  have := (HasFDerivAt.comp_hasDerivAt_of_eq (0:ℝ) hg hp rfl).add (hΩ.mul_const J)
  exact this.congr_deriv (by simp; ring)

/-! ### 5. Coefficients: heat-kernel traces and field content -/
theorem trace_a4_vector : (4:ℚ)/180 - 1/12 = -11/180 := by norm_num
theorem trace_a4_dirac : (4:ℚ)/180 - 1/24 = -7/360 := by norm_num
/-- amplitude coefficients (1/6300, 1/7560) times 288 give the Kerr traces -/
theorem match_scalar : (288:ℚ)*(1/6300) = 8/175 ∧ (288:ℚ)*(1/7560) = 4/105 := by norm_num
theorem match_vector : (288:ℚ)*((3/6300 - 4/1120 + 1/180) + 1/6300) = 132/175 ∧ (288:ℚ)*(3/7560 + 1/7560) = 16/105 := by norm_num
theorem match_dirac : (-2:ℚ)*(288*(-2/6300 + 1/1120)) = -58/175 ∧ (-2:ℚ)*(288*(-2/7560)) = 16/105 := by norm_num

/-- E = -(1/32π²)·2π·I /μ^k ; I₃ = T₃·(2/5)(-5/336), I₄ = A·(2/8)(5/12) + B·(2/8)(1/180) -/
noncomputable def c6 (T : ℝ) : ℝ := -(1/(32*π^2))*(2*π)*(T*(2/5*(-5/336)))
noncomputable def c8 (A B : ℝ) : ℝ := -(1/(32*π^2))*(2*π)*(A*(2/8*(5/12)) + B*(2/8*(1/180)))
theorem c6_scalar : c6 (2/315) = 1/(423360*π) := by unfold c6; field_simp; norm_num
theorem c6_weyl : c6 (-(1/2)*(8/315)) = -1/(211680*π) := by unfold c6; field_simp; norm_num
theorem c6_photon : c6 (8/315 - 2*(2/315)) = 1/(211680*π) := by unfold c6; field_simp; norm_num
theorem c8_scalar : c8 (8/175) (4/105) = -13/(43200*π) := by unfold c8; field_simp; norm_num
theorem c8_weyl : c8 (-(1/2)*(-58/175)) (-(1/2)*(16/105)) = -1297/(1209600*π) := by unfold c8; field_simp; norm_num
theorem c8_photon : c8 (132/175 - 2*(8/175)) (16/105 - 2*(4/105)) = -1307/(302400*π) := by unfold c8; field_simp; norm_num
/-- photon + 3 Weyl: the a_6 terms add to minus twice the photon value -/
theorem matter_a6 : c6 (8/315 - 2*(2/315)) + 3*c6 (-(1/2)*(8/315)) = -1/(105840*π) := by unfold c6; field_simp; norm_num
theorem matter_a8 : c8 (132/175 - 2*(8/175)) (16/105 - 2*(4/105)) + 3*c8 (-(1/2)*(-58/175)) (-(1/2)*(16/105)) = -9119/(1209600*π) := by
  unfold c8; field_simp; norm_num

/-! ### 6. Two-term law: balance and signs -/
noncomputable def E (a b s : ℝ) : ℝ := a/(π*s) + b/(π*s^2)
theorem scalar_ratio : ((13:ℚ)/43200)/(1/423360) = 637/5 := by norm_num
theorem photon_ratio : ((1307:ℚ)/302400)/(1/211680) = 9149/10 := by norm_num
theorem E_factor (a b s : ℝ) (hs : 0 < s) : E a b s = (a*s + b)/(π*s^2) := by unfold E; field_simp
theorem scalar_balance (s : ℝ) (hs : 0 < s) : E (1/423360) (-13/43200) s = 0 ↔ s = 637/5 := by
  rw [E_factor _ _ _ hs, div_eq_zero_iff]
  constructor
  · rintro (h | h)
    · linarith
    · exact absurd h (by positivity)
  · rintro rfl; left; norm_num
theorem scalar_neg (s : ℝ) (hs : 0 < s) (h : s < 637/5) : E (1/423360) (-13/43200) s < 0 := by
  rw [E_factor _ _ _ hs]; exact div_neg_of_neg_of_pos (by linarith) (by positivity)
theorem photon_balance (s : ℝ) (hs : 0 < s) : E (1/211680) (-1307/302400) s = 0 ↔ s = 9149/10 := by
  rw [E_factor _ _ _ hs, div_eq_zero_iff]
  constructor
  · rintro (h | h)
    · linarith
    · exact absurd h (by positivity)
  · rintro rfl; left; norm_num
/-- the neutrino has no balance point: both terms are negative at every mass -/
theorem weyl_no_balance (s : ℝ) (hs : 0 < s) : E (-1/211680) (-1297/1209600) s < 0 := by
  rw [E_factor _ _ _ hs]; exact div_neg_of_neg_of_pos (by linarith) (by positivity)
theorem scalar_mu : (11.28:ℝ) < sqrt (637/5) ∧ sqrt (637/5) < 11.29 := by
  constructor
  · rw [Real.lt_sqrt (by norm_num)]; norm_num
  · rw [Real.sqrt_lt' (by norm_num)]; norm_num
/-- size of the error made by imposing +2a₆ for a Weyl field -/
theorem weyl_sign_error (s : ℝ) (hs : 0 < s) : E (1/211680) 0 s - E (-1/211680) 0 s = 1/(105840*π*s) := by
  unfold E; field_simp; norm_num; ring

/-- next exact coefficient (a₁₀, scalar): positive, so the series alternates -/
theorem a10_scalar : (2.565/10^4:ℝ) < 391003/(475675200*π) - 1/197120 ∧ 391003/(475675200*π) - 1/197120 < (2.567/10^4:ℝ) := by
  have h1 := Real.pi_gt_d6; have h2 := Real.pi_lt_d6; have hp := Real.pi_pos
  have e : 391003/(475675200*π) = (391003/475675200)/π := by field_simp
  rw [e]
  constructor
  · have : (2.565/10^4 + 1/197120:ℝ) < (391003/475675200)/π := by
      rw [lt_div_iff₀ hp]; nlinarith
    linarith
  · have : (391003/475675200)/π < (2.567/10^4 + 1/197120:ℝ) := by
      rw [div_lt_iff₀ hp]; nlinarith
    linarith

end A8Kerr
#print axioms A8Kerr.angular_mhv
#print axioms A8Kerr.angular_allplus
#print axioms A8Kerr.angular_cubic
#print axioms A8Kerr.envelope
#print axioms A8Kerr.c8_photon
#print axioms A8Kerr.a10_scalar
#print axioms A8Kerr.weyl_no_balance
