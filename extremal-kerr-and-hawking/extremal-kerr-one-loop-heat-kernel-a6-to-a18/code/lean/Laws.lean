import Mathlib

/-! Continuum identities, normalizations and implications of the numerical hypotheses.
No field equation or measured value is assumed as a theorem. -/
namespace KerrHeat
open Real MeasureTheory

-- Set x = t / q, r = 1 / q in the positive half-strip.
theorem strip_range (x r : ℝ) (hx : x ∈ Set.Icc (0:ℝ) 1) (hr : 1 ≤ r) :
    0 < 1 / r ∧ 1 / r ≤ 1 ∧ x / r ∈ Set.Icc (0:ℝ) (1 / r) := by
  have hp : 0 < r := by linarith
  exact ⟨by positivity, (div_le_one hp).mpr hr, div_nonneg hx.1 hp.le,
    div_le_div_of_nonneg_right hx.2 hp.le⟩

theorem strip_inverse (q t : ℝ) (h : 0 < q) (e : q ≤ 1) (b : t ∈ Set.Icc (0:ℝ) q) :
    1 ≤ 1/q ∧ t/q ∈ Set.Icc (0:ℝ) 1 ∧ (t/q)/(1/q) = t := by
  exact ⟨(one_le_div h).mpr e, ⟨div_nonneg b.1 h.le, (div_le_one h).mpr b.2⟩, by field_simp⟩

theorem jacobian (q t : ℝ) (h : 0 < q) :
    (-1 / q^2)*(1/q) - 0*(-t/q^2) = -1 / q^3 := by field_simp; ring

theorem strip_measure (q t : ℝ) (h : 0 < q) :
    ((1/q)^2+(t/q)^2) * (1/q^3) = (1+t^2)/q^5 := by field_simp

theorem radial_power (w : ℕ) (q : ℝ) (hq : 0 < q) :
    q^(w+5)/q^5 = q^w := by rw [pow_add]; field_simp

theorem radial_primitive (n : ℕ) (q : ℝ) :
    HasDerivAt (fun z : ℝ => z^(n+1) / ((n:ℝ)+1)) (q^n) q := by
  convert (hasDerivAt_pow (n+1) q).div_const ((n:ℝ)+1) using 1
  simp
  field_simp

theorem endpoint_flux (f : ℝ → ℝ) : (1-1:ℝ)^2 * f 1 = 0 := by simp

theorem axis_flux (x : ℝ) (f : ℝ → ℝ) (h : x = 1 ∨ x = -1) :
    (1-x^2)*f x = 0 := by rcases h with rfl | rfl <;> norm_num

theorem no_pole (r x : ℝ) (h : 1 ≤ r) : 1 ≤ r^2+x^2 := by nlinarith [sq_nonneg x]

theorem split_sigma (r y : ℝ) : (r+y)*(r-y) = r^2-y^2 := by ring

theorem continued_horizon (r y : ℝ) :
    (r-1)^2 - (1+y^2) = (r+y)*(r-y) - (r+y) - (r-y) := by ring

theorem frame_det (r y : ℝ) : 1*r^2 - 1*y^2 = (r-y)*(r+y) := by ring

theorem frame_radial (u v d : ℝ) (hd : d ≠ 0) :
    (u+d*v)*(u/d-v) = u^2/d-d*v^2 := by field_simp; ring

theorem frame_angular (u v y : ℝ) (hy : y ≠ 0) :
    (y*v+u)*(v-u/y) = y*v^2-u^2/y := by field_simp; ring

theorem eikonal_unique (x y v k : ℚ) (h : 1 < k)
    (a : (2*k-2)*x+v = 0) (b : (2*k-2)*y+v = 0) : x = y := by
  have hh : 2*k-2 ≠ 0 := by linarith
  apply mul_left_cancel₀ hh
  linarith

theorem transport_unique (n k x y w : ℚ) (h : 0 < n+k)
    (a : (n+k)*x = w) (b : (n+k)*y = w) : x = y :=
  mul_left_cancel₀ h.ne' (a.trans b.symm)

theorem weight_lower (n k l : ℕ) (h : 2 ≤ k) : 2*n+2 ≤ 2*n+k+2*l := by omega

theorem weight_upper (n k l : ℕ) (h : 2 ≤ k) (p : k+l ≤ n) :
    2*n+k+2*l ≤ 4*n-2 := by omega

-- Rational moments J(p,l) on [0,1].
noncomputable def j (p l : ℕ) (t : ℝ) := t^p / (1+t^2)^l

theorem moment_step (p l : ℕ) (t : ℝ) :
    j (p+2) (l+1) t = j p l t - j p (l+1) t := by
  unfold j
  rw [pow_add, pow_succ (1+t^2)]
  field_simp
  ring

theorem moment_cont (p l : ℕ) : Continuous (j p l) := by
  unfold j
  have num : Continuous (fun t : ℝ => t^p) := continuous_id.pow p
  have den : Continuous (fun t : ℝ => (1+t^2)^l) := (continuous_const.add (continuous_id.pow 2)).pow l
  exact num.div den (fun x => by change (1+x^2)^l ≠ 0; positivity)

theorem moment_integral (p l : ℕ) :
    (∫ t in (0:ℝ)..1, j (p+2) (l+1) t) =
     (∫ t in (0:ℝ)..1, j p l t) - (∫ t in (0:ℝ)..1, j p (l+1) t) := by
  simp_rw [moment_step p l]
  exact intervalIntegral.integral_sub ((moment_cont _ _).intervalIntegrable _ _)
    ((moment_cont _ _).intervalIntegrable _ _)

theorem moment_start : (∫ t in (0:ℝ)..1, j 0 1 t) = π/4 := by
  have h (x : ℝ) : HasDerivAt Real.arctan (j 0 1 x) x := by
    simpa [j, one_div, add_comm] using Real.hasDerivAt_arctan x
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => h x)
    ((moment_cont _ _).intervalIntegrable _ _)]
  simp

theorem moment_even_deriv (l : ℕ) (x : ℝ) :
    HasDerivAt (fun t : ℝ => t/(1+t^2)^l)
      ((2*(l:ℝ))*j 0 (l+1) x - (2*(l:ℝ)-1)*j 0 l x) x := by
  have h := (hasDerivAt_id' x).div (((hasDerivAt_pow 2 x).const_add 1).pow l) (by change (1+x^2)^l ≠ 0; positivity)
  convert h using 1
  unfold j
  cases l with
  | zero => norm_num
  | succ k =>
    simp only [Nat.cast_succ, Nat.add_sub_cancel, pow_succ (1+x^2), pow_zero]
    norm_num
    field_simp
    ring

theorem moment_odd_deriv (l : ℕ) (x : ℝ) :
    HasDerivAt (fun t : ℝ => (1+t^2)⁻¹ ^ l)
      (-2*(l:ℝ)*j 1 (l+1) x) x := by
  have h := (((hasDerivAt_pow 2 x).const_add 1).inv (by positivity)).pow l
  convert h using 1
  unfold j
  cases l with
  | zero => norm_num
  | succ k =>
    simp only [Nat.cast_succ, Nat.add_sub_cancel, pow_succ (1+x^2), pow_one]
    norm_num
    field_simp

-- Fixed-J differential at T=0 after cancelling the potential variation.
theorem envelope (dF dΩ J Ω dJ dM : ℝ)
    (h : dF = dM - J*dΩ - Ω*dJ) (fixed : dJ = 0) :
    dF+J*dΩ = dM := by rw [fixed] at h; linarith

theorem proper_time (s a : ℝ) (hs : 0 < s) (ha : 0 < a) :
    (∫ t in Set.Ioi (0:ℝ), t^(a-1) * exp (-(s*t))) = Real.Gamma a / s^a := by
  rw [Real.integral_rpow_mul_exp_neg_mul_Ioi ha hs]
  rw [one_div, Real.inv_rpow hs.le, div_eq_mul_inv, mul_comm]

def quad (A B : ℚ) := (1152*(A+B),1152*(A-B))
def dual (A B : ℚ) := (A+B, A-B)

theorem trace_s2 : (48:ℚ)/180 = 4/15 := by norm_num
theorem trace_v2 : (4:ℚ)/180-1/12 = -11/180 := by norm_num
theorem trace_d2 : (4:ℚ)/180-1/24 = -7/360 := by norm_num
theorem cubic_s : (96:ℚ)/15120 = 2/315 := by norm_num
theorem cubic_v : (96:ℚ)/3780 = 8/315 := by norm_num
theorem cubic_d : (-1/2:ℚ)*(96/3780) = -4/315 := by norm_num
theorem quartic_s : quad (11/302400) (1/302400) = (8/175,4/105) := by norm_num [quad]
theorem quartic_v : quad (119/302400) (79/302400) = (132/175,16/105) := by norm_num [quad]
theorem quartic_d : quad (-47/604800) (-127/604800) = (-58/175,16/105) := by norm_num [quad]

theorem box_s6 : (48:ℚ)/1120 = 3/70 := by norm_num
theorem box_v6 : (-19:ℚ)*48/2520 = -38/105 := by norm_num
theorem box_d6 : (-48:ℚ)/504 = -2/21 := by norm_num
theorem box_s8 : (96:ℚ)/75600 = 2/1575 ∧ (48:ℚ)/12600 = 2/525 := by norm_num
theorem box_v8 : (-96:ℚ)/75600 = -2/1575 ∧ (-29:ℚ)*48/50400 = -29/1050 := by norm_num
theorem box_d8 : (96:ℚ)/50400 = 1/525 ∧ (-13:ℚ)*48/100800 = -13/2100 := by norm_num

-- BKZ multiplet coefficients converted to the trace basis.
theorem amp_cubic_scalar : (32:ℚ)/5040 = 2/315 := by norm_num
theorem amp_cubic_weyl : (32:ℚ)*(-2/5040) = -4/315 := by norm_num
theorem amp_cubic_photon : (32:ℚ)*(3/5040-1/5040) = 4/315 := by norm_num
theorem amp_even_scalar : (288:ℚ)/6300 = 8/175 := by norm_num
theorem amp_even_weyl : (288:ℚ)*(-2/6300+1/1120) = 29/175 := by norm_num
theorem amp_even_photon : (288:ℚ)*(2/6300-4/1120+1/180) = 116/175 := by norm_num
theorem amp_odd_scalar : (288:ℚ)/7560 = 4/105 := by norm_num
theorem amp_odd_weyl : (288:ℚ)*(-2/7560) = -8/105 := by norm_num
theorem amp_odd_photon : (288:ℚ)*(2/7560) = 8/105 := by norm_num

def six (a : ℚ) := (-1/16)*a*(-1/168)
def eight (a b : ℚ) := (-1/16)*(a*(5/48)+b*(1/720))
theorem scalar_first : six (2/315) = 1/423360 := by norm_num [six]
theorem weyl_first : six ((-1/2)*(8/315)) = -1/211680 := by norm_num [six]
theorem photon_first : six (8/315-2*(2/315)) = 1/211680 := by norm_num [six]
theorem scalar_second : eight (8/175) (4/105) = -13/43200 := by norm_num [eight]
theorem weyl_second : eight (29/175) (-8/105) = -1297/1209600 := by norm_num [eight]
theorem photon_second : eight (116/175) (8/105) = -1307/302400 := by norm_num [eight]

theorem neutrino_correction : six ((-1/2)*(8/315)) = -2*six (2/315) := by norm_num [six]
theorem scalar_ratio : (-13/43200:ℚ)/(1/423360) = -637/5 := by norm_num
theorem weyl_ratio : (-1297/1209600:ℚ)/(-1/211680) = 9079/40 := by norm_num
theorem photon_ratio : (-1307/302400:ℚ)/(1/211680) = -9149/10 := by norm_num
theorem scalar_share : (8/175:ℚ)*(5/48) > (989/1000)*(16*13/43200) := by norm_num
theorem weyl_share : (29/175:ℚ)*(5/48) > (989/1000)*(16*1297/1209600) := by norm_num
theorem photon_share : (116/175:ℚ)*(5/48) > (989/1000)*(16*1307/302400) := by norm_num

noncomputable def approx (a b s : ℝ) := a/s + b/s^2
theorem two_term_zero (a b s : ℝ) (ha : a ≠ 0) (hs : 0 < s) :
    approx a b s = 0 ↔ s = -b/a := by
  unfold approx
  rw [eq_div_iff ha]
  field_simp
  constructor <;> intro h <;> linarith

theorem weyl_all_negative (s : ℝ) (hs : 0 < s) :
    approx (-1/211680) (-1297/1209600) s < 0 := by
  unfold approx
  field_simp
  linarith

theorem scalar_cross (s : ℝ) (hs : 0 < s) :
    approx (1/423360) (-13/43200) s = 0 ↔ s = 637/5 := by
  rw [two_term_zero _ _ _ (by norm_num) hs]; norm_num

theorem photon_cross (s : ℝ) (hs : 0 < s) :
    approx (1/211680) (-1307/302400) s = 0 ↔ s = 9149/10 := by
  rw [two_term_zero _ _ _ (by norm_num) hs]; norm_num

theorem scalar_bracket : (11.285:ℚ)^2 < 637/5 ∧ (637:ℚ)/5 < 11.295^2 := by norm_num
theorem photon_bracket : (30.245:ℚ)^2 < 9149/10 ∧ (9149:ℚ)/10 < 30.255^2 := by norm_num

theorem old_bias (s : ℝ) (hs : 0 < s) :
    approx (1/211680) 0 s - approx (-1/211680) 0 s = 1/(105840*s) := by
  unfold approx; field_simp; ring

theorem matter_six : (1/211680:ℚ)+3*(-1/211680) = -1/105840 := by norm_num
theorem matter_eight : (-1307/302400:ℚ)+3*(-1297/1209600) = -9119/1209600 := by norm_num

end KerrHeat
