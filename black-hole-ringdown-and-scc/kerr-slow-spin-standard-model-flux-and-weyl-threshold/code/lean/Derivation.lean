import SMProfile
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.MeasureTheory.Integral.IntegralEqImproper

namespace SMProfile
open Real MeasureTheory Set Filter Topology

section Coordinates
variable (a y x p b g t k α d r u E j : ℝ)

theorem latitude_recover (ha : 0 < a) : a * (|x| / a) = |x| := by field_simp
theorem inner_shift (ha : 0 < a) (hp : 0 < p) :
    ((a^2 * (1/2 + x/p))^2 - (a^2 / 2)^2) * (p^2/a^4) = p*x+x^2 := by
  field_simp
  ring
theorem angular_offset (ha : 0 < a) :
    a * ((p^2/a^3) - (p^2/a^3 + k/a) * (1-a^2*x^2)) = p^2*x^2-k+a^2*k*x^2 := by
  field_simp
  ring
theorem tilt_scale (ha : 0 < a) :
    a^2 * (2*j*(p^2/a^3)*(a*x)) = 2*j*p^2*x := by field_simp
theorem mode_power (ha : 0 < a) :
    a^6 * (a^2 * (1/a^2)^2 * (1/a^3) * (1/a)) = 1 := by field_simp
theorem weight_scaling (ha : 0 < a) :
    a^3 * Real.sqrt ((a*x)^2+a^2)^3 = a^6 * Real.sqrt (1+x^2)^3 := by
  rw [show (a*x)^2+a^2=a^2*(1+x^2) by ring, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq ha.le]
  ring
theorem site_division (hy : 0 < y) (hp : p = y^3) (hb : b = p*x) :
    y^2*x = b/y := by rw [hb, hp]; field_simp
theorem site_negative (hy : 0 < y) (hp : p = y^3) (hb : b = p*x) :
    y^2*(-x) = -(b/y) := by rw [mul_neg, site_division y x p b hy hp hb]
theorem legacy_site_iff (hy : 0 < y) :
    b * Real.sqrt y = b/y ↔ b = 0 ∨ y = 1 := by
  constructor
  · intro h
    by_cases h0 : b = 0
    · exact Or.inl h0
    right
    have e : y * Real.sqrt y = 1 := by
      apply mul_left_cancel₀ h0
      rw [eq_div_iff hy.ne'] at h
      linear_combination h
    have c := congrArg (fun z : ℝ => z^2) e
    rw [mul_pow, Real.sq_sqrt hy.le] at c
    have mul : (y-1)*(y^2+y+1)=0 := by nlinarith
    have nz : 0 < y^2+y+1 := by positivity
    exact sub_eq_zero.mp ((mul_eq_zero.mp mul).resolve_right nz.ne')
  · rintro (rfl | rfl) <;> simp
theorem wrong_site_witness : (8 : ℝ)*Real.sqrt 4 ≠ 8/4 := by norm_num
theorem potential_rescaling :
    ((y^3)^2*x^2-α*y^2)^2+2*j*(y^3)^2*x =
      y^4*(( (y^2*x)^2-α)^2+2*j*(y^2*x)) := by ring
theorem energy_rescaling (hy : 0 < y) : y^4*E/(2*y^3) = y*E/2 := by field_simp
theorem volume_rescaling : 6*y^5*y^2*y^2/4 = 3*y^9/2 := by ring
theorem translated_rescaling (hg : 0 < g) (hd : g*d=b^2-k) :
    ((b+g*u)^2-k)^2/g^2 = (d+2*b*u+g*u^2)^2 := by
  rw [show (b+g*u)^2-k=g*(d+2*b*u+g*u^2) by linear_combination -hd]
  field_simp
theorem transformed_volume (hx : 0 < x) (hg : g^2=p) (hb : b=p*x) :
    x^3 * (p*g) * (g/x) = b^2 := by rw [hb, ← hg]; field_simp
theorem well_site (hg : 0 < g) (hr : 0 < r+b) (hd : g*d=b^2-r^2) :
    (r-b)*Real.sqrt r/g = -d*Real.sqrt r/(r+b) := by
  field_simp
  linear_combination Real.sqrt r * hd
theorem landau_sites (hb : 0 < b) : 2*b*(d/(2*b)) = d := by field_simp
theorem landau_weight : b^2 * (2*b) * 2 = 4*b^3 := by ring
theorem spin_four_det :
    ((y*E/2)^2+(y^3)^2/4-(α*y^2+y^6/4)) *
    ((y*E/2)^2+9*(y^3)^2/4-9*(α*y^2+y^6/4)) +12*(y*E/2)*y^3+9 =
    9+y^4*(E^4-40*α*E^2+96*E+144*α^2)/16 := by ring
theorem spin_four_lower (h : 0 ≤ E^4-40*α*E^2+96*E+144*α^2) :
    9 ≤ 9+y^4*(E^4-40*α*E^2+96*E+144*α^2)/16 := by
  have := mul_nonneg (show 0 ≤ y^4 by positivity) h
  linarith
end Coordinates

noncomputable def bose (t : ℝ) := t^2/(Real.exp (2*π*t)-1)
noncomputable def fermi (t : ℝ) := t^2/(Real.exp (2*π*t)+1)

theorem thermal_density (t : ℝ) (ht : 0 < t) :
    fermi t = bose t - (1/2)*bose (2*t) := by
  have h : 1 < Real.exp (2*π*t) := by rw [Real.one_lt_exp_iff]; positivity
  have e := fermi_from_bose (exp (2*π*t)) (by linarith) (by linarith)
  unfold fermi bose
  rw [show 2*π*(2*t) = 2*π*t+2*π*t by ring, Real.exp_add, ← sq]
  linear_combination t^2 * e

theorem bose_dilation : (∫ t in Ioi (0 : ℝ), bose (2*t)) =
    (1/2)*(∫ t in Ioi (0 : ℝ), bose t) := by
  simpa [smul_eq_mul] using integral_comp_mul_left_Ioi bose 0 (show (0 : ℝ) < 2 by norm_num)

theorem thermal_integral (h : IntegrableOn bose (Ioi 0))
    (h2 : IntegrableOn (fun t => bose (2*t)) (Ioi 0)) :
    (∫ t in Ioi (0 : ℝ), fermi t) = 3/4*(∫ t in Ioi (0 : ℝ), bose t) := by
  calc
    _ = ∫ t in Ioi (0 : ℝ), (bose t - (1/2)*bose (2*t)) :=
        setIntegral_congr_fun measurableSet_Ioi (fun t ht => thermal_density t ht)
    _ = _ := by
      rw [integral_sub h (h2.const_mul (1/2)), integral_const_mul, bose_dilation]
      ring

theorem reflected_ratio (B F : ℝ) (h : F = 3/4*B) :
    -F/(2*π^2) = 3/4*(-B/(2*π^2)) := by rw [h]; ring
theorem reflectionless_cost (z : ℝ) : 3/4*(-z/(8*π^5)) = -3*z/(32*π^5) := by ring

variable {c0 ch c1 c2 : ℝ}
theorem sharp_threshold (h : Limits c0 ch c1 c2) :
    575.672 < (c2+c1)/(-ch) ∧ (c2+c1)/(-ch) < 575.678 := by
  obtain ⟨_, ⟨a,b⟩, ⟨c,d⟩, ⟨e,f⟩⟩ := h
  have hp : 0 < -ch := by linarith
  rw [lt_div_iff₀ hp, div_lt_iff₀ hp]
  constructor <;> linarith
theorem limiting_negative (h : Limits c0 ch c1 c2) (N : ℝ) (hn : 576 ≤ N) :
    c2+c1+N*ch < 0 := by
  have hch := h.sh.2
  obtain ⟨_,_,⟨_,d⟩,⟨_,f⟩⟩ := h
  nlinarith
theorem limiting_positive (h : Limits c0 ch c1 c2) (N : ℝ) (hn : N ≤ 575) :
    0 < c2+c1+N*ch := by
  obtain ⟨_,⟨a,b⟩,⟨c,d⟩,⟨e,f⟩⟩ := h
  nlinarith
theorem finite_ratio_gt_five (F2 F1 Fh : ℝ → ℝ) (ed : DirectEvidence F2 F1 Fh)
    (et : TranslatedEvidence F2 F1 Fh) (x : ℝ) (hx : 0 ≤ x) (hh : Fh x < 0) :
    5 < (F2 x+F1 x)/(-Fh x) := by
  have h := sm_uniform F2 F1 Fh ed et 5 (by norm_num) (by norm_num [Mmax]) x hx
  unfold FSM at h
  rw [lt_div_iff₀ (by linarith : 0 < -Fh x)]
  linarith
theorem all_if_nonnegative (F2 F1 Fh : ℝ → ℝ) (ed : DirectEvidence F2 F1 Fh)
    (et : TranslatedEvidence F2 F1 Fh) (x N : ℝ) (hx : 0 ≤ x) (hn : 0 ≤ N) (hh : 0 ≤ Fh x) :
    0 < FSM F2 F1 Fh N x := by
  have h := sm_uniform F2 F1 Fh ed et 0 (by norm_num) (by norm_num [Mmax]) x hx
  unfold FSM at *
  linarith [mul_nonneg hn hh]
theorem ratio_limit (h : Limits c0 ch c1 c2) (F2 F1 Fh : ℝ → ℝ)
    (g : Tendsto (fun x => x^3*F2 x) atTop (𝓝 c2))
    (p : Tendsto (fun x => x^3*F1 x) atTop (𝓝 c1))
    (w : Tendsto (fun x => x^3*Fh x) atTop (𝓝 ch)) :
    Tendsto (fun x => (F2 x+F1 x)/(-Fh x)) atTop (𝓝 ((c2+c1)/(-ch))) := by
  have hn := h.sh.2
  apply ((g.add p).div w.neg (by linarith)).congr'
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with x hx
  dsimp
  rw [← mul_add, ← mul_neg, mul_div_mul_left _ _ (by positivity : x^3 ≠ 0)]
end SMProfile
#print axioms SMProfile.latitude_recover
#print axioms SMProfile.inner_shift
#print axioms SMProfile.angular_offset
#print axioms SMProfile.tilt_scale
#print axioms SMProfile.mode_power
#print axioms SMProfile.weight_scaling
#print axioms SMProfile.site_division
#print axioms SMProfile.site_negative
#print axioms SMProfile.legacy_site_iff
#print axioms SMProfile.wrong_site_witness
#print axioms SMProfile.potential_rescaling
#print axioms SMProfile.energy_rescaling
#print axioms SMProfile.volume_rescaling
#print axioms SMProfile.translated_rescaling
#print axioms SMProfile.transformed_volume
#print axioms SMProfile.well_site
#print axioms SMProfile.landau_sites
#print axioms SMProfile.landau_weight
#print axioms SMProfile.spin_four_det
#print axioms SMProfile.spin_four_lower
#print axioms SMProfile.thermal_density
#print axioms SMProfile.bose_dilation
#print axioms SMProfile.thermal_integral
#print axioms SMProfile.reflected_ratio
#print axioms SMProfile.reflectionless_cost
#print axioms SMProfile.sharp_threshold
#print axioms SMProfile.limiting_negative
#print axioms SMProfile.limiting_positive
#print axioms SMProfile.finite_ratio_gt_five
#print axioms SMProfile.all_if_nonnegative
#print axioms SMProfile.ratio_limit

namespace SMProfile
open Real MeasureTheory Set

theorem exp_floor (x : ℝ) (hx : 0 < x) :
    x*exp x ≤ exp (2*x)-1 := by
  rw [two_mul, Real.exp_add]
  have h := Real.add_one_le_exp x
  have g : 1 ≤ exp x := Real.one_le_exp_iff.mpr hx.le
  nlinarith [mul_le_mul_of_nonneg_right h (Real.exp_pos x).le]

theorem bose_estimate (t : ℝ) (ht : 0 < t) :
    ‖bose t‖ ≤ (1/π)*(t*exp (-π*t)) := by
  have h := exp_floor (π*t) (by positivity)
  rw [← mul_assoc] at h
  have hh : 0 < exp (2*π*t)-1 := lt_of_lt_of_le (by positivity) h
  unfold bose
  rw [Real.norm_eq_abs, abs_of_nonneg (by positivity : 0 ≤ t^2/(exp (2*π*t)-1)), neg_mul, Real.exp_neg]
  calc
    _ ≤ t^2 / (π*t*exp (π*t)) := by gcongr
    _ = _ := by field_simp

theorem bose_integrable : IntegrableOn bose (Ioi 0) := by
  have hi := integrableOn_rpow_mul_exp_neg_mul_rpow (s := 1) (p := 1) (b := π)
    (by norm_num) (by norm_num) Real.pi_pos
  simp only [Real.rpow_one] at hi
  refine Integrable.mono' (hi.const_mul (1/π)) ?_ ?_
  · unfold bose
    exact (by fun_prop : Measurable (fun t : ℝ => t^2 / (exp (2*π*t)-1))).aestronglyMeasurable
  · filter_upwards [ae_restrict_mem (μ := volume) measurableSet_Ioi] with t ht
    exact bose_estimate t ht

theorem exact_thermal_ratio :
    (∫ t in Ioi (0 : ℝ), fermi t) = 3/4*(∫ t in Ioi (0 : ℝ), bose t) := by
  apply thermal_integral bose_integrable
  rw [integrableOn_Ioi_comp_mul_left_iff bose 0 (show (0 : ℝ) < 2 by norm_num), mul_zero]
  exact bose_integrable

theorem refined_ratio {c0 ch c1 c2 : ℝ} (h : Limits c0 ch c1 c2) :
    575.6747143809607358519619 < (c2+c1)/(-ch) ∧ (c2+c1)/(-ch) < 575.6747143809607358519620 := by
  obtain ⟨_, ⟨a,b⟩, ⟨c,d⟩, ⟨e,f⟩⟩ := h
  have hp : 0 < -ch := by linarith
  rw [lt_div_iff₀ hp, div_lt_iff₀ hp]
  constructor <;> linarith

theorem exact_measure (a y d : ℝ) (ha : 0 < a) (hy : 0 < y) (hd : 0 < d) :
    a^6 * (6*y^5/a^4) * (y^2/a) / (4*π^2*d) =
    (3/(2*π^2))*y^9*(a/(d*y^2)) := by field_simp; norm_num

theorem lattice_step (a d y m t : ℝ) (hd : 0 < d) (hy : 0 < y) :
    (((t-a*m)/d-y^6/4)/y^2)-(((t-a*(m+1))/d-y^6/4)/y^2) = a/(d*y^2) := by
  field_simp
  ring

theorem angular_kerr (a d y t m s u : ℝ) (ha : 0 < a) (hy : 0 < y) (hd : 0 < d)
    (hm : a*m = y^6/a^2 + y^6/(1+d)^2 - d*t) :
    a/y^2*(m + s*(a/y^2*u) - y^6/a^3*(1-(a/y^2*u)^2)) =
    u^2-(t-y^6/4)/y^2+((1-d)*t+y^6/(1+d)^2-y^6/4)/y^2+s*(a/y^2)^2*u := by
  rw [show m = (y^6/a^2 + y^6/(1+d)^2 - d*t)/a by rw [eq_div_iff ha.ne',mul_comm]; exact hm]
  field_simp
  ring

end SMProfile
#print axioms SMProfile.exp_floor
#print axioms SMProfile.bose_estimate
#print axioms SMProfile.bose_integrable
#print axioms SMProfile.exact_thermal_ratio
#print axioms SMProfile.refined_ratio
#print axioms SMProfile.exact_measure
#print axioms SMProfile.lattice_step
#print axioms SMProfile.angular_kerr

namespace SMProfile
open Real

theorem translated_subchain (n : ℕ) {c : ℤ} {m : ℤ} {u : ℕ}
    (h : chain wT c m 0 u (translated.take n) = true)
    (hu : 0 < u) (F2 F1 Fh : ℝ → ℝ) (et : TranslatedEvidence F2 F1 Fh)
    (x : ℝ) (hx : 0 < x) (hb : 1 / Real.sqrt x ≤ (u : ℝ) / 1000)
    (hm : 0 ≤ m) : (c : ℝ) / 10^6 ≤ x^3 * FSM F2 F1 Fh m x := by
  have hn : translated.take n ≠ [] := by
    intro he
    rw [he] at h
    simp [chain] at h
    exact hu.ne h
  have he : (1 / Real.sqrt x)^2 * x = 1 := by
    rw [div_pow, one_pow, Real.sq_sqrt hx.le]; field_simp
  obtain ⟨r, hr, hl, hh, hv⟩ := tile wT c m u (1/Real.sqrt x) hb _ 0 (by simp) hn h
  have hmem : r ∈ translated := List.mem_of_mem_take hr
  obtain ⟨a,b,d⟩ := et r hmem x _ hx he hl hh
  have hv' := row_total wT c m r (by norm_num [wT]) hv _ _ _ (m : ℝ) (by exact_mod_cast hm) le_rfl a b d
  rw [show (wT r.1 : ℝ) / 10^6 = 1 by norm_num [wT], one_mul] at hv'
  unfold FSM
  linarith

theorem far_chain_36 : chain wT 12070 1 0 530 (translated.take 32) = true ∧
    chain wT 6720 3 0 530 (translated.take 32) = true := by decide
theorem far_chain_100 : chain wT 35600 1 0 100 (translated.take 10) = true ∧
    chain wT 31300 3 0 100 (translated.take 10) = true := by decide
theorem far_chain_10000 : chain wT 47000 1 0 10 (translated.take 1) = true ∧
    chain wT 42700 3 0 10 (translated.take 1) = true := by decide

theorem exact_threshold_sign {c0 ch c1 c2 : ℝ} (h : Limits c0 ch c1 c2) (n : ℝ) :
    0 < c2+c1+n*ch ↔ n < (c2+c1)/(-ch) := by
  have hh := h.sh.2
  rw [lt_div_iff₀ (by linarith : 0 < -ch)]
  constructor <;> intro H <;> linarith

theorem legacy_lower_insufficient :
    (0.195353728561515323 - 0.0008149204643907888 : ℝ) / 0.000337933432747455526
      < 575.672 := by norm_num

end SMProfile
#print axioms SMProfile.translated_subchain
#print axioms SMProfile.far_chain_36
#print axioms SMProfile.far_chain_100
#print axioms SMProfile.far_chain_10000
#print axioms SMProfile.exact_threshold_sign
#print axioms SMProfile.legacy_lower_insufficient

namespace SMProfile

theorem sharp_cover_rows :
    chain wD 10930 1 0 3600 direct = true ∧ chain wT 10930 1 0 530 translated = true ∧
    chain wD 5838 3 0 3600 direct = true ∧ chain wT 5838 3 0 530 translated = true ∧
    chain wD 746 5 0 3600 direct = true ∧ chain wT 746 5 0 530 translated = true := by decide

theorem five_weighted (F2 F1 Fh : ℝ → ℝ) (ed : DirectEvidence F2 F1 Fh)
    (et : TranslatedEvidence F2 F1 Fh) (N : ℝ) (h0 : 0 ≤ N) (hn : N ≤ 5)
    (x : ℝ) (hx : 0 ≤ x) : 0.000746 ≤ W 2 x * FSM F2 F1 Fh N x := by
  have hh := weighted 746 5 (by decide) sharp_cover_rows.2.2.2.2.1
    sharp_cover_rows.2.2.2.2.2 F2 F1 Fh ed et N h0 (by norm_num; exact hn) x hx
  norm_num at hh
  linarith

theorem sharp_graviton_rows :
    (∀ r ∈ direct, 16712 * 1000000 ≤ r.2.2.1 * wD r.1) ∧
    (∀ r ∈ translated, 16712 * 1000000 ≤ r.2.2.1 * wT r.1) := by decide

variable {c0 ch c1 c2 : ℝ}

theorem share_one (h : Limits c0 ch c1 c2) :
    0.0059*c2 < -(c1+ch) ∧ -(c1+ch) < 0.006*c2 := by
  obtain ⟨_, ⟨a,b⟩, ⟨c,d⟩, ⟨e,f⟩⟩ := h
  constructor <;> linarith

theorem matched_matter (h : Limits c0 ch c1 c2) {y z : ℝ} (hy : |y-c1| ≤ 3.641e-11)
    (hz : |z-ch| ≤ 3.641e-11) : y < 0 ∧ z < 0 := by
  obtain ⟨_, ⟨a,b⟩, ⟨c,d⟩, _⟩ := h
  rw [abs_le] at hy hz
  constructor <;> linarith [hy.2, hz.2]

theorem matched_threshold (h : Limits c0 ch c1 c2) {x y z : ℝ}
    (hx : |x-c2| ≤ 3.641e-11) (hy : |y-c1| ≤ 3.641e-11) (hz : |z-ch| ≤ 3.641e-11)
    (n : ℕ) : 0 < x+y+n*z ↔ n ≤ 575 := by
  obtain ⟨bad,good⟩ := flip_at_large_xi h z y x hz hy hx
  have neg := (matched_matter h hy hz).2
  constructor
  · intro hn
    by_contra hb
    have le : (576 : ℝ) ≤ n := by exact_mod_cast (not_le.mp hb)
    nlinarith
  · intro hn
    have le : (n : ℝ) ≤ 575 := by exact_mod_cast hn
    nlinarith

end SMProfile

#print axioms SMProfile.sharp_cover_rows
#print axioms SMProfile.five_weighted
#print axioms SMProfile.sharp_graviton_rows
#print axioms SMProfile.share_one
#print axioms SMProfile.matched_matter
#print axioms SMProfile.matched_threshold
