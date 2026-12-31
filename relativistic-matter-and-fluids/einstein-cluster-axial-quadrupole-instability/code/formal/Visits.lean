import Mathlib

/-! R12 and selected visits in arbitrary pair measure. -/
namespace VisitsAux
noncomputable section
open Real MeasureTheory Set Filter
set_option maxHeartbeats 600000

variable {P : Type*} [MeasurableSpace P] {μ : Measure P}

/-- μ can be the product measure restricted to an ordered label strip.
The time charge X includes the factor 6/γ from the single-visit bound. -/
theorem finite_charge [SFinite μ] {τ : Measure ℝ} [SFinite τ]
    (X : P × ℝ → ℝ) (a : P → ℝ) (L cost : ℕ → P → ℝ)
    (I : Finset ℕ) (B : ℝ)
    (hx : Integrable X (μ.prod τ))
    (hL : ∀ i, Integrable (fun z => a z*(L i z)^3) μ)
    (hc : ∀ᵐ z ∂μ, ∀ i ∈ I, a z*(L i z)^3 ≤ cost i z)
    (hd : ∀ᵐ z ∂μ, ∑ i ∈ I, cost i z ≤ ∫ t, X (z,t) ∂τ)
    (hb : (∫ t, ∫ z, X (z,t) ∂μ ∂τ) ≤ B) :
    (∫ z, ∑ i ∈ I, a z*(L i z)^3 ∂μ) ≤ B := by
  rw [← integral_prod_symm X hx, integral_prod X hx] at hb
  refine le_trans (integral_mono_ae (integrable_finsetSum I (fun i _ => hL i))
    hx.integral_prod_left ?_) hb
  filter_upwards [hc, hd] with z h₁ h₂
  exact (Finset.sum_le_sum h₁).trans h₂

theorem countable_charge (F : ℕ → P → ℝ) (B : ℝ)
    (hi : ∀ i, Integrable (F i) μ) (hn : ∀ i, ∀ᵐ z ∂μ, 0 ≤ F i z)
    (hb : ∀ I : Finset ℕ, (∫ z, ∑ i ∈ I, F i z ∂μ) ≤ B) :
    (∫ z, ∑' i, F i z ∂μ) ≤ B := by
  have hh (I : Finset ℕ) : (∑ i ∈ I, ∫ z, F i z ∂μ) ≤ B := by
    rw [← integral_finsetSum I (fun i _ => hi i)]
    exact hb I
  have hnn : 0 ≤ fun i => ∫ z, F i z ∂μ := fun i => integral_nonneg_of_ae (hn i)
  have hsum := summable_of_sum_le hnn hh
  have he (i : ℕ) : (∫ z, ‖F i z‖ ∂μ) = ∫ z, F i z ∂μ := by
    apply integral_congr_ae
    filter_upwards [hn i] with z hz
    exact Real.norm_of_nonneg hz
  have hs := hasSum_integral_of_summable_integral_norm hi (by simp_rw [he]; exact hsum)
  rw [← hs.tsum_eq]
  exact hsum.tsum_le_of_sum_le hh

/-- An elementary substitute for two applications of Hölder. -/
theorem duration_split (a L p : ℝ) (ha : 0 < a) (hl : 0 ≤ L) (hp : 0 < p) :
    L ≤ (p^2)⁻¹*(a*L^3) + p*(√a)⁻¹ := by
  rcases le_total L (p*(√a)⁻¹) with h|h
  · exact h.trans (le_add_of_nonneg_left (by positivity))
  · apply le_add_of_le_of_nonneg _ (by positivity)
    rw [← div_eq_mul_inv, div_le_iff₀ (by positivity)] at h
    have hh : p^2 ≤ L^2*a := by
      simpa only [mul_pow, Real.sq_sqrt ha.le] using pow_le_pow_left₀ hp.le h 2
    rw [inv_mul_eq_div, le_div_iff₀ (by positivity)]
    linarith [mul_le_mul_of_nonneg_left hh hl]

theorem near_visits {N : ℕ} (a : P → ℝ) (L : Fin N → P → ℝ)
    (p B D : ℝ) (hp : 0 < p) (ha : ∀ᵐ z ∂μ, 0 < a z)
    (hl : ∀ᵐ z ∂μ, ∀ i, 0 ≤ L i z)
    (hi : Integrable (fun z => ∑ i, L i z) μ)
    (hc : Integrable (fun z => ∑ i, a z*(L i z)^3) μ)
    (hg : Integrable (fun z => (√(a z))⁻¹) μ)
    (hb : (∫ z, ∑ i, a z*(L i z)^3 ∂μ) ≤ B)
    (hd : (∫ z, (√(a z))⁻¹ ∂μ) ≤ D) :
    (∫ z, ∑ i, L i z ∂μ) ≤ (p^2)⁻¹*B + (N*p)*D := by
  have hh : (∫ z, ∑ i, L i z ∂μ) ≤
      ∫ z, (p^2)⁻¹*(∑ i, a z*(L i z)^3) + (N*p)*(√(a z))⁻¹ ∂μ := by
    apply integral_mono_ae hi ((hc.const_mul _).add (hg.const_mul _))
    filter_upwards [ha, hl] with z hz h
    apply (Finset.sum_le_sum (s := Finset.univ)
      (fun i _ => duration_split _ _ _ hz (h i) hp)).trans_eq
    simp only [Pi.add_apply, Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_const,
      Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    ring
  rw [integral_add (hc.const_mul _) (hg.const_mul _), integral_const_mul,
    integral_const_mul] at hh
  exact hh.trans (add_le_add (mul_le_mul_of_nonneg_left hb (by positivity))
    (mul_le_mul_of_nonneg_left hd (by positivity)))

/-- d is the separating label width, p = √(d ε), N d² = √ε. -/
theorem balance (near far strip E ζ C N d p : ℝ)
    (hE : 0 < E) (hd : 0 < d) (hp : p = √(d*E)) (hN : N*d^2 = √E)
    (hn : near ≤ (p^2)⁻¹*(C*E^2) + (N*p)*(C*√d))
    (hf : d*far ≤ C*E) (hs : strip ≤ C*ζ) :
    near + far + strip ≤ C*ζ + 3*C*(E/d) := by
  have h : p^2 = d*E := by rw [hp, Real.sq_sqrt (by positivity)]
  have he : N*p*√d*d = E := by
    rw [hp, Real.sqrt_mul hd.le]
    calc
      _ = N*d^2*√E := by
        linear_combination N*d*√E*(Real.sq_sqrt hd.le)
      _ = E := by rw [hN, Real.mul_self_sqrt hE.le]
  have hb : (N*p)*(C*√d) = C*(E/d) := by
    field_simp
    linear_combination C * he
  rw [hb, h, show (d*E)⁻¹*(C*E^2) = C*(E/d) by field_simp] at hn
  have hg : far ≤ C*(E/d) := by rw [← mul_div_assoc, le_div_iff₀ hd]; linarith
  linarith

theorem optimal_scale (E N : ℝ) (hE : 0 < E) (hN : 0 < N) :
    0 < √(√E)/√N ∧ N*(√(√E)/√N)^2 = √E ∧ E/(√(√E)/√N) = √N*(√E*√(√E)) := by
  refine ⟨by positivity, ?_, ?_⟩
  · rw [div_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt hN.le]
    field_simp
  · rw [div_div_eq_mul_div, div_eq_iff (by positivity : √(√E) ≠ 0)]
    rw [mul_assoc, mul_assoc, Real.mul_self_sqrt (by positivity), Real.mul_self_sqrt hE.le,
      mul_comm]

end
end VisitsAux
