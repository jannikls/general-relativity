import Mathlib

/-! Angular threshold tests, arbitrary spatial cuts and saturation. -/
namespace CutsAux
noncomputable section
open Real MeasureTheory Filter
set_option maxHeartbeats 600000

variable {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω}

/-- At fixed mass the lowest-angle fractional mask minimizes the first moment.
The mask need not be specified at the threshold. -/
theorem lower_moment (θ f g : Ω → ℝ) (t : ℝ)
    (hf : Integrable f μ) (hg : Integrable g μ)
    (hθf : Integrable (fun i => θ i * f i) μ)
    (hθg : Integrable (fun i => θ i * g i) μ)
    (hm : ∫ i, f i ∂μ = ∫ i, g i ∂μ)
    (hmask : ∀ᵐ i ∂μ, 0 ≤ g i ∧ g i ≤ 1)
    (hcut : ∀ᵐ i ∂μ, (θ i < t → f i = 1) ∧ (t < θ i → f i = 0)) :
    ∫ i, θ i * f i ∂μ ≤ ∫ i, θ i * g i ∂μ := by
  have hp : ∀ᵐ i ∂μ, θ i * f i - t * f i ≤ θ i * g i - t * g i := by
    filter_upwards [hmask, hcut] with i hi hc
    rcases lt_trichotomy (θ i) t with h|h|h
    · rw [hc.1 h]
      nlinarith [hi.2]
    · simp [h]
    · rw [hc.2 h]
      nlinarith [hi.1]
  have h := integral_mono_ae (hθf.sub (hf.const_mul t)) (hθg.sub (hg.const_mul t)) hp
  simp only [Pi.sub_apply, integral_sub hθf (hf.const_mul t), integral_sub hθg (hg.const_mul t),
    integral_const_mul, hm, sub_le_sub_iff_right] at h
  exact h

theorem upper_moment (θ f g : Ω → ℝ) (t : ℝ)
    (hf : Integrable f μ) (hg : Integrable g μ)
    (hθf : Integrable (fun i => θ i * f i) μ)
    (hθg : Integrable (fun i => θ i * g i) μ)
    (hm : ∫ i, f i ∂μ = ∫ i, g i ∂μ)
    (hmask : ∀ᵐ i ∂μ, 0 ≤ g i ∧ g i ≤ 1)
    (hcut : ∀ᵐ i ∂μ, (t < θ i → f i = 1) ∧ (θ i < t → f i = 0)) :
    ∫ i, θ i * g i ∂μ ≤ ∫ i, θ i * f i ∂μ := by
  have h := lower_moment (μ := μ) (fun i => -θ i) f g (-t) hf hg
    (by simp only [neg_mul]; exact hθf.neg) (by simp only [neg_mul]; exact hθg.neg)
    hm hmask (by simpa only [neg_lt_neg_iff])
  simpa only [neg_mul, integral_neg, neg_le_neg_iff] using h

/-- After multiplying by a b, both signed cut inequalities are affine in
the first angular moment x. The total first moment is q. -/
def slack (a b q D C x : ℝ) := C*(a*b+b*x+a*(q-x))-D*(a*(q-x)-b*x)

theorem interpolate_slack (a b q D C l x u : ℝ) (hl : l ≤ x) (hu : x ≤ u)
    (h₁ : 0 ≤ slack a b q D C l) (h₂ : 0 ≤ slack a b q D C u) :
    0 ≤ slack a b q D C x := by
  by_cases h : l = u
  · have he : x = l := by linarith
    rwa [he]
  have hp : 0 < u-l := sub_pos.mpr (lt_of_le_of_ne (hl.trans hu) h)
  apply nonneg_of_mul_nonneg_right _ hp
  have hsum := add_nonneg (mul_nonneg (sub_nonneg.mpr hu) h₁)
    (mul_nonneg (sub_nonneg.mpr hl) h₂)
  convert hsum using 1
  unfold slack
  ring

theorem cut_rearrangement (a b q D C l x u A B : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hl : l ≤ x) (hu : x ≤ u)
    (hx : x = a*A) (hq : q-x = b*B)
    (h₁ : |D*(a*(q-l)-b*l)| ≤ C*(a*b+b*l+a*(q-l)))
    (h₂ : |D*(a*(q-u)-b*u)| ≤ C*(a*b+b*u+a*(q-u))) :
    |D*(B-A)| ≤ C*(1+A+B) := by
  have hp := mul_pos ha hb
  have hs (d : ℝ) (hd : d = D ∨ d = -D) : d*(B-A) ≤ C*(1+A+B) := by
    have hh := interpolate_slack a b q d C l x u hl hu
      (by unfold slack; rcases hd with h|h <;> rw [h] <;> linarith [abs_le.mp h₁])
      (by unfold slack; rcases hd with h|h <;> rw [h] <;> linarith [abs_le.mp h₂])
    unfold slack at hh
    rw [hq, hx] at hh
    apply le_of_mul_le_mul_left _ hp
    linarith
  exact abs_le.mpr ⟨by linarith [hs (-D) (Or.inr rfl)], hs D (Or.inl rfl)⟩

theorem coercive_cut (a b A B M η κ δ : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hm : 0 < M)
    (hc : |η*(B-A)| ≤ (1-δ)*κ*M*(1+A+B)) :
    δ*κ*a*b*(1+A+B) ≤ κ*a*b*(1+A+B)-η*a*b*(B-A)/M := by
  have h := mul_le_mul_of_nonneg_left (abs_le.mp hc).2 (mul_nonneg ha hb)
  field_simp
  linarith

/-- On the oriented cross rectangle, h is the wrong-order probability
and W is the interaction weight. -/
theorem deficit_bound (W h : Ω → ℝ) (hw : ∀ᵐ i ∂μ, 1 ≤ W i) (hp : ∀ᵐ i ∂μ, 0 ≤ h i)
    (hi : Integrable h μ) (hj : Integrable (fun i => W i*h i) μ)
    (M S D gap total : ℝ) (hm : 0 < M) (hs : 0 < S)
    (he : D*gap = S*M*(total-2*∫ i, W i*h i ∂μ)) :
    2*S*M*(∫ i, h i ∂μ) ≤ S*M*total-D*gap := by
  have hle : (∫ i, h i ∂μ) ≤ ∫ i, W i*h i ∂μ := by
    apply integral_mono_ae hi hj
    filter_upwards [hw, hp] with i h₁ h₂
    exact le_mul_of_one_le_left h₂ h₁
  linarith [mul_le_mul_of_nonneg_left hle (mul_pos hs hm).le]

theorem saturation (h : Ω → ℝ) (hp : ∀ᵐ i ∂μ, 0 ≤ h i)
    (hi : Integrable h μ) (c : ℝ) (hc : 0 < c)
    (he : c*(∫ i, h i ∂μ) ≤ 0) : ∀ᵐ i ∂μ, h i = 0 := by
  have h₀ : 0 ≤ᵐ[μ] h := hp
  have hz : (∫ i, h i ∂μ) = 0 :=
    le_antisymm (nonpos_of_mul_nonpos_right he hc) (integral_nonneg_of_ae h₀)
  exact (integral_eq_zero_iff_of_nonneg_ae h₀ hi).mp hz

end
end CutsAux
