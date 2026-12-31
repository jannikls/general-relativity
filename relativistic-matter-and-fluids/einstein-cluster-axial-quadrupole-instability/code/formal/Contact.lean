import Mathlib

/-! Relative energy with no order convention imposed on ties. -/
namespace ContactAux
noncomputable section
open Real MeasureTheory Filter Set Topology
set_option maxHeartbeats 600000

theorem ae_tie (f : ℝ → ℝ) :
    ∀ᵐ t : ℝ, ∀ d : ℝ, HasDerivAt f d t → f t = 0 → d = 0 := by
  let Z := {x | f x = 0}
  rw [ae_iff]
  apply measure_mono_null _ ((countable_ofPred_isolated_within (s := Z)).measure_zero volume)
  intro x hx
  simp only [mem_ofPred_eq, not_forall] at hx
  obtain ⟨d, hd, hx₀, hne⟩ := hx
  refine ⟨hx₀, eventually_false_iff_eq_bot.mp ?_⟩
  apply eventually_nhdsWithin_iff.mpr
  filter_upwards [eventually_nhdsWithin_iff.mp (hd.eventually_ne (c := 0) hne)] with y hy
  exact fun h => hy h.2 h.1

theorem abs_tie (f : ℝ → ℝ) (x : ℝ) (hf : HasDerivAt f 0 x) (hz : f x = 0) :
    HasDerivAt (fun t => |f t|) 0 x := by
  apply hasDerivAt_iff_tendsto_slope.mpr
  apply (tendsto_zero_iff_abs_tendsto_zero _).mpr
  have ht := (tendsto_zero_iff_abs_tendsto_zero _).mp hf.tendsto_slope
  simpa only [Function.comp_def, slope_def_field, hz, sub_zero, abs_zero, abs_div, abs_abs] using ht

theorem ae_gap_abs (z w σ : ℝ → ℝ)
    (hs : ∀ᵐ t, (z t < w t → σ t = 1) ∧ (w t < z t → σ t = -1)) :
    ∀ᵐ t, ∀ p q : ℝ, HasDerivAt z p t → HasDerivAt w q t →
      HasDerivAt (fun x => |z x-w x|) (-σ t*(p-q)) t := by
  filter_upwards [ae_tie (fun t => z t-w t), hs] with t ht ht'
  intro p q hp hq
  have hd := hp.fun_sub hq
  rcases lt_trichotomy (z t) (w t) with h|h|h
  · rw [ht'.1 h]
    exact (hasDerivAt_abs_neg (sub_neg.mpr h)).comp t hd
  · have hz := sub_eq_zero.mpr h
    have hu := ht _ hd hz
    rw [hu, mul_zero]
    exact abs_tie _ _ (hd.congr_deriv hu) hz
  · rw [ht'.2 h, neg_neg]
    exact (hasDerivAt_abs_pos (sub_pos.mpr h)).comp t hd

variable {Ω : Type*} [MeasurableSpace Ω] {μ : Measure Ω} [IsFiniteMeasure μ]

/-- A is W σ and u is the centered velocity. -/
theorem pair_work (u : Ω → ℝ) (A : Ω × Ω → ℝ)
    (ha : ∀ᵐ z ∂μ.prod μ, A z.swap = -A z)
    (hi : Integrable (fun z : Ω × Ω => u z.1*A z) (μ.prod μ)) :
    ∫ i, u i * (∫ j, A (i,j) ∂μ) ∂μ =
      (∫ z, (u z.1-u z.2)*A z ∂μ.prod μ)/2 := by
  let f := fun z : Ω × Ω => u z.1 * A z
  have h : (fun z : Ω × Ω => (u z.1-u z.2)*A z) =ᵐ[μ.prod μ]
      (fun z => f z+f z.swap) := by
    filter_upwards [ha] with z hz
    simp [f, hz, sub_eq_add_neg, add_mul]
  have hf : Integrable f (μ.prod μ) := hi
  have hf' : Integrable (fun z : Ω × Ω => f z.swap) (μ.prod μ) := hi.swap
  rw [integral_congr_ae h, integral_add hf hf', integral_prod_swap f]
  have he : (∫ i, u i * (∫ j, A (i,j) ∂μ) ∂μ) = ∫ z, f z ∂μ.prod μ := by
    rw [integral_prod f hi]
    apply integral_congr_ae
    filter_upwards with i
    exact (integral_const_mul _ _).symm
  rw [he]
  ring

omit [IsFiniteMeasure μ] in
theorem centered_work (u θ : Ω → ℝ) (c η : ℝ)
    (hu : Integrable u μ) (hθ : Integrable θ μ) (hi : Integrable (fun i => u i*θ i) μ)
    (huz : ∫ i, u i ∂μ = 0) (hθz : ∫ i, θ i ∂μ = 0) (p : ℝ) :
    (∫ i, u i*(c+η*θ i) ∂μ) - η*(∫ i, θ i*(u i+p) ∂μ) = 0 := by
  have hf i : u i*(c+η*θ i) = c*u i + η*(u i*θ i) := by ring
  have hg i : θ i*(u i+p) = u i*θ i + p*θ i := by ring
  simp only [hf, hg, integral_add (hu.const_mul c) (hi.const_mul η),
    integral_add hi (hθ.const_mul p), integral_const_mul, huz, hθz]
  ring

/-- g is the pair distance derivative supplied by ae_gap_abs.
The residual contains only the metric drift b. -/
theorem pair_cancellation (u b : Ω → ℝ) (W σ g : Ω × Ω → ℝ)
    (ha : ∀ᵐ z ∂μ.prod μ, W z.swap*σ z.swap = -(W z*σ z))
    (hi : Integrable (fun z : Ω × Ω => u z.1*(W z*σ z)) (μ.prod μ))
    (hg : ∀ᵐ z ∂μ.prod μ, g z = -σ z*((u z.1+b z.1)-(u z.2+b z.2)))
    (hd : Integrable (fun z => W z*g z) (μ.prod μ))
    (he : Integrable (fun z => (b z.1-b z.2)*(W z*σ z)) (μ.prod μ)) :
    (∫ i, u i*(∫ j, W (i,j)*σ (i,j) ∂μ) ∂μ) + (∫ z, W z*g z ∂μ.prod μ)/2 =
      -(∫ z, (b z.1-b z.2)*(W z*σ z) ∂μ.prod μ)/2 := by
  rw [pair_work u (fun z => W z*σ z) ha hi]
  have heq : (∫ z, (u z.1-u z.2)*(W z*σ z) ∂μ.prod μ) =
      - (∫ z, W z*g z ∂μ.prod μ) - ∫ z, (b z.1-b z.2)*(W z*σ z) ∂μ.prod μ := by
    have hn : Integrable (fun z => -(W z*g z)) (μ.prod μ) := hd.neg
    rw [← integral_neg, ← integral_sub hn he]
    apply integral_congr_ae
    filter_upwards [hg] with z hz
    simp only [hz]
    ring
  rw [heq]
  ring

/-- Only the angular coefficient jumps. The one-sided coercivity estimate
at the old trace bounds amplification without a small-jump assumption. -/
theorem jump_forward (a b J E F C : ℝ) (hE : 0 ≤ E) (hJ : |J| ≤ C*E)
    (hj : F-E = -(b-a)*J) :
    F ≤ exp (C*|b-a|)*E := by
  have h : F-E ≤ |b-a| * (C*E) := by
    apply (le_abs_self _).trans
    rw [hj, abs_mul, abs_neg]
    exact mul_le_mul_of_nonneg_left hJ (abs_nonneg _)
  linarith [mul_le_mul_of_nonneg_right (add_one_le_exp (C*|b-a|)) hE]

theorem jump_both (a b J E F C : ℝ) (hE : 0 ≤ E) (hF : 0 ≤ F)
    (hJ : |J| ≤ C*E) (hK : |J| ≤ C*F) (hj : F-E = -(b-a)*J) :
    F ≤ exp (C*|b-a|)*E ∧ E ≤ exp (C*|b-a|)*F ∧ (E = 0 ↔ F = 0) := by
  have h := jump_forward a b J E F C hE hJ hj
  have g := jump_forward b a J F E C hF hK (by linarith)
  rw [abs_sub_comm a b] at g
  refine ⟨h, g, ?_⟩
  constructor
  · intro he
    rw [he, mul_zero] at h
    exact le_antisymm h hF
  · intro hf
    rw [hf, mul_zero] at g
    exact le_antisymm g hE

end
end ContactAux
