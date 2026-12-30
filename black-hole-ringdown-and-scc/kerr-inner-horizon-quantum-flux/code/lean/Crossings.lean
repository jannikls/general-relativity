module
public import EndpointData

@[expose] public section
open Real MeasureTheory Set Filter Topology
open Complex (normSq)
open scoped ComplexConjugate Matrix
noncomputable section
namespace FluxCore

/- The positive one-sided limit is used for both scales. The nested eventual
   conditions do not ask for estimates along arbitrary paths (ε,δ) → 0. -/
abbrev inward := 𝓝[>] (0 : ℝ)
def Diagonal (K : ℝ → ℝ) (A : ℝ → ℝ → ℝ) :=
  ∀ η : ℝ, 0 < η → ∀ᶠ δ in inward, ∀ᶠ ε in inward, dist (K ε) (A δ ε) < η

theorem inward_zero : Tendsto (fun ε : ℝ => ε) inward (𝓝 0) := by
  exact tendsto_id.mono_left nhdsWithin_le_nhds

theorem coincidence (K P : ℝ → ℝ) (A : ℝ → ℝ → ℝ) (T : ℝ)
    (packet : ∀ᶠ δ in inward, Tendsto (A δ) inward (𝓝 (P δ)))
    (approx : Tendsto P inward (𝓝 T))
    (diag : Diagonal K A) :
    Tendsto K inward (𝓝 T) := by
  rw [Metric.tendsto_nhds]
  intro η hη
  have third : 0 < η/3 := by positivity
  obtain ⟨δ, hδ, hK, hP⟩ :=
    (packet.and ((diag _ third).and (Metric.tendsto_nhds.mp approx _ third))).exists
  filter_upwards [hK, Metric.tendsto_nhds.mp hδ _ third] with ε hk ha
  linarith only [hk, ha, hP, dist_triangle (K ε) (A δ ε) T,
    dist_triangle (A δ ε) (P δ) T]

/- μ is the unit mass profile after the change of variables z = δ • x.
   The profile can be signed if its sign is absorbed into the integrand
   with the corresponding change in the limiting integral. -/
theorem profile_limit {X : Type*} [MeasurableSpace X] (μ : Measure X) [IsProbabilityMeasure μ]
    (H : ℝ → X → ℝ) (T : ℝ) (g : X → ℝ)
    (hm : ∀ᶠ δ in inward, AEStronglyMeasurable (H δ) μ)
    (hb : ∀ᶠ δ in inward, ∀ᵐ x ∂μ, ‖H δ x‖ ≤ g x)
    (hi : Integrable g μ)
    (hl : ∀ᵐ x ∂μ, Tendsto (fun δ => H δ x) inward (𝓝 T)) :
    Tendsto (fun δ => ∫ x, H δ x ∂μ) inward (𝓝 T) := by
  simpa using (tendsto_integral_filter_of_dominated_convergence
    (f := fun _ => T) g hm hb hi hl)

/- E is the real Fourier error integrand, B the magnitude of the localized
   transform including the inversion constant. -/
theorem frequency_split {X : Type*} [MeasurableSpace X] (μ : Measure X)
    (r E B : X → ℝ) (R δ : ℝ) (hd : 0 < δ)
    (hm : Measurable r) (he : Integrable E μ) (hb : Integrable B μ)
    (hen : ∀ᵐ x ∂μ, 0 ≤ B x ∧ ‖E x‖ ≤ min 2 (δ*r x) * B x) :
    ‖∫ x, E x ∂μ‖ ≤ δ*R * (∫ x in {x | r x ≤ R}, B x ∂μ) +
      2 * (∫ x in {x | r x ≤ R}ᶜ, B x ∂μ) := by
  let S := {x | r x ≤ R}
  have hs : MeasurableSet S := measurableSet_le hm measurable_const
  refine (norm_integral_le_integral_norm E).trans ?_
  rw [← integral_add_compl hs he.norm, ← integral_const_mul, ← integral_const_mul]
  apply add_le_add
  · apply integral_mono_ae he.norm.integrableOn.integrable (hb.const_mul (δ*R)).integrableOn.integrable
    filter_upwards [ae_restrict_mem hs, ae_restrict_of_ae hen] with x hx hx'
    exact hx'.2.trans (mul_le_mul_of_nonneg_right
      ((min_le_right _ _).trans (mul_le_mul_of_nonneg_left hx hd.le)) hx'.1)
  · apply integral_mono_ae he.norm.integrableOn.integrable (hb.const_mul 2).integrableOn.integrable
    filter_upwards [ae_restrict_of_ae hen] with x hx
    exact hx.2.trans (mul_le_mul_of_nonneg_right (min_le_left _ _) hx.1)

theorem tail_diagonal {X : Type*} [MeasurableSpace X] (μ : Measure X)
    (K : ℝ → ℝ) (A : ℝ → ℝ → ℝ)
    (r : X → ℝ) (E : ℝ → ℝ → X → ℝ) (B : ℝ → X → ℝ) (hm : Measurable r)
    (rep : ∀ᶠ δ in inward, ∀ᶠ ε in inward,
      K ε - A δ ε = (∫ x, E δ ε x ∂μ) ∧ Integrable (E δ ε) μ ∧ Integrable (B ε) μ ∧
      ∀ᵐ x ∂μ, 0 ≤ B ε x ∧ ‖E δ ε x‖ ≤ min 2 (δ*r x) * B ε x)
    (compact : ∀ R : ℝ, 0 < R → ∃ M : ℝ, ∀ᶠ ε in inward,
      (∫ x in {x | r x ≤ R}, B ε x ∂μ) ≤ M)
    (tails : ∀ η : ℝ, 0 < η → ∃ R : ℝ, 0 < R ∧ ∀ᶠ ε in inward,
      (∫ x in {x | r x ≤ R}ᶜ, B ε x ∂μ) < η) :
    Diagonal K A := by
  intro η hη
  obtain ⟨R, hR, hT⟩ := tails (η/4) (by positivity)
  obtain ⟨M, hM⟩ := compact R hR
  have small : Tendsto (fun δ : ℝ => δ*R*M) inward (𝓝 0) := by
    simpa using ((inward_zero.mul_const R).mul_const M)
  filter_upwards [rep, self_mem_nhdsWithin,
    small.eventually (eventually_lt_nhds (show 0 < η/2 by positivity))] with δ hrep hd hsmall
  change 0 < δ at hd
  filter_upwards [hrep, hM, hT] with ε hε hlow htail
  rw [dist_eq_norm, hε.1]
  refine (frequency_split μ r _ _ R δ hd hm hε.2.1 hε.2.2.1 hε.2.2.2).trans_lt ?_
  linarith only [mul_le_mul_of_nonneg_left hlow (mul_pos hd hR).le, hsmall, htail]

/- Product-rule trace and the stationary radial operator. The W derivatives,
   including the spherical Laplacian L, are inputs. -/
theorem trace_algebra (g D box defect : ℝ) (rule : 2*D = box - defect) :
    -g*D/2 = -g*(box - defect)/4 := by
  rw [← rule]
  ring

theorem scaled_box (d σ : ℝ) (S B W₁ W₂ L : ℝ → ℝ)
    (hs : Tendsto S inward (𝓝 σ)) (hσ : σ ≠ 0)
    (wave : ∀ᶠ ε in inward, S ε * B ε =
      ε*(ε-2*d)*W₂ ε + 2*(ε-d)*W₁ ε + L ε)
    (rad1 : Tendsto (fun ε => ε^2 * W₁ ε) inward (𝓝 0))
    (rad2 : Tendsto (fun ε => ε^3 * W₂ ε) inward (𝓝 0))
    (angular : Tendsto (fun ε => ε^2 * L ε) inward (𝓝 0)) :
    Tendsto (fun ε => ε^2 * B ε) inward (𝓝 0) := by
  have ht := ((((inward_zero.sub_const (2*d)).mul rad2).add
    (((inward_zero.sub_const d).const_mul 2).mul rad1)).add angular).div hs hσ
  simp only [mul_zero, add_zero, zero_div] at ht
  apply ht.congr'
  filter_upwards [wave, hs.eventually_ne hσ] with ε he hn
  dsimp
  rw [div_eq_iff hn]
  linear_combination -ε^2 * he

theorem trace_vanish (g D B F : ℝ → ℝ) (c f₀ : ℝ)
    (metric : Tendsto (fun ε => g ε / ε^2) inward (𝓝 c))
    (defect : Tendsto F inward (𝓝 f₀))
    (box : Tendsto (fun ε => ε^2 * B ε) inward (𝓝 0))
    (rule : ∀ᶠ ε in inward, 2 * D ε = B ε - F ε) :
    Tendsto (fun ε => -g ε * D ε / 2) inward (𝓝 0) := by
  have ht := (metric.neg.mul (box.sub ((inward_zero.pow 2).mul defect))).div_const 4
  norm_num at ht
  apply ht.congr'
  filter_upwards [rule, self_mem_nhdsWithin] with ε he hp
  change 0 < ε at hp
  rw [trace_algebra _ _ _ _ he]
  field_simp

/- A direct route from the cubic bound on tortoise and angular derivatives. -/
theorem log_power (n : ℕ) :
    Tendsto (fun ε : ℝ => ε * |log ε|^n) inward (𝓝 0) := by
  have ha := (isLittleO_abs_log_rpow_rpow_nhdsGT_zero (n : ℝ)
    (show (-1:ℝ) < 0 by norm_num)).tendsto_div_nhds_zero
  apply ha.congr'
  filter_upwards [self_mem_nhdsWithin] with ε he
  change 0 < ε at he
  rw [rpow_natCast, rpow_neg he.le, rpow_one, div_inv_eq_mul, mul_comm]

theorem cubic_decay (F : ℝ → ℝ) (C : ℝ)
    (bound : ∀ᶠ ε in inward, |F ε| ≤ C * (1 + |log ε|)^3) :
    Tendsto (fun ε => ε * F ε) inward (𝓝 0) := by
  have h := ((((inward_zero.add ((log_power 1).const_mul 3)).add
    ((log_power 2).const_mul 3)).add (log_power 3)).const_mul C)
  norm_num at h
  apply Metric.tendsto_nhds.mpr
  intro η hη
  filter_upwards [bound, Metric.tendsto_nhds.mp h _ hη, self_mem_nhdsWithin] with ε hb hl he
  change 0 < ε at he
  rw [Real.dist_eq, sub_zero, abs_mul, abs_of_pos he]
  rw [Real.dist_eq, sub_zero] at hl
  have hu := (abs_lt.mp hl).2
  rw [← sq_abs (log ε)] at hu
  linarith only [mul_le_mul_of_nonneg_left hb he.le, hu]

theorem tortoise_box (d σ r a C : ℝ) (S A B W₁ W₂ L : ℝ → ℝ)
    (hd : 0 < d) (hs : Tendsto S inward (𝓝 σ)) (hσ : σ ≠ 0)
    (ha : Tendsto A inward (𝓝 a))
    (wave : ∀ᶠ ε in inward, S ε * B ε =
      2*(r+ε)*W₁ ε + (A ε)^2/(ε*(ε-2*d))*W₂ ε + L ε)
    (growth : ∀ᶠ ε in inward, |W₁ ε| + |W₂ ε| + |L ε| ≤ C * (1 + |log ε|)^3) :
    Tendsto (fun ε => ε^2 * B ε) inward (𝓝 0) := by
  have h₁ := cubic_decay W₁ C (by
    filter_upwards [growth] with ε h using by linarith [abs_nonneg (L ε), abs_nonneg (W₂ ε)])
  have h₂ := cubic_decay W₂ C (by
    filter_upwards [growth] with ε h using by linarith [abs_nonneg (L ε), abs_nonneg (W₁ ε)])
  have h₃ := cubic_decay L C (by
    filter_upwards [growth] with ε h using by linarith [abs_nonneg (W₁ ε), abs_nonneg (W₂ ε)])
  have hd0 : (0 : ℝ)-2*d ≠ 0 := by linarith
  have ht := (((((inward_zero.const_add r).const_mul 2).mul (inward_zero.mul h₁)).add
    (((ha.pow 2).div (inward_zero.sub_const (2*d)) hd0).mul h₂)).add
      (inward_zero.mul h₃)).div hs hσ
  norm_num at ht
  apply ht.congr'
  filter_upwards [wave, hs.eventually_ne hσ, self_mem_nhdsWithin,
    (inward_zero.sub_const (2*d)).eventually_ne hd0] with ε hw hn he hg
  change 0 < ε at he
  change ε-2*d ≠ 0 at hg
  rw [Pi.div_apply, div_eq_iff hn, mul_assoc (ε^2), mul_comm (B ε), hw]
  field_simp

theorem bounded_trace (g D B F : ℝ → ℝ) (c M : ℝ)
    (metric : Tendsto (fun ε => g ε / ε^2) inward (𝓝 c))
    (defect : ∀ᶠ ε in inward, |F ε| ≤ M)
    (box : Tendsto (fun ε => ε^2 * B ε) inward (𝓝 0))
    (rule : ∀ᶠ ε in inward, 2 * D ε = B ε - F ε) :
    Tendsto (fun ε => -g ε * D ε / 2) inward (𝓝 0) := by
  have hf : Tendsto (fun ε => ε^2 * F ε) inward (𝓝 0) := by
    have hm := (inward_zero.pow 2).mul_const M
    norm_num at hm
    apply Metric.tendsto_nhds.mpr
    intro η hη
    filter_upwards [defect, Metric.tendsto_nhds.mp hm _ hη] with ε hb he
    rw [Real.dist_eq, sub_zero, abs_mul, abs_of_nonneg (sq_nonneg _)]
    rw [Real.dist_eq, sub_zero] at he
    exact (mul_le_mul_of_nonneg_left hb (sq_nonneg ε)).trans_lt (abs_lt.mp he).2
  have ht := (metric.neg.mul (box.sub hf)).div_const 4
  norm_num at ht
  apply ht.congr'
  filter_upwards [rule, self_mem_nhdsWithin] with ε he hp
  change 0 < ε at hp
  rw [trace_algebra _ _ _ _ he]
  field_simp

theorem physical_component (K P g D B F C : ℝ → ℝ) (A : ℝ → ℝ → ℝ) (T c M : ℝ)
    (packet : ∀ᶠ δ in inward, Tendsto (A δ) inward (𝓝 (P δ)))
    (approx : Tendsto P inward (𝓝 T)) (diag : Diagonal K A)
    (metric : Tendsto (fun ε => g ε / ε^2) inward (𝓝 c))
    (defect : ∀ᶠ ε in inward, |F ε| ≤ M)
    (box : Tendsto (fun ε => ε^2 * B ε) inward (𝓝 0))
    (rule : ∀ᶠ ε in inward, 2 * D ε = B ε - F ε)
    (smooth : Tendsto C inward (𝓝 0)) :
    Tendsto (fun ε => K ε + (-g ε * D ε / 2) + C ε) inward (𝓝 T) := by
  simpa only [add_zero] using ((coincidence K P A T packet approx diag).add
    (bounded_trace g D B F c M metric defect box rule)).add smooth

/- A smooth rational spike has zero limit against every nonatomic
   probability profile at any fixed positive width, but value one at zero. -/
def spike (ε z : ℝ) := ε^2 / (ε^2 + z^2)
def spikeAverage (μ : Measure ℝ) (δ ε : ℝ) := ∫ x, spike ε (δ*x) ∂μ

theorem spike_packet (μ : Measure ℝ) [IsProbabilityMeasure μ] [NullSingletonClass μ]
    (δ : ℝ) (hδ : 0 < δ) :
    Tendsto (spikeAverage μ δ) inward (𝓝 0) := by
  have hm : ∀ᶠ ε in inward, AEStronglyMeasurable (fun x => spike ε (δ*x)) μ := by
    filter_upwards [self_mem_nhdsWithin] with ε hε
    change 0 < ε at hε
    apply Continuous.aestronglyMeasurable
    unfold spike
    fun_prop (disch := intro x; positivity)
  have hb : ∀ᶠ ε in inward, ∀ᵐ x ∂μ, ‖spike ε (δ*x)‖ ≤ 1 := by
    filter_upwards [self_mem_nhdsWithin] with ε hε
    change 0 < ε at hε
    refine ae_of_all _ fun x => ?_
    unfold spike
    rw [Real.norm_eq_abs, abs_of_nonneg (by positivity), div_le_iff₀ (by positivity)]
    linarith [sq_nonneg (δ*x)]
  apply profile_limit μ (fun ε x => spike ε (δ*x)) 0 (fun _ => 1) hm hb (integrable_const _)
  filter_upwards [μ.ae_ne 0] with x hx
  have hn : (0 : ℝ)^2 + (δ*x)^2 ≠ 0 := by positivity
  simpa [spike, Pi.div_def] using (inward_zero.pow 2).div
    ((inward_zero.pow 2).add_const ((δ*x)^2)) hn

theorem packet_alone_fails (μ : Measure ℝ) [IsProbabilityMeasure μ] [NullSingletonClass μ] :
    ¬ Diagonal (fun ε => spike ε 0) (spikeAverage μ) := by
  intro hd
  have h := coincidence _ (fun _ => 0) _ 0
    (by filter_upwards [self_mem_nhdsWithin] with δ hδ using spike_packet μ δ hδ)
    tendsto_const_nhds hd
  have ho : Tendsto (fun ε => spike ε 0) inward (𝓝 1) := by
    apply tendsto_const_nhds.congr'
    filter_upwards [self_mem_nhdsWithin] with ε hε
    change 0 < ε at hε
    simp [spike, hε.ne']
  exact zero_ne_one (tendsto_nhds_unique h ho)

/- Set f ↦ -f in the full loss theorem. This counts max(f,0)
   pointwise before frequency integration and both sums. -/
def flipMode (f : Modes) : Modes := fun l m t w => -f l m t w

theorem flip_dom (f : Modes) (g : Envelope) (h : Dom f g) : Dom (flipMode f) g := by
  refine ⟨?_, ?_, h.integ, ?_, h.finite⟩
  · intro l m hm t ht
    exact (h.meas l m hm t ht).neg
  · intro l m hm t ht
    simpa [flipMode] using h.major l m hm t ht
  · intro l m hm
    filter_upwards [h.cont l m hm] with w hw using hw.neg

theorem full_gain (s : Spin) (f : Modes) (g : Envelope) (h : Dom f g)
    (t : ℝ) (ht : t ∈ band) :
    total f t ≤ partialFlux f t 6 + panels s f t + charged s (flipMode f) t := by
  have hi := full_charged s (flipMode f) g (flip_dom f g h) t ht
  have htotal : total (flipMode f) t = -total f t := by
    simp only [total, shell, flipMode, integral_neg, Finset.sum_neg_distrib, tsum_neg]
  have hlow : partialFlux (flipMode f) t 6 = -partialFlux f t 6 := by
    simp only [partialFlux, shell, flipMode, integral_neg, Finset.sum_neg_distrib]
  have hpan : panels s (flipMode f) t = -panels s f t := by
    simp only [panels, block, flipMode, integral_neg, Finset.sum_neg_distrib]
  linarith only [hi, htotal, hlow, hpan]

theorem corrected_interval (s : Spin) (f : Modes) (g : Envelope) (h : Dom f g)
    (t : ℝ) (ht : t ∈ band) (L U lo hi negative positive : ℝ)
    (first : partialFlux f t 6 ∈ Icc L U) (direct : panels s f t ∈ Icc lo hi)
    (loss : charged s f t ≤ negative) (gain : charged s (flipMode f) t ≤ positive) :
    total f t ∈ Icc (L+lo-negative) (U+hi+positive) := by
  constructor
  · linarith only [first.1, direct.1, loss, full_charged s f g h t ht]
  · linarith only [first.2, direct.2, gain, full_gain s f g h t ht]

/- Normalize the left basis by upper continuation of the outgoing column
   and its conjugate. D = exp(x-y) is the determinant of each connection
   matrix. The adjugate below is for the lower connection matrix. -/
def pathMatrix (D : ℝ) (u : ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  ((D⁻¹ : ℝ) : ℂ) • (!![1, 0; -conj u, (D : ℂ)] * !![1, u; 0, (D : ℂ)])

theorem path_half_trace (D : ℝ) (u : ℂ) :
    (pathMatrix D u).trace.re / 2 = (1 + D^2 - normSq u)/(2*D) := by
  simp [pathMatrix, Matrix.trace_fin_two, Complex.normSq_apply]
  by_cases h : D = 0
  · simp [h]
  field_simp
  ring

theorem path_current (x y j Jₗ T : ℝ) (u : ℂ)
    (traceEq : T = (pathMatrix (exp (x-y)) u).trace.re / 2)
    (currentEq : Jₗ = (exp (x-y)^2 - normSq u)*(j/exp (x-y))) :
    Jₗ = j*(2*T-exp (y-x)) := by
  rw [currentEq, traceEq, path_half_trace, show y-x = -(x-y) by ring, exp_neg]
  have hn := exp_ne_zero (x-y)
  field_simp
  ring

theorem exact_reduction (c d p q j Jₗ T : ℝ)
    (lower : Jₗ = j*(2*T-exp (d*p-c*q))) :
    (W d p*W c q)/(2*q^2)*(exp (-(c*q))*exp (-(d*p))*j - Jₗ) =
      (j/q^2)*W c q*W d p*(exp (-(c*q))*cosh (d*p) - T) := by
  rw [lower, sub_eq_add_neg (d*p), exp_add, cosh_eq]
  ring

theorem exact_factor (c d p q Jₗ r v T : ℝ) (X Y : ℂ)
    (hc : 0 < c) (hd : 0 < d) (hp : p ≠ 0) (hq : q ≠ 0)
    (gap : v - normSq (X + exp (-(c*q)) • Y) = p*q*(1-exp (-(c*q))^2*r))
    (current : p*exp (-(c*q))*Jₗ =
      exp (-(d*p))*v - exp (d*p)*normSq (X + exp (-(c*q)) • Y))
    (lower : Jₗ = q*(1-r)*(2*T-exp (d*p-c*q))) :
    Iv d p q (exp (-(c*q))) X Y =
      (q*(1-r)/q^2)*W c q*W d p*(exp (-(c*q))*cosh (d*p) - T) := by
  rw [lower_cancel _ _ _ _ _ _ _ _ _ hc hd hp hq gap current]
  exact exact_reduction _ _ _ _ _ _ _ lower

theorem trace_absolute (t : ℂ) (L : ℝ)
    (estimate : ∀ z : ℂ, z^2 - t*z + 1 = 0 → ‖z‖ ≤ exp L) :
    |t.re / 2| ≤ cosh L := by
  refine abs_le.mpr ⟨?_, trace_spectral t L estimate⟩
  have hn : (-t).re / 2 ≤ cosh L := by
    apply trace_spectral
    intro z hz
    rw [← norm_neg]
    apply estimate
    linear_combination hz
  rw [Complex.neg_re] at hn
  linarith

def weightJ (c d p q j : ℝ) := (j/q^2)*W c q*W d p

theorem weight_pos (c d p q j : ℝ) (hc : 0 < c) (hd : 0 < d) (hq : q ≠ 0)
    (hj : 0 < j) : 0 < weightJ c d p q j := by
  unfold weightJ
  exact mul_pos (mul_pos (div_pos hj (sq_pos_of_ne_zero hq)) (W_pos c q hc)) (W_pos d p hd)

theorem signed_enclosure (c d p q j T L I : ℝ)
    (hc : 0 < c) (hd : 0 < d) (hj : 0 ≤ j)
    (identity : I = (j/q^2)*W c q*W d p*(exp (-(c*q))*cosh (d*p) - T))
    (spectral : |T| ≤ cosh L) :
    I ∈ Icc (weightJ c d p q j * (exp (-(c*q))*cosh (d*p) - cosh L))
      (weightJ c d p q j * (exp (-(c*q))*cosh (d*p) + cosh L)) := by
  have hm : 0 ≤ weightJ c d p q j :=
    mul_nonneg (mul_nonneg (div_nonneg hj (sq_nonneg _)) (W_pos c q hc).le) (W_pos d p hd).le
  rw [identity]
  obtain ⟨hmn, hmx⟩ := abs_le.mp spectral
  exact ⟨mul_le_mul_of_nonneg_left (by linarith) hm, mul_le_mul_of_nonneg_left (by linarith) hm⟩

theorem positive_enclosure (c d p q j T L I : ℝ)
    (hc : 0 < c) (hd : 0 < d) (hj : 0 ≤ j)
    (identity : I = (j/q^2)*W c q*W d p*(exp (-(c*q))*cosh (d*p) - T))
    (spectral : |T| ≤ cosh L) :
    max I 0 ≤ weightJ c d p q j * (exp (-(c*q))*cosh (d*p) + cosh L) := by
  refine max_le (signed_enclosure _ _ _ _ _ _ _ _ hc hd hj identity spectral).2 ?_
  have h1 := W_pos c q hc
  have h2 := W_pos d p hd
  have h3 := cosh_pos L
  have h4 := cosh_pos (d*p)
  unfold weightJ
  positivity

/- The cap for the relevant complement uses every degree and both signs
   of m. The direct-row estimates are signed integrals. -/
theorem panel_neg (s : Spin) (f : Modes) (t : ℝ) (rows : ℕ → ℤ → ℤ)
    (bound : PanelInput s (flipMode f) t rows) :
    panels s f t ≤ -(integerTotal s rows : ℝ)/10^23 := by
  have he := panel_reduce _ _ _ _ bound
  have hn : panels s (flipMode f) t = -panels s f t := by
    simp only [panels, block, flipMode, integral_neg, Finset.sum_neg_distrib]
  linarith only [he, hn]

theorem interval90 (f : Modes) (g : Envelope) (h : Dom f g) (loss gain : ℝ)
    (first : partialFlux f (π/4) 6 ∈ initial90)
    (directL : PanelInput .a90 f (π/4) rowLower90)
    (directU : PanelInput .a90 (flipMode f) (π/4) rowNegUpper90)
    (hl : charged .a90 f (π/4) ≤ loss)
    (hu : charged .a90 (flipMode f) (π/4) ≤ gain) :
    total f (π/4) ∈ Icc (-95416243/10^13 + 98308710659689444/10^23 - loss)
      (-95076610/10^13 + 98317976046202785/10^23 + gain) := by
  have hL := panel_reduce _ _ _ _ directL
  have hU := panel_neg _ _ _ _ directU
  rw [sumLower90] at hL
  rw [sumNegUpper90] at hU
  norm_num at hL hU
  have ht : π/4 ∈ band := (sample_band .a95).1
  apply corrected_interval .a90 f g h _ ht _ _ _ _ loss gain first _ hl hu
  constructor <;> linarith only [hL, hU]

theorem interval95 (f : Modes) (g : Envelope) (h : Dom f g) (loss gain : ℝ)
    (first : partialFlux f (π/6) 6 ∈ initial95)
    (directL : PanelInput .a95 f (π/6) rowLower95)
    (directU : PanelInput .a95 (flipMode f) (π/6) rowNegUpper95)
    (hl : charged .a95 f (π/6) ≤ loss)
    (hu : charged .a95 (flipMode f) (π/6) ≤ gain) :
    total f (π/6) ∈ Icc (-6219028/10^13 + 384622152231033/10^23 - loss)
      (-6073705/10^13 + 404007161827495/10^23 + gain) := by
  have hL := panel_reduce _ _ _ _ directL
  have hU := panel_neg _ _ _ _ directU
  rw [sumLower95] at hL
  rw [sumNegUpper95] at hU
  norm_num at hL hU
  have ht : π/6 ∈ band := (sample_band .a99).1
  apply corrected_interval .a95 f g h _ ht _ _ _ _ loss gain first _ hl hu
  constructor <;> linarith only [hL, hU]

theorem adjacent90 (f : Modes) (g : Envelope)
    (h : Inputs .a90 f g (rowsE .a90) (rowsT .a90))
    (first : partialFlux f (π/4) 6 ∈ initial90)
    (direct : PanelInput .a90 (flipMode f) (π/4) rowNegUpper90)
    (cap : charged .a90 (flipMode f) (π/4) ≤ 8520/10^9) :
    total f (π/4) ≤ -448123953797215/10^23 ∧ 0 < total f (π/3) ∧
      ∃ t ∈ Ioo (π/4) (π/3), total f t = 0 := by
  have hu := panel_neg _ _ _ _ direct
  rw [sumNegUpper90] at hu
  norm_num at hu
  have ub : total f (π/4) ≤ -448123953797215/10^23 := by
    have hu0 : partialFlux f (π/4) 6 ≤ -95076610/10^13 := first.2
    linarith only [hu, hu0, cap, full_gain .a90 f g h.dom (π/4) (sample_band .a95).1]
  have right : 0 < total f (π/3) :=
    (all_degrees _ _ _ _ _ h (data_budget .a90).1 (data_budget .a90).2).2.2.1
  exact ⟨ub, right, angular_crossing f g h.dom _ _ (by positivity) (by linarith [pi_pos])
    (by linarith [pi_pos]) (ub.trans_lt (by norm_num)) right⟩

theorem adjacent95 (f : Modes) (g : Envelope)
    (h : Inputs .a95 f g (rowsE .a95) (rowsT .a95))
    (first : partialFlux f (π/6) 6 ∈ initial95)
    (direct : PanelInput .a95 (flipMode f) (π/6) rowNegUpper95)
    (cap : charged .a95 (flipMode f) (π/6) ≤ 603/10^9) :
    total f (π/6) ≤ -33042838172505/10^23 ∧ 0 < total f (π/4) ∧
      ∃ t ∈ Ioo (π/6) (π/4), total f t = 0 := by
  have hu := panel_neg _ _ _ _ direct
  rw [sumNegUpper95] at hu
  norm_num at hu
  have ub : total f (π/6) ≤ -33042838172505/10^23 := by
    have hu0 : partialFlux f (π/6) 6 ≤ -6073705/10^13 := first.2
    linarith only [hu, hu0, cap, full_gain .a95 f g h.dom (π/6) (sample_band .a99).1]
  have right : 0 < total f (π/4) :=
    (all_degrees _ _ _ _ _ h (data_budget .a95).1 (data_budget .a95).2).2.2.1
  exact ⟨ub, right, angular_crossing f g h.dom _ _ (by positivity) (by linarith [pi_pos])
    (by linarith [pi_pos]) (ub.trans_lt (by norm_num)) right⟩

theorem adjacent99 (f : Modes) (g : Envelope)
    (h : Inputs .a99 f g (rowsE .a99) (rowsT .a99))
    (L P N : ℝ)
    (first : L ≤ partialFlux f (π/12) 6)
    (direct : P ≤ panels .a99 f (π/12))
    (cap : charged .a99 f (π/12) ≤ N)
    (enough : 0 < L + P - N) :
    total f 0 < 0 ∧ 0 < total f (π/12) ∧ ∃ t ∈ Ioo 0 (π/12), total f t = 0 := by
  have ht : π/12 ∈ band := ⟨by positivity, by linarith [pi_pos]⟩
  have left := h.pole.trans_lt (margin .a99).1
  have right : 0 < total f (π/12) := by
    linarith only [first, direct, cap, enough, full_charged .a99 f g h.dom _ ht]
  exact ⟨left, right, angular_crossing f g h.dom _ _ le_rfl ht.1 ht.2 left right⟩

/- One physical route needs a coincidence theorem at every angle in
   the interval. This route does not ask for uniformity in angle. -/
theorem transfer_root (a b : ℝ) (f : Modes) (V : ℝ → ℝ → ℝ)
    (stationary : ∃ t ∈ Ioo a b, total f t = 0)
    (limit : ∀ t ∈ Icc a b, Tendsto (V t) inward (𝓝 (total f t))) :
    ∃ t ∈ Ioo a b, Tendsto (V t) inward (𝓝 0) := by
  obtain ⟨t, ht, he⟩ := stationary
  exact ⟨t, ht, he ▸ limit t (Ioo_subset_Icc_self ht)⟩

/- A common absolute bound on the same complement implies each signed cap. -/
def absMode (f : Modes) : Modes := fun l m t w => |f l m t w|

def omittedAbs (s : Spin) (f : Modes) (t : ℝ) :=
  block (absMode f) t (fun l m => (chosen s l m)ᶜ) 6 count +
    infiniteEnd (absMode f) t (10^17)

theorem abs_dom (f : Modes) (g : Envelope) (h : Dom f g) : Dom (absMode f) g := by
  refine ⟨?_, ?_, h.integ, ?_, h.finite⟩
  · intro l m hm t ht
    unfold absMode
    simpa [Real.norm_eq_abs] using (h.meas l m hm t ht).norm
  · intro l m hm t ht
    simpa [absMode, Real.norm_eq_abs] using h.major l m hm t ht
  · intro l m hm
    filter_upwards [h.cont l m hm] with w hw using hw.abs

theorem loss_le_absolute (s : Spin) (f : Modes) (g : Envelope) (h : Dom f g)
    (t : ℝ) (ht : t ∈ band) : charged s f t ≤ omittedAbs s f t := by
  have hh := loss_dom f g h
  have ha := abs_dom f g h
  have hu (l : ℕ) (m : ℤ) (w : ℝ) : lossMode f l m t w ≤ absMode f l m t w :=
    max_le (neg_le_abs _) (abs_nonneg _)
  have su (F : Modes) (dom : Dom F g) : Summable (fun j => shell F (j+10^17) t) :=
    (summable_nat_add_iff (f := fun l => shell F l t) (10^17)).mpr
      (show Summable (fun l => shell F l t) from
        dom.finite.of_norm_bounded (fun l => shell_le F g dom l t ht))
  refine add_le_add ?_ ?_
  · apply Finset.sum_le_sum
    intro j _
    apply Finset.sum_le_sum
    intro m hm
    exact integral_mono (mode_integrable _ _ hh _ _ hm _ ht).integrableOn.integrable
      (mode_integrable _ _ ha _ _ hm _ ht).integrableOn.integrable (hu _ _)
  · apply (su _ hh).tsum_le_tsum _ (su _ ha)
    intro j
    apply Finset.sum_le_sum
    intro m hm
    exact integral_mono (mode_integrable _ _ hh _ _ hm _ ht)
      (mode_integrable _ _ ha _ _ hm _ ht) (hu _ _)

theorem gain_le_absolute (s : Spin) (f : Modes) (g : Envelope) (h : Dom f g)
    (t : ℝ) (ht : t ∈ band) : charged s (flipMode f) t ≤ omittedAbs s f t := by
  have e : absMode (flipMode f) = absMode f := by
    funext l m y w
    simp [absMode, flipMode]
  have hi := loss_le_absolute s (flipMode f) g (flip_dom f g h) t ht
  rwa [omittedAbs, e] at hi

theorem absolute90 (f : Modes) (g : Envelope)
    (h : Inputs .a90 f g (rowsE .a90) (rowsT .a90))
    (first : partialFlux f (π/4) 6 ∈ initial90)
    (directL : PanelInput .a90 f (π/4) rowLower90)
    (directU : PanelInput .a90 (flipMode f) (π/4) rowNegUpper90)
    (cap : omittedAbs .a90 f (π/4) ≤ 630/10^9) :
    total f (π/4) ∈ Icc (-9189/10^9) (-7894/10^9) ∧ 0 < total f (π/3) ∧
      ∃ t ∈ Ioo (π/4) (π/3), total f t = 0 := by
  have ht : π/4 ∈ band := (sample_band .a95).1
  have hl := (loss_le_absolute .a90 f g h.dom _ ht).trans cap
  have hu := (gain_le_absolute .a90 f g h.dom _ ht).trans cap
  have bounds := interval90 f g h.dom _ _ first directL directU hl hu
  refine ⟨?_, (adjacent90 f g h first directU (hu.trans (by norm_num))).2⟩
  constructor <;> linarith only [bounds.1, bounds.2]

theorem absolute95 (f : Modes) (g : Envelope)
    (h : Inputs .a95 f g (rowsE .a95) (rowsT .a95))
    (first : partialFlux f (π/6) 6 ∈ initial95)
    (directL : PanelInput .a95 f (π/6) rowLower95)
    (directU : PanelInput .a95 (flipMode f) (π/6) rowNegUpper95)
    (cap : omittedAbs .a95 f (π/6) ≤ 18/10^9) :
    total f (π/6) ∈ Icc (-637/10^9) (-585/10^9) ∧ 0 < total f (π/4) ∧
      ∃ t ∈ Ioo (π/6) (π/4), total f t = 0 := by
  have ht : π/6 ∈ band := (sample_band .a99).1
  have hl := (loss_le_absolute .a95 f g h.dom _ ht).trans cap
  have hu := (gain_le_absolute .a95 f g h.dom _ ht).trans cap
  have bounds := interval95 f g h.dom _ _ first directL directU hl hu
  refine ⟨?_, (adjacent95 f g h first directU (hu.trans (by norm_num))).2⟩
  constructor <;> linarith only [bounds.1, bounds.2]

theorem path_det (D : ℝ) (u : ℂ) (hd : D ≠ 0) : (pathMatrix D u).det = 1 := by
  rw [pathMatrix, Matrix.det_smul, Matrix.det_mul]
  simp [Matrix.det_fin_two]
  have h : (D : ℂ) ≠ 0 := by exact_mod_cast hd
  field_simp

theorem absolute_factor (c d p q Jₗ r v L : ℝ) (X Y u : ℂ)
    (hc : 0 < c) (hd : 0 < d) (hp : p ≠ 0) (hq : q ≠ 0)
    (gap : v - normSq (X + exp (-(c*q)) • Y) = p*q*(1-exp (-(c*q))^2*r))
    (current : p*exp (-(c*q))*Jₗ =
      exp (-(d*p))*v - exp (d*p)*normSq (X + exp (-(c*q)) • Y))
    (outgoing : 0 ≤ q*(1-r))
    (lower : Jₗ = (exp (c*q-d*p)^2 - normSq u)*(q*(1-r)/exp (c*q-d*p)))
    (spectral : ∀ z : ℂ, z^2 - (pathMatrix (exp (c*q-d*p)) u).trace*z +
      (pathMatrix (exp (c*q-d*p)) u).det = 0 → ‖z‖ ≤ exp L) :
    |Iv d p q (exp (-(c*q))) X Y| ≤
      weightJ c d p q (q*(1-r)) * (exp (-(c*q))*cosh (d*p) + cosh L) := by
  let T := (pathMatrix (exp (c*q-d*p)) u).trace.re / 2
  rw [path_det _ _ (exp_ne_zero _)] at spectral
  have ht : |T| ≤ cosh L := trace_absolute _ _ spectral
  have hj := path_current (c*q) (d*p) _ Jₗ T u rfl lower
  have hf := exact_factor _ _ _ _ _ _ _ _ _ _ hc hd hp hq gap current hj
  have hr := signed_enclosure _ _ _ _ _ _ _ _ hc hd outgoing hf ht
  have hm := mul_nonneg (mul_nonneg (div_nonneg outgoing (sq_nonneg q))
    (W_pos c q hc).le) (W_pos d p hd).le
  have hn := mul_nonneg hm (mul_pos (exp_pos (-(c*q))) (cosh_pos (d*p))).le
  unfold weightJ at hr ⊢
  exact abs_le.mpr ⟨by linarith only [hn, hr.1], hr.2⟩

theorem low_to_full (f : Modes) (g : Envelope) (h : Dom f g)
    (t : ℝ) (ht : t ∈ band) (k : ℕ) :
    partialFlux f t k - infiniteEnd (lossMode f) t k ≤ total f t := by
  have eq := degree_split f g h _ ht k 0 (fun _ _ => ∅) (fun _ _ => MeasurableSet.empty)
  simp [block] at eq
  linarith only [eq, end_loss f g h t ht k]

/- H δ ε x is the kernel on the rescaled support, μ the fixed profile.
   A single eventual derivative estimate supplies the same constant at
   every δ. No uniformity of the radial convergence in δ is required. -/
theorem packet_error {X : Type*} [MeasurableSpace X] (μ : Measure X) [IsProbabilityMeasure μ]
    (H : X → ℝ) (K C δ : ℝ) (hi : Integrable H μ)
    (bound : ∀ᵐ x ∂μ, |K - H x| ≤ C * δ) :
    dist K (∫ x, H x ∂μ) ≤ C * δ := by
  have h := (norm_integral_le_integral_norm (μ := μ) (fun x => K - H x)).trans
    (integral_mono_ae ((integrable_const K).sub hi).norm (integrable_const (C * δ))
      (bound.mono fun _ hx => by simpa only [Real.norm_eq_abs] using hx))
  rw [integral_sub (integrable_const K) hi] at h
  simpa [dist_eq_norm] using h

theorem uniform_diagonal {X : Type*} [MeasurableSpace X] (μ : Measure X) [IsProbabilityMeasure μ]
    (H : ℝ → ℝ → X → ℝ) (K : ℝ → ℝ) (C : ℝ)
    (bound : ∀ᶠ δ in inward, ∀ᶠ ε in inward, Integrable (H δ ε) μ ∧
      ∀ᵐ x ∂μ, |K ε - H δ ε x| ≤ C * δ) :
    Diagonal K (fun δ ε => ∫ x, H δ ε x ∂μ) := by
  intro η hη
  have h : Tendsto (fun δ : ℝ => C * δ) inward (𝓝 0) := by
    simpa using inward_zero.const_mul C
  filter_upwards [bound, h.eventually (eventually_lt_nhds hη)] with δ hb hs
  filter_upwards [hb] with ε he
  exact (packet_error μ _ _ _ _ he.1 he.2).trans_lt hs

theorem smooth_packets {X : Type*} [MeasurableSpace X] (μ : Measure X) [IsProbabilityMeasure μ]
    (H : ℝ → ℝ → X → ℝ) (H₀ : ℝ → X → ℝ) (K : ℝ → ℝ) (T C : ℝ) (g : X → ℝ)
    (hi : Integrable g μ)
    (regular : ∀ᶠ δ in inward, (∀ᶠ ε in inward, Integrable (H δ ε) μ ∧
      ∀ᵐ x ∂μ, ‖H δ ε x‖ ≤ g x ∧ |K ε - H δ ε x| ≤ C * δ) ∧
      (∀ᵐ x ∂μ, Tendsto (fun ε => H δ ε x) inward (𝓝 (H₀ δ x))) ∧
      AEStronglyMeasurable (H₀ δ) μ ∧ ∀ᵐ x ∂μ, ‖H₀ δ x‖ ≤ g x)
    (center : ∀ᵐ x ∂μ, Tendsto (fun δ => H₀ δ x) inward (𝓝 T)) :
    (∀ᶠ δ in inward, Tendsto (fun ε => ∫ x, H δ ε x ∂μ) inward (𝓝 (∫ x, H₀ δ x ∂μ))) ∧
    Tendsto (fun δ => ∫ x, H₀ δ x ∂μ) inward (𝓝 T) ∧ Tendsto K inward (𝓝 T) := by
  have packets : ∀ᶠ δ in inward, Tendsto (fun ε => ∫ x, H δ ε x ∂μ) inward
      (𝓝 (∫ x, H₀ δ x ∂μ)) := by
    filter_upwards [regular] with δ hd
    exact tendsto_integral_filter_of_dominated_convergence g
      (hd.1.mono fun _ he => he.1.aestronglyMeasurable)
      (hd.1.mono fun _ he => he.2.mono fun _ hx => hx.1) hi hd.2.1
  have approx := profile_limit μ H₀ T g (regular.mono fun _ hd => hd.2.2.1)
    (regular.mono fun _ hd => hd.2.2.2) hi center
  refine ⟨packets, approx, coincidence K _ _ T packets approx (uniform_diagonal μ H K C ?_)⟩
  filter_upwards [regular] with δ hd
  filter_upwards [hd.1] with ε he
  exact ⟨he.1, he.2.mono fun _ hx => hx.2⟩

theorem fifteen_bound (f : Modes)
    (rows : ∀ l < 6, ∀ m ∈ ms l, (fifteenLower l m : ℝ)/10^23 ≤
      ∫ w, f l m (π/12) w ∂freq) :
    14164842625621417/10^23 ≤ partialFlux f (π/12) 6 := by
  have he : (∑ l ∈ Finset.range 6, ∑ m ∈ ms l, (fifteenLower l m : ℝ)) =
      14164842625621417 := by exact_mod_cast sumFifteen
  rw [← he]
  simp only [Finset.sum_div]
  exact Finset.sum_le_sum fun l hl => Finset.sum_le_sum (rows l (Finset.mem_range.mp hl))

theorem fifteen99 (f : Modes) (g : Envelope)
    (h : Inputs .a99 f g (rowsE .a99) (rowsT .a99))
    (rows : ∀ l < 6, ∀ m ∈ ms l, (fifteenLower l m : ℝ)/10^23 ≤
      ∫ w, f l m (π/12) w ∂freq)
    (cap : infiniteEnd (lossMode f) (π/12) 6 ≤ 217/10^11) :
    total f 0 < 0 ∧ 13947/10^11 < total f (π/12) ∧
      ∃ t ∈ Ioo 0 (π/12), total f t = 0 := by
  have ht : π/12 ∈ band := ⟨by positivity, by linarith [pi_pos]⟩
  have left := h.pole.trans_lt (margin .a99).1
  have right : 13947/10^11 < total f (π/12) := by
    linarith only [fifteen_bound f rows, cap, low_to_full f g h.dom _ ht 6]
  exact ⟨left, right, angular_crossing f g h.dom _ _ le_rfl ht.1 ht.2 left
    (lt_trans (by norm_num) right)⟩

/- From the real transfer across the full forbidden interval to the
   transmission bound. Y is the lower bound on its (2,1) entry. -/
theorem transmission (j q ω n Y : ℝ) (hj : 0 < j) (hn : 0 < n)
    (den : 0 < Y^2 + 4*(ω/n)*(q/n))
    (turns : (n*Y*j)^2 ≤ (4*q^2-2*q*j)*(2*ω*j)) :
    n * j ≤ 8*(ω/n)*q^2 / (Y^2 + 4*(ω/n)*(q/n)) := by
  rw [le_div_iff₀ den]
  field_simp
  apply le_of_mul_le_mul_left _ hj
  linarith only [turns]

theorem rotating_det (a A Ω s b : ℝ) (hb : b ≠ 0) :
    1 - a*Ω*s^2 - ((a/A-Ω)*s/b)*(a*b*s) = 1 - a^2*s^2/A := by
  field_simp
  ring

end FluxCore
