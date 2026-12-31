import Mathlib
open MeasureTheory Filter Set Topology
open scoped FourierTransform SchwartzMap
namespace HalfLine
noncomputable section
set_option maxHeartbeats 1500000
def packet (f : ℝ → ℂ) (t r : ℝ) :=
  Complex.exp ((↑(-2*Real.pi*r*t) : ℂ)*Complex.I)*f r
def energy (f : ℝ → ℂ) := ∫ r, ‖f r‖^2

theorem packet_norm (f : ℝ → ℂ) (t r : ℝ) : ‖packet f t r‖ = ‖f r‖ := by
  unfold packet
  rw [norm_mul,Complex.norm_exp_ofReal_mul_I,one_mul]

theorem fixed_energy (f : ℝ → ℂ) (t : ℝ) : energy (packet f t) = energy f := by
  simp only [energy,packet_norm]

theorem packet_support (f : ℝ → ℂ) (t : ℝ) :
    Function.support (packet f t) = Function.support f := by
  ext r
  simp [Function.mem_support, packet, Complex.exp_ne_zero]

theorem shift (f : ℝ → ℂ) (t y : ℝ) : 𝓕 (packet f t) y = 𝓕 f (y+t) := by
  simp only [Real.fourier_real_eq_integral_exp_smul, smul_eq_mul, packet]
  apply integral_congr_ae
  filter_upwards with r
  rw [← mul_assoc, ← Complex.exp_add]
  push_cast
  ring_nf

variable (f : 𝓢(ℝ,ℂ)) (p j : ℕ)
def jet (y : ℝ) := ‖iteratedFDeriv ℝ j (⇑f) y‖
def major (y : ℝ) := ‖y‖^p*(jet f j y)^2
def observed (t y : ℝ) := (1+y-t)^p*(jet f j y)^2
def block (t : ℝ) := ∫ y in Ioi t, observed f p j t y

theorem jet_cont : Continuous (jet f j) := by
  exact ((f.smooth ⊤).continuous_iteratedFDeriv (by exact_mod_cast le_top : (j : WithTop ℕ∞) ≤ (↑(⊤ : ℕ∞) : WithTop ℕ∞))).norm

theorem major_integrable : Integrable (major f p j) := by
  have hh := f.integrable_pow_mul_iteratedFDeriv volume p j
  obtain ⟨C,_,hb⟩ := f.decay 0 j
  have H := hh.bdd_mul (jet_cont f j).aestronglyMeasurable (c := C)
    (Eventually.of_forall fun y => by simpa [jet] using hb y)
  convert H using 1
  ext y
  unfold major jet
  ring

theorem major_nonneg (y : ℝ) : 0 ≤ major f p j y := by unfold major; positivity

theorem observed_bounds {t y : ℝ} (ht : 1 ≤ t) (hy : t < y) :
    0 ≤ observed f p j t y ∧ observed f p j t y ≤ major f p j y := by
  have hb : 0 ≤ 1+y-t := by linarith
  unfold observed major
  constructor
  · positivity
  · exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hb
      (by rw [Real.norm_eq_abs,abs_of_pos (by linarith : 0 < y)]; linarith) p) (sq_nonneg _)

theorem obs_integrable {t : ℝ} (ht : 1 ≤ t) : IntegrableOn (observed f p j t) (Ioi t) := by
  have hc : Continuous (observed f p j t) := by
    unfold observed
    have := jet_cont f j
    fun_prop
  apply (major_integrable f p j).integrableOn.mono' hc.aestronglyMeasurable
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with y hy
  obtain ⟨hn,hb⟩ := observed_bounds f p j ht hy
  rwa [Real.norm_eq_abs,abs_of_nonneg hn]

theorem block_limit : Tendsto (block f p j) atTop (𝓝 0) := by
  have hu : Tendsto (fun t => ∫ y in Ioi t, major f p j y) atTop (𝓝 0) :=
    tendsto_integral_Ioi_zero tendsto_id
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hu
  · filter_upwards [eventually_ge_atTop (1:ℝ)] with t ht
    exact setIntegral_nonneg measurableSet_Ioi (fun y hy => (observed_bounds f p j ht hy).1)
  · filter_upwards [eventually_ge_atTop (1:ℝ)] with t ht
    exact setIntegral_mono_on (obs_integrable f p j ht) (major_integrable f p j).integrableOn
      measurableSet_Ioi (fun y hy => (observed_bounds f p j ht hy).2)

def visible (k : ℕ) (t : ℝ) := ∑ i ∈ Finset.range (k+1), block (𝓕 f) p i t

theorem visible_limit (k : ℕ) : Tendsto (visible f p k) atTop (𝓝 0) := by
  unfold visible
  simpa using (tendsto_finsetSum (f := fun i => block (𝓕 f) p i)
    (a := fun _ => (0:ℝ)) (Finset.range (k+1)) (fun i _ => block_limit (𝓕 f) p i))

theorem no_inverse (k : ℕ) (C : ℝ) (hf : 0 < energy f) :
    ¬ ∀ t : ℝ, 1 ≤ t → energy (packet f t) ≤ C*visible f p k t := by
  intro h
  have H := (visible_limit f p k).const_mul C
  have HE : energy f ≤ C*0 := by
    apply ge_of_tendsto H
    filter_upwards [eventually_ge_atTop (1:ℝ)] with t ht
    simpa [fixed_energy] using h t ht
  linarith

theorem beyond_four (M r : ℝ) (hm : 0 < M) (hr : 4*M < r) :
    0 < r^2-4*M*r := by
  have : 0 < r := by linarith
  nlinarith [mul_pos this (sub_pos.mpr hr)]

theorem schwarzschild_out (M r y : ℝ) (hm : 0 < M) (hr : 4*M < r)
    (hy : y ≤ r^2/(r^2-2*M*r)) : y-2 < 0 := by
  have hp := beyond_four M r hm hr
  have hd : 0 < r^2-2*M*r := by nlinarith [sq_nonneg r]
  apply sub_neg.mpr
  apply lt_of_le_of_lt hy
  rw [div_lt_iff₀ hd]
  linarith

theorem sharp_turn (M : ℝ) (h : 0 < M) :
    (4*M)^2/((4*M)^2-2*M*(4*M)) = 2 := by
  have hp : (4*M)^2-2*M*(4*M) ≠ 0 := by nlinarith [sq_pos_of_pos h]
  rw [div_eq_iff hp]
  ring

end
end HalfLine
