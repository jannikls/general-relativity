import NullBarrier
noncomputable section
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_rayIncrement (hk : 0 ≤ k)
    (hu : ∀ t ≥ 1, HasDerivAt u (du t) t) (hd : ∀ t ≥ 1, |du t| ≤ k/t^2)
    (hx : 1 ≤ x) (hxy : x ≤ y) : |u y-u x| ≤ k/(2*x) := by
  have hp : ∀ t : ℝ, 1 ≤ t → 0 < t := by intros; linarith
  have h₁ : AntitoneOn (fun t => u t + k*t⁻¹) (Ici 1) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici _)
      (f' := fun t => du t + k*(-(t^2)⁻¹))
    · intro t ht
      exact ((hu t ht).fun_add ((hasDerivAt_inv (hp t ht).ne').const_mul k)).continuousAt.continuousWithinAt
    · intro t ht
      have ht' := interior_subset ht
      exact ((hu t ht').fun_add ((hasDerivAt_inv (hp t ht').ne').const_mul k)).hasDerivWithinAt
    · intro t ht
      have h := (abs_le.mp (hd t (interior_subset ht))).2
      rw [div_eq_mul_inv] at h
      linarith
  have h₂ : MonotoneOn (fun t => u t - k*t⁻¹) (Ici 1) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici _)
      (f' := fun t => du t - k*(-(t^2)⁻¹))
    · intro t ht
      exact ((hu t ht).fun_sub ((hasDerivAt_inv (hp t ht).ne').const_mul k)).continuousAt.continuousWithinAt
    · intro t ht
      have ht' := interior_subset ht
      exact ((hu t ht').fun_sub ((hasDerivAt_inv (hp t ht').ne').const_mul k)).hasDerivWithinAt
    · intro t ht
      have h := (abs_le.mp (hd t (interior_subset ht))).1
      rw [div_eq_mul_inv] at h
      linarith
  have hy := hx.trans hxy
  have hn := mul_nonneg hk (inv_nonneg.mpr (hp y hy).le)
  rw [div_eq_mul_inv, abs_le]
  constructor
  · linarith [h₂ hx hy hxy]
  · linarith [h₁ hx hy hxy]
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_radiationLimit (hk : 0 ≤ k)
    (hu : ∀ t ≥ 1, HasDerivAt u (du t) t) (hd : ∀ t ≥ 1, |du t| ≤ k/t^2) :
    ∃ A : ℝ, Tendsto u atTop (𝓝 A) ∧ ∀ t ≥ 1, |A+u t| ≤ k/t := by
  have hc : Cauchy (map u atTop) := by
    refine Metric.cauchy_iff.mpr ⟨inferInstance, ?_⟩
    intro ε hε
    have hl : Tendsto (fun t : ℝ => k/t) atTop (𝓝 0) := by
      simpa only [div_eq_mul_inv, mul_zero] using tendsto_inv_atTop_zero.const_mul k
    obtain ⟨r, hr, he⟩ := ((eventually_ge_atTop (1:ℝ)).and
      (hl.eventually (gt_mem_nhds (half_pos hε)))).exists
    refine ⟨u '' Ici r, mem_map'.mpr (mem_of_superset (Ici_mem_atTop r) (fun t ht => ⟨t, ht, rfl⟩)), ?_⟩
    rintro _ ⟨s, hs, rfl⟩ _ ⟨t, ht, rfl⟩
    rw [Real.dist_eq]
    have h₁ := rayIncrement hk hu hd hr (show r ≤ s from hs)
    have h₂ := rayIncrement hk hu hd hr (show r ≤ t from ht)
    exact lt_of_le_of_lt (abs_sub_le (u s) (u r) (u t))
      (by rw [abs_sub_comm (u r)]; linarith)
  obtain ⟨A,hA⟩ := CompleteSpace.complete hc
  change Tendsto u atTop (𝓝 A) at hA
  refine ⟨A,hA,fun t ht => ?_⟩
  apply le_of_tendsto (hA.sub_const (u t)).abs
  filter_upwards [eventually_ge_atTop t] with s hs
  exact rayIncrement hk hu hd ht hs
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_radiationLipschitz (hk : 0 ≤ k) (hx : 1 ≤ x)
    (hu : ∀ t ≥ 1, HasDerivAt u (du t) t) (hv : ∀ t ≥ 1, HasDerivAt v (dv t) t)
    (hd : ∀ t ≥ 1, |du t-dv t| ≤ k/t^2)
    (ha : Tendsto u atTop (𝓝 a)) (hb : Tendsto v atTop (𝓝 b)) :
    |a-b| ≤ |u x-v x| - k/x := by
  obtain ⟨A,hA,h⟩ := radiationLimit hk (fun t ht => (hu t ht).fun_sub (hv t ht)) hd
  rw [tendsto_nhds_unique (ha.sub hb) hA]
  have h₁ := abs_sub_abs_le_abs_sub A (u x-v x)
  linarith [h x hx]
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_improvement (A d e : ℝ) : flux A d e = (2*d^2+A*e)/3 := by
  unfold flux
  ring
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_subtractFlat (r A d e : ℝ) (hr : 0 < r) :
    flat r A d e - flux A d e / r^2 = (A*d/3+A^2/(6*r))/r^3 := by
  unfold flux flat
  field_simp
  ring
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_flatDecay {r A d e C : ℝ} (hr : 1 ≤ r) (hA : |A| ≤ C) (hd : |d| ≤ C) :
    |flat r A d e - flux A d e / r^2| ≤ C^2/(4*r^3) := by
  have hp : 0 < r := by linarith
  have hC := (abs_nonneg A).trans hA
  have h₁ : |A*d| ≤ C^2 := by rw [abs_mul, sq]; exact mul_le_mul hA hd (abs_nonneg d) hC
  have h₂ : A^2 ≤ C^2 := by rw [← sq_abs A]; exact pow_le_pow_left₀ (abs_nonneg _) hA 2
  have h₃ : A^2/(6*r) ≤ C^2/6 := by
    rw [div_le_div_iff₀ (by positivity) (by norm_num : (0:ℝ) < 6)]
    nlinarith [mul_le_mul_of_nonneg_left hr (sq_nonneg C)]
  rw [subtractFlat r A d e hp,abs_div,abs_of_pos (by positivity : 0 < r^3),
    show C^2/(2*r^3) = C^2/2/r^3 by ring]
  apply div_le_div_of_nonneg_right _ (by positivity)
  apply (abs_add_le _ _).trans
  rw [abs_of_nonneg (by positivity : 0 ≤ A^2/(6*r)), abs_div, neg_mul, abs_neg,
    abs_of_pos (by norm_num : (0:ℝ) < 3)]
  linarith
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_relabel (A d e j l : ℝ) :
    flux A (d*j) (e*j^2+d*l) - flux A d e * j^2 = 2*A*d*l/6 := by
  unfold flux
  ring
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_relabelObstruction {A d e j l : ℝ} (hA : A ≠ 0) (hd : d ≠ 0) (hl : l ≠ 0) :
    flux A (d*j) (e*j^2+d*l) = flux A d e * j^2 := by
  apply sub_ne_zero.mp
  rw [relabel]
  exact div_ne_zero (mul_ne_zero (neg_ne_zero.mpr
    (mul_ne_zero (mul_ne_zero (by norm_num) hA) hd)) hl) (by norm_num)
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_delayDerivative {M r : ℝ} (hr : 2*M < r) :
    HasDerivAt (fun x => x+2*M*log (x-2*M)) (r/(r+2*M)) r := by
  have hn := sub_ne_zero.mpr hr.ne'
  refine ((hasDerivAt_id' r).fun_add ((((hasDerivAt_id' r).sub_const (2*M)).log hn).const_mul (2*M))).congr_deriv ?_
  field_simp
  ring
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_inverseDelayJet {q : ℝ → ℝ} {M Q : ℝ} (hr : 0 < q Q)
    (h : HasDerivAt q (1-2*M/q Q) Q) :
    HasDerivAt (fun t => 1-2*M/q t) (M*(1-2*M/q Q)/(q Q)^2) Q := by
  refine (((hasDerivAt_const Q (2*M)).fun_div h hr.ne').const_sub 1).congr_deriv ?_
  ring
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_delayIntegral {T : ℝ} (hT : 1 ≤ T) :
    (∫ t in (1:ℝ)..T, (1+log t)/t^2) = 3-(2+log T)/T := by
  have hp : ∀ x ∈ uIcc (1:ℝ) T, 0 < x := by
    rw [uIcc_of_le hT]
    exact fun x hx => lt_of_lt_of_le zero_lt_one hx.1
  have hd : ∀ x ∈ uIcc (1:ℝ) T, HasDerivAt (fun t => -(2+log t)/t) ((1+log x)/x^2) x := by
    intro x hx
    have hn := (hp x hx).ne'
    refine (((((hasDerivAt_id' x).log hn).const_add 2).neg).fun_div (hasDerivAt_id' x) hn).congr_deriv ?_
    simp only [Pi.neg_apply]
    field_simp
    ring
  have hc : ContinuousOn (fun t => (1+log t)/t^2) (uIcc (1:ℝ) T) := by
    intro x hx
    have h := hp x hx
    exact (ContinuousAt.div (continuousAt_const.add (Real.continuousAt_log h.ne'))
      (continuousAt_id.pow 2) (pow_ne_zero _ h.ne')).continuousWithinAt
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd hc.intervalIntegrable, log_one]
  ring
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
theorem reject_delayUniform {T : ℝ} (hT : 1 ≤ T) :
    (∫ t in (1:ℝ)..T, (1+log t)/t^2) ≤ 1 := by
  rw [delayIntegral hT]
  exact sub_le_self _ (div_nonneg (add_nonneg (by norm_num) (Real.log_nonneg hT)) (by linarith))
end Seed
