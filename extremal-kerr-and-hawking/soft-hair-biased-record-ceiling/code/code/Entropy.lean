import Certificate
import Mathlib.Tactic.LinearCombination
import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.MeasureTheory.Integral.Prod
open MeasureTheory Real Set Filter
open scoped Topology
namespace Hair
noncomputable section
set_option maxHeartbeats 800000

def occ (v : ℝ) := (√(1+4*v)-1)/2
def G (v : ℝ) := (1+occ v)*log (1+occ v) - occ v*log (occ v)
def response (v : ℝ) := 2*v / √(1+4*v) * (log (1+occ v) - log (occ v))
def K (R t u : ℝ) := (1+((π*√(1-t^2)/(2*R))*u)^2)⁻¹

theorem occ_pos {v : ℝ} (hv : 0 < v) : 0 < occ v := by
  unfold occ
  have he := Real.sq_sqrt (show 0 ≤ 1+4*v by positivity)
  have := Real.sqrt_nonneg (1+4*v)
  nlinarith

theorem resp_pos {v : ℝ} (hv : 0 < v) : 0 < response v := by
  have hp := occ_pos hv
  have hl := Real.log_lt_log hp (show occ v < 1+occ v by linarith)
  exact mul_pos (by positivity) (sub_pos.mpr hl)

theorem thermal_deriv (A x : ℝ) (ha : 0 < A) (hx : 0 < x) :
    HasDerivAt (fun u => -G (A/u^2)) (response (A/x^2)/x) x := by
  have hv : 0 < A/x^2 := by positivity
  have hp := occ_pos hv
  have hh : 0 < 1+4*(A/x^2) := by positivity
  have h := (hasDerivAt_const x A).div ((hasDerivAt_id' x).pow 2) (show x^2 ≠ 0 by positivity)
  have hd := ((((h.const_mul 4).const_add 1).sqrt hh.ne').sub_const 1).div_const 2
  have h1 := (Real.hasDerivAt_mul_log (show (1+occ (A/x^2)) ≠ 0 by positivity)).comp x (hd.const_add 1)
  have h2 := (Real.hasDerivAt_mul_log hp.ne').comp x hd
  convert! (h1.sub h2).neg using 1
  simp only [Pi.div_apply,Pi.pow_apply]
  unfold response
  have := Real.sqrt_pos.mpr hh
  push_cast
  field_simp
  ring

theorem thermal_tail (A : ℝ) :
    Tendsto (fun u : ℝ => -G (A/u^2)) atTop (𝓝 0) := by
  have hg : Continuous G := by
    have hc : Continuous occ := by unfold occ; fun_prop
    exact (Real.continuous_mul_log.comp (continuous_const.add hc)).sub (Real.continuous_mul_log.comp hc)
  have h := (hg.tendsto 0).comp ((tendsto_pow_atTop (by decide : 2 ≠ 0)).const_div_atTop A)
  simpa [Function.comp_def, G, occ] using h.neg

theorem thermal_recover (A x : ℝ) (ha : 0 < A) (hx : 0 < x) :
    (∫ u in Ioi x, response (A/u^2)/u) = G (A/x^2) := by
  have hd : ∀ u ∈ Ici x, HasDerivAt (fun y => -G (A/y^2)) (response (A/u^2)/u) u :=
    fun u hu => thermal_deriv A u ha (lt_of_lt_of_le hx hu)
  have hp : ∀ u ∈ Ioi x, 0 ≤ response (A/u^2)/u := by
    intro u hu
    have h := lt_trans hx hu
    exact (div_pos (resp_pos (by positivity)) h).le
  simpa only [zero_sub, neg_neg] using integral_Ioi_of_hasDerivAt_of_nonneg' hd hp (thermal_tail A)

theorem fraction_integral (v : ℝ) (hv : 0 < v) :
    (∫ t in (0:ℝ)..1, 4*v/(1+4*v-t^2)) = response v := by
  let d := √(1+4*v)
  have hd : d^2=1+4*v := Real.sq_sqrt (by positivity)
  have hd0 : 0 < d := Real.sqrt_pos.mpr (by positivity)
  have hd1 : 1 < d := by nlinarith
  let f := fun t => 2*v/d*(log (d+t)-log (d-t))
  have deriv : ∀ t ∈ uIcc (0:ℝ) 1, HasDerivAt f (4*v/(1+4*v-t^2)) t := by
    intro t ht
    rw [uIcc_of_le zero_le_one] at ht
    have e : 0 < d+t := by linarith [ht.1]
    have g : 0 < d-t := by linarith [ht.2]
    have j : 0 < 1+4*v-t^2 := by nlinarith [ht.1,ht.2]
    have h1 := ((hasDerivAt_id' t).const_add d).log e.ne'
    have h2 := ((hasDerivAt_id' t).const_sub d).log g.ne'
    convert (h1.sub h2).const_mul (2*v/d) using 1
    field_simp
    linear_combination (4*d) * hd
  have hi : ContinuousOn (fun t => 4*v/(1+4*v-t^2)) (uIcc 0 1) := by
    refine ContinuousOn.div (f := fun _ => 4*v) (g := fun t => 1+4*v-t^2) (by fun_prop) (by fun_prop) ?_
    intro t ht
    rw [uIcc_of_le zero_le_one] at ht
    nlinarith [ht.1,ht.2]
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt deriv hi.intervalIntegrable]
  have h1 : 1+occ v=(d+1)/2 := by unfold occ; unfold d; ring
  have h2 : occ v=(d-1)/2 := rfl
  unfold response
  rw [h1,h2,Real.log_div (by linarith : d+1 ≠ 0) (by norm_num),
    Real.log_div (by linarith : d-1 ≠ 0) (by norm_num)]
  change f 1 - f 0 = 2*v/d*_
  unfold f
  simp only [add_zero,sub_zero,sub_self,mul_zero]
  ring

theorem kernel_link (R u : ℝ) (hr : 0 < R) (hu : 0 < u) :
    (∫ t in Ioc (0:ℝ) 1, K R t u) = response ((R^2/π^2)/u^2) := by
  rw [← fraction_integral _ (by positivity),intervalIntegral.integral_of_le zero_le_one]
  apply setIntegral_congr_fun measurableSet_Ioc
  intro t ht
  have h : 0 ≤ 1-t^2 := by nlinarith [ht.1,ht.2]
  have e : 0 < 1+4*(R^2/π^2/u^2)-t^2 := by
    have : 0 < R^2/π^2/u^2 := by positivity
    linarith
  unfold K
  have := Real.pi_pos
  dsimp only
  rw [inv_eq_one_div, div_eq_div_iff (by positivity) e.ne']
  field_simp
  rw [Real.sq_sqrt h]
  ring

theorem positive_swap (f : ℝ → ℝ → ℝ) (s t : Set ℝ)
    (hs : MeasurableSet s) (ht : MeasurableSet t)
    (hm : Measurable (Function.uncurry f))
    (hp : ∀ x ∈ s, ∀ y ∈ t, 0 ≤ f x y)
    (hi : ∀ᵐ x ∂volume.restrict s, IntegrableOn (f x) t)
    (hne : (∫ x in s, ∫ y in t, f x y) ≠ 0) :
    (∫ x in s, ∫ y in t, f x y) = ∫ y in t, ∫ x in s, f x y := by
  apply integral_integral_swap
  rw [integrable_prod_iff hm.aestronglyMeasurable]
  refine ⟨hi, ?_⟩
  have int : IntegrableOn (fun x => ∫ y in t, f x y) s := by
    by_contra h
    exact hne (integral_undef h)
  apply Integrable.congr int
  filter_upwards [ae_restrict_mem hs] with x hx
  apply integral_congr_ae
  filter_upwards [ae_restrict_mem ht] with y hy
  exact (Real.norm_of_nonneg (hp x hx y hy)).symm

theorem response_integral (R : ℝ) (hr : 0 < R) :
    (∫ u in Ioi (0:ℝ), response ((R^2/π^2)/u^2)) = π/2*R := by
  have e := kernel_integral R hr
  rw [intervalIntegral.integral_of_le zero_le_one] at e
  have hp : (∫ t in Ioc (0:ℝ) 1, ∫ u in Ioi (0:ℝ), K R t u) ≠ 0 := by
    unfold K
    rw [e]
    positivity
  have hi : ∀ᵐ t ∂volume.restrict (Ioc (0:ℝ) 1), IntegrableOn (K R t) (Ioi 0) := by
    filter_upwards [ae_restrict_mem measurableSet_Ioc,
        (ae_restrict_of_ae (show ∀ᵐ t : ℝ, t ≠ 1 by rw [ae_iff]; simp))] with t ht hn
    have hh : 0 < 1-t^2 := by nlinarith [ht.1,lt_of_le_of_ne ht.2 hn]
    exact (integrable_inv_one_add_mul_sq
      (show π*√(1-t^2)/(2*R) ≠ 0 by positivity)).integrableOn
  have eq := positive_swap (K R) _ _ measurableSet_Ioc measurableSet_Ioi
    (by unfold Function.uncurry K; fun_prop) (by intros; unfold K; positivity) hi hp
  rw [← e,show (∫ t in Ioc (0:ℝ) 1, ∫ u in Ioi (0:ℝ),
    (1+((π*√(1-t^2)/(2*R))*u)^2)⁻¹) = _ from eq]
  apply setIntegral_congr_fun measurableSet_Ioi
  exact fun u hu => (kernel_link R u hr hu).symm

def layers (A u x : ℝ) := if x < u then response (A/u^2)/u else 0

theorem horizon (A u : ℝ) (hu : 0 < u) :
    (∫ x in Ioi (0:ℝ), layers A u x) = response (A/u^2) := by
  have hh : layers A u = (Iio u).indicator (fun _ => response (A/u^2)/u) := by
    funext x
    simp [layers, Set.indicator,mem_Iio]
  rw [hh,integral_indicator measurableSet_Iio, Measure.restrict_restrict measurableSet_Iio,
    Iio_inter_Ioi, setIntegral_const, volume_real_Ioo, sub_zero, max_eq_left hu.le,smul_eq_mul]
  field_simp

theorem spectrum (A x : ℝ) (ha : 0 < A) (hx : 0 < x) :
    (∫ u in Ioi (0:ℝ), layers A u x) = G (A/x^2) := by
  have hh : (fun u => layers A u x) = (Ioi x).indicator (fun u => response (A/u^2)/u) := by
    funext u
    simp [layers, Set.indicator,mem_Ioi]
  rw [hh,integral_indicator measurableSet_Ioi, Measure.restrict_restrict measurableSet_Ioi,
    Ioi_inter_Ioi,max_eq_left hx.le,thermal_recover A x ha hx]

theorem entropy_integral (S : ℝ) (hs : 0 < S) :
    (∫ u in Ioi (0:ℝ), G (S/(π^2*u^2))) = π/2*√S := by
  let A := S/π^2
  have ha : 0 < A := by unfold A; positivity
  have e := response_integral (√S) (by positivity)
  rw [Real.sq_sqrt hs.le] at e
  have he : (∫ u in Ioi (0:ℝ), ∫ x in Ioi (0:ℝ), layers A u x) = π/2*√S := by
    rw [← e]
    apply setIntegral_congr_fun measurableSet_Ioi
    exact fun u hu => horizon A u hu
  have hi : ∀ᵐ u ∂volume.restrict (Ioi (0:ℝ)), IntegrableOn (layers A u) (Ioi 0) := by
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with u hu
    have h : 0 < u := hu
    by_contra hn
    exact (resp_pos (show 0 < A/u^2 by positivity)).ne' ((horizon A u h).symm.trans (integral_undef hn))
  have hm : Measurable (Function.uncurry (layers A)) := by
    unfold Function.uncurry layers response occ
    exact Measurable.ite (measurableSet_lt measurable_snd measurable_fst) (by fun_prop) (by fun_prop)
  have hpos : ∀ u ∈ Ioi (0:ℝ), ∀ x ∈ Ioi (0:ℝ), 0 ≤ layers A u x := by
    intro u hu x _
    have h : 0 < u := hu
    unfold layers
    split
    · exact (div_pos (resp_pos (by positivity)) h).le
    · exact le_rfl
  rw [positive_swap _ _ _ measurableSet_Ioi measurableSet_Ioi hm hpos hi (by rw [he]; positivity)] at he
  rw [← he]
  apply setIntegral_congr_fun measurableSet_Ioi
  intro u hu
  dsimp only
  rw [spectrum A u ha hu]
  unfold A
  ring_nf
end
end Hair
