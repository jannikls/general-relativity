module

public import Rotscc.Argument
public import Mathlib.Analysis.Calculus.DSlope

/-!
Ground removal for the whole projected product. The second factor
may contain zeros even when the first factor has a simple zero.
-/

public section
namespace Rotscc
open Complex Filter Metric Set Topology

theorem quotient_regular {F : ℂ → ℂ} {c : ℂ} {S : Set ℂ}
    (hF : AnalyticOnNhd ℂ F S) (hz : F c = 0) :
    AnalyticOnNhd ℂ (dslope F c) S ∧ dslope F c c = deriv F c ∧
    ∀ z ≠ c, dslope F c z = F z / (z - c) := by
  refine ⟨hF.dslope _, dslope_same _ _, fun z h => ?_⟩
  rw [dslope_of_ne _ h, slope_def_field, hz, sub_zero]

theorem quotient_factor {G H : ℂ → ℂ} {c : ℂ}
    (hg : AnalyticAt ℂ G c) (hh : AnalyticAt ℂ H c) (hz : G c = 0) :
    dslope (G * H) c = dslope G c * H := by
  ext1 z
  by_cases he : z = c
  · subst z
    rw [dslope_same, deriv_mul hg.differentiableAt hh.differentiableAt, Pi.mul_apply,
      dslope_same, hz, zero_mul, add_zero]
  · rw [Pi.mul_apply, dslope_of_ne _ he, dslope_of_ne _ he, slope_def_field, slope_def_field,
      Pi.mul_apply, Pi.mul_apply, hz, zero_mul, sub_zero, sub_zero, div_mul_eq_mul_div]

theorem quotient_center_test {G H : ℂ → ℂ} {c : ℂ}
    (hg : AnalyticAt ℂ G c) (hh : AnalyticAt ℂ H c) (hz : G c = 0) (hs : deriv G c ≠ 0) :
    dslope (G * H) c c = 0 ↔ H c = 0 := by
  rw [quotient_factor hg hh hz, Pi.mul_apply, dslope_same, mul_eq_zero]
  exact or_iff_right hs

theorem quotient_off_center {F : ℂ → ℂ} {c z : ℂ} (hz : F c = 0) (he : z ≠ c) :
    dslope F c z = 0 ↔ F z = 0 := by
  rw [dslope_of_ne _ he, slope_def_field, hz, sub_zero, div_eq_zero_iff]
  exact or_iff_left (sub_ne_zero.mpr he)

/-- A finite product over a cluster detects every root. Repeated factors are allowed. -/
theorem cluster_zero {ι : Type*} (s : Finset ι) (D : ℂ → ℂ) (e : ι → ℂ) :
    (∏ i ∈ s, D (e i)) = 0 ↔ ∃ i ∈ s, D (e i) = 0 :=
  Finset.prod_eq_zero_iff

theorem quotient_integral {F : ℂ → ℂ} {c z w : ℂ} {r : ℝ}
    (hr : 0 < r) (ha : AnalyticOnNhd ℂ F (closedBall c r)) (hw : w ∈ ball c r)
    (hz : z ∈ ball c r) (h0 : F w = 0) :
    ((2 * Real.pi * I : ℂ)⁻¹ • ∮ v in C(c, r), (v - z)⁻¹ • (F v / (v - w))) =
      dslope F w z := by
  have hd := (ha.dslope w).differentiableOn.diffContOnCl_ball (Subset.refl _)
  have he : EqOn (fun v => (v - z)⁻¹ • (F v / (v - w)))
      (fun v => (v - z)⁻¹ • dslope F w v) (sphere c r) := by
    intro v hv
    have hvw : v ≠ w := fun h =>
      (mem_ball.mp hw).ne (h ▸ mem_sphere.mp hv)
    dsimp only
    rw [dslope_of_ne _ hvw, slope_def_field, h0, sub_zero]
  rw [circleIntegral.integral_congr hr.le he]
  exact hd.two_pi_i_inv_smul_circleIntegral_sub_inv_smul hz

/-- Joint continuity, including the moving diagonal, from a common analytic disk.
No continuity of the derivative in the spin parameter is assumed. -/
theorem quotient_continuous {F : ℝ → ℂ → ℂ} {a : ℝ} {w : ℝ → ℂ} {c z : ℂ} {r : ℝ}
    (hr : 0 < r) (hw : ContinuousAt w a) (hc : w a ∈ ball c r) (hz : z ∈ ball c r)
    (hreg : ∀ v ∈ sphere c r, ContinuousAt (Function.uncurry F) (a, v))
    (ha : ∀ᶠ b in 𝓝 a, AnalyticOnNhd ℂ (F b) (closedBall c r) ∧ F b (w b) = 0) :
    ContinuousAt (fun x : ℝ × ℂ => dslope (F x.1) (w x.1) x.2) (a, z) := by
  let H := fun (x : ℝ × ℂ) (v : ℂ) => (v - x.2)⁻¹ • (F x.1 v / (v - w x.1))
  have hne : ∀ u ∈ ball c r, ∀ v ∈ sphere c r, v - u ≠ 0 := by
    intro u hu v hv
    exact sub_ne_zero.mpr (fun h => (mem_ball.mp hu).ne (h ▸ mem_sphere.mp hv))
  have hU : TendstoUniformlyOn H (H (a, z)) (𝓝 (a, z)) (sphere c r) := by
    refine uniform_on_circle (fun v hv => ?_)
    let T := (ℝ × ℂ) × ℂ
    have hm : ContinuousAt (fun p : T => (p.1.1, p.2)) ((a, z), v) := by fun_prop
    have hF : ContinuousAt (fun p : T => F p.1.1 p.2) ((a, z), v) :=
      ContinuousAt.comp (g := Function.uncurry F) (f := fun p : T => (p.1.1, p.2)) (hreg v hv) hm
    have hd : ContinuousAt (fun p : T => p.2 - p.1.2) ((a, z), v) := by fun_prop
    have he : ContinuousAt (fun p : T => p.2 - w p.1.1) ((a, z), v) := by
      exact continuousAt_snd.sub (ContinuousAt.comp (g := w) (f := fun p : T => p.1.1)
        (x := ((a, z), v)) hw (by fun_prop))
    exact (hd.inv₀ (hne z hz v hv)).smul (hF.div he (hne (w a) hc v hv))
  have hcond : ∀ᶠ x in 𝓝 (a, z),
      (AnalyticOnNhd ℂ (F x.1) (closedBall c r) ∧ F x.1 (w x.1) = 0) ∧
      w x.1 ∈ ball c r ∧ x.2 ∈ ball c r := by
    have hwb := hw.eventually (isOpen_ball.mem_nhds hc)
    exact ((continuousAt_fst (p := (a, z))).eventually ha).and
      (((continuousAt_fst (p := (a, z))).eventually hwb).and
        ((continuousAt_snd (p := (a, z))).eventually (isOpen_ball.mem_nhds hz)))
  have hcon : ∀ᶠ x in 𝓝 (a, z), ContinuousOn (H x) (sphere c r) := by
    filter_upwards [hcond] with x hx
    refine ((continuousOn_id.sub continuousOn_const).inv₀ (hne x.2 hx.2.2)).smul ?_
    exact (hx.1.1.continuousOn.mono sphere_subset_closedBall).div
      (continuousOn_id.sub continuousOn_const) (hne _ hx.2.1)
  have ht := hU.tendsto_circleIntegral_of_continuousOn hr.le hcon
  let J := fun x => (2 * Real.pi * I : ℂ)⁻¹ • ∮ v in C(c, r), H x v
  have hj : ContinuousAt J (a, z) := tendsto_const_nhds.smul ht
  have heq : J =ᶠ[𝓝 (a, z)] (fun x => dslope (F x.1) (w x.1) x.2) := by
    filter_upwards [hcond] with x hx
    exact quotient_integral hr hx.1.1 hx.2.1 hx.2.2 hx.1.2
  exact hj.congr heq

end Rotscc
