import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

noncomputable section
namespace Focusing
open Set Filter Topology MeasureTheory

def f (s : ℝ) : ℝ := 1-3/8*s

def cost (Q : ℝ → ℝ) : ℝ := ∫ s in (0:ℝ)..8/3, (f s)^2 * Q s

def defect (θ S : ℝ → ℝ) (s : ℝ) : ℝ :=
  (f s*θ s+3/4)^2/2 + (f s)^2*S s

/- S may absorb shear or any other nonnegative additional focusing. -/
theorem opticalIdentity {θ R S : ℝ → ℝ} (ht : Continuous θ)
    (hr : Continuous R) (hs : Continuous S)
    (hd : ∀ s ∈ Icc (0:ℝ) (8/3), HasDerivAt θ (-(θ s)^2/2-S s-R s) s) :
    (∫ s in (0:ℝ)..8/3, -(f s)^2 * R s) =
      -θ 0-3/4+(∫ s in (0:ℝ)..8/3, defect θ S s) := by
  let W := fun s => (f s)^2 * θ s
  let A := fun s => -(f s)^2 * R s
  have ha : Continuous A := by unfold A f; fun_prop
  have hb : Continuous (defect θ S) := by unfold defect f; fun_prop
  have hd' : ∀ s ∈ uIcc (0:ℝ) (8/3),
      HasDerivAt W (A s + 9/32 - defect θ S s) s := by
    rw [uIcc_of_le (by norm_num : (0:ℝ) ≤ 8/3)]
    intro s h
    have d := (hasDerivAt_const s (1:ℝ)).sub ((hasDerivAt_id' s).const_mul (3/8))
    convert (d.fun_pow 2).mul (hd s h) using 1
    · rfl
    unfold A defect f
    norm_num
    ring
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt hd'
    (((ha.add (continuous_const (y := (9:ℝ)/32))).sub hb).intervalIntegrable _ _)
  rw [intervalIntegral.integral_sub (f := fun s => A s + 9/32)
    ((ha.add continuous_const).intervalIntegrable _ _) (hb.intervalIntegrable _ _),
    intervalIntegral.integral_add (ha.intervalIntegrable _ _) (intervalIntegrable_const),
    intervalIntegral.integral_const,smul_eq_mul] at h
  unfold W A f at h
  unfold f
  linarith

theorem rayBound {θ R S : ℝ → ℝ} (ht : Continuous θ)
    (hr : Continuous R) (hs : Continuous S) (h0 : θ 0 < -3/2)
    (hd : ∀ s ∈ Icc (0:ℝ) (8/3), 0 ≤ S s ∧ HasDerivAt θ (-(θ s)^2/2-S s-R s) s) :
    3/4 < ∫ s in (0:ℝ)..8/3, -(f s)^2 * R s := by
  rw [opticalIdentity ht hr hs (fun s h => (hd s h).2)]
  have he : 0 ≤ ∫ s in (0:ℝ)..8/3, defect θ S s := by
    apply intervalIntegral.integral_nonneg (by norm_num)
    intro s h
    exact add_nonneg (by positivity) (mul_nonneg (sq_nonneg _) (hd s h).1)
  linarith

theorem strictAverage {α : Type*} [MeasurableSpace α] {μ : Measure α}
    [IsProbabilityMeasure μ] {a : ℝ} {Y : α → ℝ}
    (hi : Integrable Y μ) (hl : ∀ u, a < Y u) :
    a < ∫ u, Y u ∂μ := by
  have hp : ∀ u, 0 < Y u - a := fun u => sub_pos.mpr (hl u)
  have he : 0 < ∫ u, Y u-a ∂μ := by
    rw [integral_pos_iff_support_of_nonneg (fun u => (hp u).le)
      (hi.sub (integrable_const a)),Function.support_eq_univ (fun u => (hp u).ne')]
    simp
  rw [integral_sub hi (integrable_const _),integral_const,probReal_univ,one_smul] at he
  exact sub_pos.mp he

/- C and T are the classical and total quantum null stress in Hubble units. -/
theorem qeiToRicci {α : Type*} [MeasurableSpace α] {μ : Measure α}
    {C T R : α → ℝ} {N : ℕ} {g Q : ℝ} (hg : 0 ≤ g)
    (hi : Integrable C μ) (hj : Integrable T μ) (hc : ∀ u, 0 ≤ C u)
    (he : ∀ u, R u = 8*Real.pi*g*(C u+T u))
    (hq : -(N:ℝ)*Q ≤ ∫ u, T u ∂μ) :
    -(8*Real.pi*N*g)*Q ≤ ∫ u, R u ∂μ := by
  have h := integral_nonneg (μ := μ) hc
  rw [funext he,integral_const_mul,integral_add hi hj]
  linarith only [mul_le_mul_of_nonneg_left
    (show -(N:ℝ)*Q ≤ (∫ u, C u ∂μ) + ∫ u, T u ∂μ by linarith)
    (by positivity : 0 ≤ 8*Real.pi*g)]

/- μ can be the launch probability on the interval with density p². -/
theorem averagedNoGo {α : Type*} [MeasurableSpace α] {μ : Measure α}
    [IsProbabilityMeasure μ] {θ R S : α → ℝ → ℝ} {Q : ℝ → ℝ} {N : ℕ} {g : ℝ}
    (hc : ∀ u, Continuous (θ u) ∧ Continuous (R u) ∧ Continuous (S u))
    (h0 : ∀ u, θ u 0 < -3/2)
    (hd : ∀ u, ∀ s ∈ Icc (0:ℝ) (8/3), 0 ≤ S u s ∧
      HasDerivAt (θ u) (-(θ u s)^2/2-S u s-R u s) s)
    (hi : Integrable (fun z : ℝ × α => -(f z.1)^2 * R z.2 z.1)
      ((volume.restrict (Ioc 0 (8/3))).prod μ))
    (hj : IntervalIntegrable (fun s => (f s)^2 * Q s) volume 0 (8/3))
    (hl : ∀ s ∈ Icc (0:ℝ) (8/3), -(8*Real.pi*N*g)*Q s ≤ ∫ u, R u s ∂μ) :
    3/4 < 8*Real.pi*N*g*cost Q := by
  let m := (volume : Measure ℝ).restrict (Ioc 0 (8/3))
  let F := fun s u => -(f s)^2 * R u s
  have hF : Integrable (Function.uncurry F) (m.prod μ) := hi
  have hle : (0:ℝ) ≤ 8/3 := by norm_num
  have hr : ∀ u, 3/4 < ∫ s, F s u ∂m := by
    intro u
    have h := rayBound (hc u).1 (hc u).2.1 (hc u).2.2 (h0 u) (hd u)
    rw [intervalIntegral.integral_of_le hle] at h
    exact h
  have ha : 3/4 < ∫ s, ∫ u, F s u ∂μ ∂m := by
    rw [integral_integral_swap hF]
    exact strictAverage hF.integral_prod_right hr
  have hQ : Integrable (fun s => (f s)^2 * Q s) m :=
    (intervalIntegrable_iff_integrableOn_Ioc_of_le hle).mp hj
  apply ha.trans_le
  unfold cost
  rw [intervalIntegral.integral_of_le hle,← integral_const_mul]
  apply integral_mono_ae hF.integral_prod_left (hQ.const_mul _)
  filter_upwards [ae_restrict_mem measurableSet_Ioc] with s hs
  simp only [Function.uncurry,F]
  rw [integral_const_mul]
  linarith only [mul_le_mul_of_nonneg_left (hl s ⟨hs.1.le,hs.2⟩) (sq_nonneg (f s))]

theorem constantCost (q : ℝ) : cost (fun _ => q) = 8/9*q := by
  let V := fun s => -(8/9)*(f s)^3
  have hv : ∀ s, HasDerivAt V ((f s)^2) s := by
    intro s
    have d := (hasDerivAt_const s (1:ℝ)).sub ((hasDerivAt_id' s).const_mul (3/8))
    convert (d.fun_pow 3).const_mul (-(8/9)) using 1
    · rfl
    unfold f
    norm_num
    ring
  have hc : Continuous (fun s => (f s)^2) := by unfold f; fun_prop
  unfold cost
  rw [intervalIntegral.integral_mul_const,
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun s _ => hv s)
      (hc.intervalIntegrable _ _)]
  unfold V f
  ring

theorem tubeThreshold {N : ℕ} {g q : ℝ}
    (h : 3/4 < 8*Real.pi*N*g*cost (fun _ => q)) :
    27/(256*Real.pi) < N*g*q := by
  rw [constantCost] at h
  rw [div_lt_iff₀ (by positivity)]
  linarith

theorem qStarBound {E : Set ℝ} {N : ℕ} {g : ℝ} (hg : 0 < N*g)
    (hne : E.Nonempty) (h : ∀ q ∈ E, 3/4 < 8*Real.pi*N*g*cost (fun _ => q)) :
    27/(256*Real.pi) ≤ N*g*sInf E := by
  rw [mul_comm ((N:ℝ)*g),← div_le_iff₀ hg]
  apply le_csInf hne
  intro q hq
  rw [div_le_iff₀ hg,mul_comm q]
  exact (tubeThreshold (h q hq)).le

end Focusing
