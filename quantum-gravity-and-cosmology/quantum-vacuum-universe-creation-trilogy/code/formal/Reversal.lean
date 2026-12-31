import Optical

noncomputable section
namespace Focusing
open Set Filter Topology MeasureTheory

def weighted (a b : ℝ) (R S : ℝ → ℝ) : ℝ := ∫ t in a..b, R t*S t

/- The hypotheses give the affine radial equation on a pre-axis segment. -/
theorem affineImpulse {v R Ric : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b)
    (hr : Continuous R) (hi : Continuous Ric)
    (hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t) :
    -weighted a b R Ric = 2*(v b-v a) := by
  have hc : Continuous (fun t => -(R t*Ric t)/2) := by fun_prop
  have he := intervalIntegral.integral_eq_sub_of_hasDerivAt
    (fun t ht => hd t (by rwa [uIcc_of_le hab] at ht)) (hc.intervalIntegrable a b)
  rw [intervalIntegral.integral_div,intervalIntegral.integral_neg] at he
  unfold weighted
  linarith

theorem weightedReversal {v R Ric : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b)
    (hr : Continuous R) (hi : Continuous Ric) (ha : v a < 0)
    (hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t) :
    0 < v b ↔ 2*|v a| < -weighted a b R Ric := by
  rw [affineImpulse hab hr hi hd,abs_of_neg ha]
  constructor <;> intro h <;> linarith

theorem coupledSplit {R Ric C T : ℝ → ℝ} {a b G : ℝ} (hab : a ≤ b)
    (hr : Continuous R) (hc : Continuous C) (ht : Continuous T)
    (he : ∀ t ∈ Icc a b, Ric t = 8*Real.pi*G*(C t+T t)) :
    weighted a b R Ric = 8*Real.pi*G*(weighted a b R C + weighted a b R T) := by
  have hc' : Continuous (fun t => R t*C t) := by fun_prop
  have ht' : Continuous (fun t => R t*T t) := by fun_prop
  unfold weighted
  rw [← intervalIntegral.integral_add (hc'.intervalIntegrable _ _)
    (ht'.intervalIntegrable _ _),← intervalIntegral.integral_const_mul]
  apply intervalIntegral.integral_congr
  rw [uIcc_of_le hab]
  intro t h
  change R t*Ric t = 8*Real.pi*G*(R t*C t + R t*T t)
  rw [he t h]
  ring

theorem quantumReversal {v R Ric C T : ℝ → ℝ} {a b G : ℝ}
    (hab : a ≤ b) (hg : 0 < G) (hr : Continuous R) (hi : Continuous Ric)
    (hc : Continuous C) (ht : Continuous T) (ha : v a < 0)
    (hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t)
    (he : ∀ t ∈ Icc a b, Ric t = 8*Real.pi*G*(C t+T t)) :
    0 < v b ↔ |v a|/(4*Real.pi*G) + weighted a b R C < -weighted a b R T := by
  rw [weightedReversal hab hr hi ha hd,coupledSplit hab hr hc ht he,
    ← lt_sub_iff_add_lt,div_lt_iff₀ (by positivity)]
  constructor <;> intro h <;> linarith

theorem necFloor {v R Ric C T : ℝ → ℝ} {a b G : ℝ}
    (hab : a ≤ b) (hg : 0 < G) (hr : Continuous R) (hi : Continuous Ric)
    (hc : Continuous C) (ht : Continuous T) (ha : v a < 0) (hb : 0 < v b)
    (hp : ∀ t ∈ Icc a b, 0 < R t ∧ 0 ≤ C t)
    (hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t)
    (he : ∀ t ∈ Icc a b, Ric t = 8*Real.pi*G*(C t+T t)) :
    |v a|/(4*Real.pi*G) < -weighted a b R T := by
  have h := (quantumReversal hab hg hr hi hc ht ha hd he).mp hb
  have hn : 0 ≤ weighted a b R C :=
    intervalIntegral.integral_nonneg hab
      (fun t h => mul_nonneg (hp t h).1.le (hp t h).2)
  linarith

theorem noClassicalReversal {v R Ric : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b)
    (hr : Continuous R) (hi : Continuous Ric) (ha : v a < 0)
    (hp : ∀ t ∈ Icc a b, 0 < R t ∧ 0 ≤ Ric t)
    (hd : ∀ t ∈ Icc a b, HasDerivAt v (-(R t*Ric t)/2) t) :
    v b ≤ v a ∧ v b < 0 := by
  have h := affineImpulse hab hr hi hd
  have hn : 0 ≤ weighted a b R Ric :=
    intervalIntegral.integral_nonneg hab
      (fun t h => mul_nonneg (hp t h).1.le (hp t h).2)
  constructor <;> linarith

end Focusing
