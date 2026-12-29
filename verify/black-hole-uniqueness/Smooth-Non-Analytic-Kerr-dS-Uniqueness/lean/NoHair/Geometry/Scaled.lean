module

public import NoHair.Corner
public import NoHair.Geometry.Potential
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

@[expose] public section
noncomputable section
namespace NoHair.Geometry
open Complex Filter Topology MeasureTheory

/-- Componentwise period integral in the kernel plus a unit rotation plane.
Taking arbitrary coordinate functionals recovers the full vector identity. -/
theorem period_integral (x u v : ℝ) :
    (∫ t : ℝ in 0..(2*Real.pi), x+u*Real.cos t+v*Real.sin t) = 2*Real.pi*x := by
  let F (t : ℝ) := x*t + u*Real.sin t - v*Real.cos t
  have hd (t : ℝ) : HasDerivAt F (x+u*Real.cos t+v*Real.sin t) t := by
    have H := (((hasDerivAt_id' t).const_mul x).fun_add
      ((Real.hasDerivAt_sin t).const_mul u)).fun_sub
      ((Real.hasDerivAt_cos t).const_mul v)
    simpa [F] using H
  have hi : Continuous (fun t => x+u*Real.cos t+v*Real.sin t) :=
    (continuous_const.add (continuous_const.mul Real.continuous_cos)).add
      (continuous_const.mul Real.continuous_sin)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => hd t) (hi.intervalIntegrable _ _)]
  simp [F, Real.sin_two_pi, Real.cos_two_pi]
  ring

theorem period_projection {x u v : ℝ}
    (h : (∫ t : ℝ in 0..(2*Real.pi), x+u*Real.cos t+v*Real.sin t) = 0) : x = 0 := by
  rw [period_integral] at h
  exact (mul_eq_zero.mp h).resolve_left (by positivity)

/-- Limit of the inverse entries of [-a,b;b,c]. Scale factors are removed
before forming this Gram matrix. The determinant is -delta. -/
theorem inverse_limits {ι : Type*} {l : Filter ι} {a b c : ι → ℝ} {a₀ c₀ : ℝ}
    (ha : Tendsto a l (𝓝 a₀)) (hb : Tendsto b l (𝓝 0)) (hc : Tendsto c l (𝓝 c₀))
    (h₁ : 0 < a₀) (h₂ : 0 < c₀) :
    (∀ᶠ i in l, 0 < delta (a i) (b i) (c i)) ∧
    Tendsto (fun i => -(c i/delta (a i) (b i) (c i))) l (𝓝 (-(1/a₀))) ∧
    Tendsto (fun i => b i/delta (a i) (b i) (c i)) l (𝓝 0) ∧
    Tendsto (fun i => a i/delta (a i) (b i) (c i)) l (𝓝 (1/c₀)) := by
  have hd := delta_limit ha hb hc
  have hp := mul_pos h₁ h₂
  refine ⟨hd.eventually_const_lt hp, ?_, ?_, ?_⟩
  · convert (hc.div hd hp.ne').neg using 2
    field_simp
  · convert hb.div hd hp.ne' using 2
    simp
  · convert ha.div hd hp.ne' using 2
    field_simp

theorem gram_coefficients (B : Basis) (a b c : ℝ)
    (ht : B.g₀₀ = -a) (hm : B.g₀₁ = b) (hs : B.g₁₁ = c) (x y : ℂ) :
    B.contract (x,y) (x,y) = inverseGram a b c x y := by
  simp only [Basis.contract, Basis.detG, ht, hm, hs, inverseGram, delta]
  push_cast
  rw [show -(a:ℂ)*c-(b:ℂ)^2 = -((a:ℂ)*c+(b:ℂ)^2) by ring, div_neg]
  ring

/-- Contracting a covector with the raised components of a bounded
covector J grows at most linearly in its auxiliary norm. -/
theorem linear_term (B : Basis) (x y : ℂ) (J : ℂ × ℂ) (C : ℝ)
    (h₀ : ‖(B.g₁₁*J.1-B.g₀₁*J.2)/B.detG‖ ≤ C)
    (h₁ : ‖(B.g₀₀*J.2-B.g₀₁*J.1)/B.detG‖ ≤ C) :
    ‖B.contract (x,y) J‖ ≤ 2*C*auxNorm x y := by
  have he : B.contract (x,y) J =
      x*((B.g₁₁*J.1-B.g₀₁*J.2)/B.detG)+y*((B.g₀₀*J.2-B.g₀₁*J.1)/B.detG) := by
    simp only [Basis.contract]
    ring
  have hx : ‖x‖ ≤ auxNorm x y := by
    unfold auxNorm
    rw [normSq_eq_norm_sq x]
    exact (Real.sqrt_sq (norm_nonneg x)).symm.le.trans
      (Real.sqrt_le_sqrt (le_add_of_nonneg_right (normSq_nonneg y)))
  have hy : ‖y‖ ≤ auxNorm x y := by
    unfold auxNorm
    rw [normSq_eq_norm_sq y]
    exact (Real.sqrt_sq (norm_nonneg y)).symm.le.trans
      (Real.sqrt_le_sqrt (le_add_of_nonneg_left (normSq_nonneg x)))
  rw [he]
  refine (norm_add_le _ _).trans ?_
  rw [norm_mul, norm_mul]
  linarith only [mul_le_mul hx h₀ (norm_nonneg _) ((norm_nonneg _).trans hx),
    mul_le_mul hy h₁ (norm_nonneg _) ((norm_nonneg _).trans hy)]

/-- Absorption at an edge or corner. The two norms control precisely
the linear term and the smooth scalar remainder of V. -/
theorem edge_margin (B : Basis) (A J : ℂ × ℂ) (w z bz dz2 s₁ s₂ : ℂ)
    (h k C R L : ℝ) (hL : 1 ≤ L) (hR : 0 ≤ R) (hcost : C+R ≤ 2*k*L)
    (hsize : 9*h ≤ 2*k*L^2) (hg : (B.contract A A).re ≤ -k*L^2)
    (hlin : ‖8/z * B.contract A J‖ ≤ C*L) (hsm : ‖remainder w h z bz dz2 s₁ s₂‖ ≤ R) :
    (V B A J w h z bz dz2 s₁ s₂).re ≤ -2*k*L^2 ∧
    (V B A J w h z bz dz2 s₁ s₂).re ≤ -9*h := by
  have hs := (Complex.re_le_norm _).trans hsm
  have hl := (neg_le_abs _).trans ((Complex.abs_re_le_norm _).trans hlin)
  suffices H : (V B A J w h z bz dz2 s₁ s₂).re ≤ -2*k*L^2 by
    exact ⟨H,H.trans (by linarith)⟩
  unfold V
  rw [add_re, sub_re, show ((4:ℂ)*B.contract A A).re = 4*(B.contract A A).re by simp]
  linarith only [hg, hs, hl, mul_le_mul_of_nonneg_right hcost (show 0 ≤ L by linarith),
    mul_le_mul_of_nonneg_left hL hR]

theorem interior_margin {U U₀ : ℂ} {h : ℝ} (hh : 0 < h) (hm : U₀.re ≤ -6*(3*h))
    (hclose : ‖U-U₀‖ ≤ 9*h) : U.re ≤ -9*h ∧ U.re < 0 := by
  have H := (Complex.re_le_norm _).trans hclose
  rw [sub_re] at H
  constructor <;> linarith

end NoHair.Geometry
