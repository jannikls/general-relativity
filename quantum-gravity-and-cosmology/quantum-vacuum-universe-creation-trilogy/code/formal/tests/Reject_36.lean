import NullBarrier
noncomputable section
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_plateauHeight : √(2*π) < √(3/2)*(log 8-π/2) := by
  have hp := Real.pi_lt_d2
  have hs : (1.22:ℝ) < √(3/2) := by
    nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3/2), Real.sqrt_nonneg (3/2)]
  have he : log (2:ℝ) * 6 < log 80 := by
    have h := Real.log_lt_log (by norm_num : (0:ℝ) < 2^6) (by norm_num : (2:ℝ)^6 < 80)
    rw [Real.log_pow] at h
    norm_num at h
    linarith
  have h₁ : √(2*π) < 2.6 := by nlinarith [Real.sq_sqrt (by positivity : 0 ≤ 2*π)]
  nlinarith [Real.log_two_gt_d9]
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_strictMass {R M : ℝ} (hc : ContinuousAt Φ R)
    (bounds : M ≤ R/2 → ∀ r > R, ∃ m ψ d D, Exterior m ψ d D ∧
      (∀ t ∈ Ici 1, m t < 1) ∧ ψ 1 = Φ r)
    (h : √(3/2)*(log 80-π/2) ≤ Φ R) : R < M := by
  by_contra! h₁
  have h₂ := exteriorLimit hc (bounds h₁)
  have h₃ := plateauHeight.trans_le h
  nlinarith [Real.sq_sqrt (by positivity : 0 ≤ 2*π), Real.sqrt_nonneg (2*π)]
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_cutoffSlope {L B s p q y : ℝ} (hy : y ∈ Ioo (0:ℝ) 1) (hs : 1-y^2 ≤ s^2)
    (hp : |p| ≤ B) (hd : s*q = L*p) (hL : L^2*(3/4+2*B^2) = 3) :
    -q ≥ √(3/2)*(1/√(1-y^2)) := by
  have hh : 0 < 1-y^2 := by nlinarith [hy.1,hy.2]
  have h₁ := pow_le_pow_left₀ (abs_nonneg p) hp 2
  rw [sq_abs] at h₁
  have h₂ : (1-y^2)*q^2 ≤ 3/2 := by
    have hc := congrArg (fun z : ℝ => z^2) hd
    simp only [mul_pow] at hc
    linarith only [hc, mul_le_mul_of_nonneg_right hs (sq_nonneg q),
      mul_le_mul_of_nonneg_left h₁ (sq_nonneg L), cutoffRadius hL]
  rw [← mul_div_assoc, mul_one, le_div_iff₀ (by positivity)]
  have he : (-q*√(1-y^2))^2 ≤ (√(3/2))^2 := by
    rw [mul_pow, neg_sq, Real.sq_sqrt hh.le, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3/2)]
    linarith
  nlinarith [Real.sqrt_nonneg (3/2)]
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_cutoffLoss (hc : ContinuousOn Φ (Icc 0 1))
    (hd : ∀ t ∈ Ioo 0 1, HasDerivAt Φ (d t) t)
    (hs : ∀ t ∈ Ioo 0 1, -d t ≤ √(3/2)*(1/√(1-t^2))) :
    Φ 0-Φ 1 ≤ √(3/2)*(π/3) := by
  have h : MonotoneOn (fun t => Φ t + √(3/2)*arcsin t) (Icc 0 1) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc _ _)
      (f' := fun t => d t + √(3/2)*(1/√(1-t^2)))
    · exact hc.add (continuousOn_const.mul continuous_arcsin.continuousOn)
    · rw [interior_Icc]
      intro t ht
      have ha := Real.hasDerivAt_arcsin (by linarith [ht.1] : t ≠ -1) ht.2.ne
      exact ((hd t ht).fun_add (ha.const_mul _)).hasDerivWithinAt
    · rw [interior_Icc]
      intro t ht
      linarith [hs t ht]
  have he := h (left_mem_Icc.mpr zero_le_one) (right_mem_Icc.mpr zero_le_one) zero_le_one
  simp only [arcsin_zero, arcsin_one] at he
  linarith
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_plateauMass {R L M : ℝ} (hR : √(3/2)*log 80 ≤ Φ R)
    (h₀ : √(3/2)*log 80 ≤ Φ 0) (loss : Φ 0-Φ L ≤ √(3/2)*(π/2))
    (cR : ContinuousAt Φ R) (cL : ContinuousAt Φ L)
    (eR : smallExterior Φ M R) (eL : smallExterior Φ M L) :
    max R L < M := by
  have hr := strictMass cR eR (by linarith [show 0 ≤ √(3/2)*(π/2) by positivity])
  have hl := strictMass cL eL (by linarith)
  rw [div_lt_iff₀ (by norm_num : (0:ℝ) < 2), max_lt_iff]
  constructor <;> linarith
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_radialScalar {h B : ℝ → ℝ} {r dg db X : ℝ} (hr : 0 < r) (hg : 0 < h r)
    (dh : HasDerivAt h dg r) (dB : HasDerivAt B db r)
    (rr : dg = h r*X^2/(2*r)) (ang : B r + r*db = h r) :
    HasDerivAt (fun t => mass t (h t) (B t)) (B r/h r*X^2/2) r := by
  refine (((hasDerivAt_id' r).div_const 2).fun_mul
    ((dB.fun_div dh hg.ne').const_sub 1)).congr_deriv ?_
  rw [rr]
  rw [← ang] at hg ⊢
  field_simp
  ring
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_incomingMass {r g B w z ms mr : ℝ}
    (hs : ms = -(r^2/(2*g))*w*(w-B*z)) (hr : mr = B/g*(r*z)^2/4) :
    ms-B/2*mr = -(r^2/(2*g))*(w+B/2*z)^2 := by
  rw [hs,hr]
  ring
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_incomingSign {r g B w z ms mr : ℝ} (hg : 0 < g)
    (hs : ms = -(r^2/(2*g))*w*(w-B*z)) (hr : mr = B/g*(r*z)^2/4) :
    ms+B/2*mr ≤ 0 := by
  rw [incomingMass hs hr]
  exact mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr (by positivity)) (sq_nonneg _)
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_requiredNegativeFlux {Y T : ℝ → ℝ} (hab : a ≤ b) (init : v a ≤ 0)
    (fin : 0 < v b) (hY : ∀ t ∈ Icc a b, 0 ≤ Y t)
    (cy : ContinuousOn Y (uIcc a b)) (ct : ContinuousOn T (uIcc a b))
    (focus : ∀ t ∈ uIcc a b, HasDerivAt v (-(Y t + T t)/2) t) :
    (∫ t in a..b, T t) > 0 := by
  have h : ∀ t ∈ uIcc a b, HasDerivAt (fun s => -2*v s) (Y t + T t) t := by
    intro t ht
    exact ((focus t ht).const_mul (-2)).congr_deriv (by ring)
  have he := intervalIntegral.integral_eq_sub_of_hasDerivAt h (cy.add ct).intervalIntegrable
  rw [intervalIntegral.integral_add cy.intervalIntegrable ct.intervalIntegrable] at he
  linarith [intervalIntegral.integral_nonneg (μ := volume) hab hY]
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_survivingTail {f : ℝ → ℝ} {c : ℝ} (hc : 0 < c)
    (hf : ContinuousOn f (Ici 1)) (h : ∀ t ≥ 1, c/t ≤ f t) :
    Tendsto (fun T => ∫ t in (1:ℝ)..T, f t) atTop atBot := by
  apply tendsto_atTop_mono' _ _ (Real.tendsto_log_atTop.const_mul_atTop hc)
  filter_upwards [eventually_ge_atTop (1:ℝ)] with T hT
  have ht : uIcc (1:ℝ) T ⊆ Ici 1 := by rw [uIcc_of_le hT]; exact Icc_subset_Ici_self
  have hd : ∀ t ∈ uIcc (1:ℝ) T, HasDerivAt (fun z => c*log z) (c/t) t := by
    intro t h₁
    have hp : 0 < t := zero_lt_one.trans_le (ht h₁)
    exact (((hasDerivAt_id' t).log hp.ne').const_mul c).congr_deriv (by ring)
  have hg : ContinuousOn (fun t => c/t) (uIcc (1:ℝ) T) := by
    intro t h₁
    exact (continuousAt_const.div continuousAt_id
      (zero_lt_one.trans_le (ht h₁)).ne').continuousWithinAt
  have he := intervalIntegral.integral_mono_on (μ := volume) hT hg.intervalIntegrable
    (hf.mono ht).intervalIntegrable (fun t ht => h t ht.1)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd hg.intervalIntegrable, log_one, mul_zero,
      sub_zero] at he
  exact he
end Seed
namespace Seed
open Real Set Filter Topology MeasureTheory
variable {u v du dv : ℝ → ℝ} {a b k x y : ℝ}
variable {m Φ d D : ℝ → ℝ}
theorem reject_opticalChain {q j A D : ℝ → ℝ} {Q e l : ℝ}
    (hq : HasDerivAt q (j Q) Q) (hj : HasDerivAt j l Q)
    (hA : HasDerivAt A (D (q Q)) (q Q)) (hD : HasDerivAt D e (q Q)) :
    HasDerivAt (fun z => A (q z)) (D (q Q)*j Q) Q ∧
    HasDerivAt (fun z => D (q z)*j z) (e*(j Q)^2-D (q Q)*l) Q := by
  exact ⟨hA.comp Q hq, ((hD.comp Q hq).fun_mul hj).congr_deriv
    (by simp only [Function.comp_apply]; ring)⟩
end Seed
