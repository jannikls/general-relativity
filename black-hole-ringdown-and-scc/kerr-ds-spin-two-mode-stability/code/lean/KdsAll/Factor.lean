import KdsAll.LeftMultiplier
import Mathlib.Analysis.Calculus.DSlope
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Topology.Order.ProjIcc

/-! Construction of the left integrating factor. The coefficient C(y) of
1/(y-1) is regular on the closed interval. Split off C(1) and use the
continuous divided difference for the remaining logarithmic derivative. -/
noncomputable section
namespace KdsAll.Left
open KdsAll.Right Set

set_option maxHeartbeats 1200000

theorem regular_factor {o : ℝ} (ho : 1 < o) {C : ℝ → ℝ} (hC : 0 < C 1)
    (hd : ∀ t ∈ Icc 1 o, DifferentiableAt ℝ C t) :
    ∃ f : ℝ → ℝ, Continuous f ∧ f 1 = 0 ∧ f o = 1 ∧
      ∀ t ∈ Ioc 1 o, 0 < f t ∧ HasDerivAt f (C t * f t / (t-1)) t := by
  have hc : ContinuousOn (dslope C 1) (Icc 1 o) := by
    intro t ht
    apply ContinuousAt.continuousWithinAt
    rcases eq_or_ne t 1 with rfl | h
    · exact continuousAt_dslope_same.mpr (hd _ ht)
    · exact (continuousAt_dslope_of_ne h).mpr (hd _ ht).continuousAt
  let g := IccExtend ho.le ((Icc 1 o).domRestrict (dslope C 1))
  have hg : Continuous g := continuous_IccExtend_iff.mpr (continuousOn_iff_continuous_domRestrict.mp hc)
  let F : ℝ → ℝ := fun t => ∫ y in o..t, g y
  have hF (t : ℝ) : HasDerivAt F (g t) t :=
    intervalIntegral.integral_hasDerivAt_right (hg.intervalIntegrable _ _)
      hg.aestronglyMeasurable.stronglyMeasurableAtFilter hg.continuousAt
  have hFc : Continuous F := continuous_iff_continuousAt.mpr fun t => (hF t).continuousAt
  have ho' := sub_pos.mpr ho
  have hoP := Real.rpow_pos_of_pos ho' (C 1)
  let f : ℝ → ℝ := fun t => (t-1)^(C 1) * Real.exp (F t) / (o-1)^(C 1)
  refine ⟨f, ?_, ?_, ?_, ?_⟩
  · have hp : Continuous (fun t : ℝ => (t-1)^(C 1)) :=
      (continuous_id'.sub continuous_const).rpow_const (fun _ => Or.inr hC.le)
    exact (hp.mul hFc.rexp).div_const _
  · simp [f,Real.zero_rpow hC.ne']
  · simp [f,F,hoP.ne']
  intro t ht
  have ht' := sub_pos.mpr ht.1
  refine ⟨div_pos (mul_pos (Real.rpow_pos_of_pos ht' _) (Real.exp_pos _)) hoP, ?_⟩
  have hs : g t = (C t-C 1)/(t-1) := by
    unfold g
    rw [IccExtend_of_mem _ _ (show t ∈ Icc 1 o from ⟨ht.1.le, ht.2⟩)]
    exact (dslope_of_ne C ht.1.ne').trans (slope_def_field C 1 t)
  have hp := ((hasDerivAt_id' t).sub_const 1).rpow_const (p := C 1) (Or.inl ht'.ne')
  convert (hp.mul (hF t).exp).div_const ((o-1)^(C 1)) using 1
  simp only [f, Real.rpow_sub_one ht'.ne', hs]
  field_simp
  ring

variable {o Z U B : ℝ}

theorem weight_regular (ho : 1 < o) (hc : o < Z) (hu : 0 ≤ U)
    (five : U/(2*o)+2*Z ≤ Right.V U B o) (t : ℝ) (ht : t ∈ Icc 1 o) :
    DifferentiableAt ℝ (b o Z U B) t := by
  have hh := h_positive ht.1 ht.2 hc ho
  have hv := v_positive ht.1 ht.2 hc hu five
  have h' := H_derivative o Z t
  have s' := (hasDerivAt_id' t).const_sub o
  have v' := V_derivative (show 0 < t from lt_of_lt_of_le zero_lt_one ht.1) U B
  have hd : 6*H o Z t + 5*(o-t)^2*V U B t ≠ 0 := by positivity
  exact ((((h'.const_mul 5).mul s').mul v').div
    ((h'.const_mul 6).add (((s'.pow 2).const_mul 5).mul v')) hd).differentiableAt

/-- The factor even has a differentiable extension across the comparison point,
with zero derivative there. -/
theorem factor_with_seam (ho : 1 < o) (hc : o < Z) (hu : 0 ≤ U)
    (five : U/(2*o)+2*Z ≤ Right.V U B o) :
    ∃ f, IntegratingFactor o Z U B f ∧ Continuous f ∧ HasDerivAt f 0 o := by
  let C := fun t => b o Z U B t/(t*(Z-t))
  have hC : 0 < C 1 :=
    div_pos (event_weight ho hc hu five).1
      (mul_pos zero_lt_one (sub_pos.mpr (ho.trans hc)))
  have hd (t : ℝ) (ht : t ∈ Icc 1 o) : DifferentiableAt ℝ C t := by
    have h := hasDerivAt_id' t
    have hp : 0 < t := lt_of_lt_of_le zero_lt_one ht.1
    have hz := sub_pos.mpr (lt_of_le_of_lt ht.2 hc)
    exact (weight_regular ho hc hu five t ht).div (h.mul (h.const_sub Z)).differentiableAt
      (show t*(Z-t) ≠ 0 by positivity)
  obtain ⟨f,hf,h1,h2,h3⟩ := regular_factor ho hC hd
  refine ⟨f, ⟨h1,h2,?_⟩,hf,?_⟩
  · intro t ht
    obtain ⟨hp,hq⟩ := h3 t ⟨ht.1,ht.2.le⟩
    refine ⟨hp,?_⟩
    convert hq using 1
    dsimp only [C, P]
    simp only [div_eq_mul_inv, mul_inv]
    ring
  · have hq := (h3 o ⟨ho,le_rfl⟩).2
    simpa [C,b,weight] using hq

theorem factor_exists (ho : 1 < o) (hc : o < Z) (hu : 0 ≤ U)
    (five : U/(2*o)+2*Z ≤ Right.V U B o) :
    ∃ f, IntegratingFactor o Z U B f ∧ ContinuousOn f (Set.Icc 1 o) := by
  obtain ⟨f,hf,hc',_⟩ := factor_with_seam ho hc hu five
  exact ⟨f,hf,hc'.continuousOn⟩

/-- With continuous divided jets at the horizon, neither the integrating factor
nor continuity of the current has to be imposed separately. -/
theorem matching_of_continuous {Q : ℝ} {a i c j : ℝ → ℝ}
    (ho : 1 < o) (hc : o < Z) (hu : 0 ≤ U) (five : U/(2*o)+2*Z ≤ Right.V U B o)
    (hq : 0 < Q) (hsol : ∀ t ∈ Ioo 1 o, SolvesAt o Z U B Q a i c j t)
    (ha : ContinuousOn a (Icc 1 o)) (hi : ContinuousOn i (Icc 1 o))
    (hcr : ContinuousOn c (Icc 1 o)) (hj : ContinuousOn j (Icc 1 o)) :
    0 ≤ a o*c o+i o*j o := by
  obtain ⟨f,hf,hfc⟩ := factor_exists ho hc hu five
  have hb : ContinuousOn (b o Z U B) (Icc 1 o) :=
    fun t ht => (weight_regular ho hc hu five t ht).continuousAt.continuousWithinAt
  have hv : ContinuousOn (V U B) (Icc 1 o) := fun t ht =>
    (V_derivative (lt_of_lt_of_le zero_lt_one ht.1) U B).continuousAt.continuousWithinAt
  apply matching ho hc hu five hq hf hsol
  unfold J P
  fun_prop

end KdsAll.Left
