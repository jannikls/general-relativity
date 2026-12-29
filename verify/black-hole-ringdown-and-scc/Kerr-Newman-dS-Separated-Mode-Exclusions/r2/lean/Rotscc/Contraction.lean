module

public import Rotscc.Export
public import Mathlib.Topology.MetricSpace.Contracting

/-! A validated shooting map on a closed ball. The Lipschitz bound and
center displacement must come from the analytic and interval argument. -/
@[expose] public section
noncomputable section
namespace Rotscc
open Metric NNReal

theorem local_contraction {E : Type*} [MetricSpace E] [CompleteSpace E]
    (T : E → E) (c : E) (ρ : ℝ) (hρ : 0 < ρ)
    (hT : ∀ x ∈ closedBall c ρ, ∀ y ∈ closedBall c ρ, dist (T x) (T y) ≤ dist x y / 4)
    (hc : dist (T c) c ≤ ρ/2) : ∃! x, x ∈ closedBall c ρ ∧ T x = x := by
  have hcm : c ∈ closedBall c ρ := mem_closedBall_self hρ.le
  have hm : Set.MapsTo T (closedBall c ρ) (closedBall c ρ) := by
    intro x hx
    apply mem_closedBall.mpr
    linarith [dist_triangle (T x) (T c) c, hT x hx c hcm, mem_closedBall.mp hx]
  let F : closedBall c ρ → closedBall c ρ := fun x => ⟨T x.val,hm x.property⟩
  have hF : ContractingWith (⟨1/4,by norm_num⟩ : ℝ≥0) F := by
    constructor
    · change (1/4:ℝ) < 1
      norm_num
    · apply LipschitzWith.of_dist_le_mul
      intro x y
      change dist (T x.val) (T y.val) ≤ (1/4:ℝ) * dist x.val y.val
      linarith [hT x.val x.property y.val y.property]
  let _ : Nonempty (closedBall c ρ) := ⟨⟨c,hcm⟩⟩
  let _ : CompleteSpace (closedBall c ρ) := isClosed_closedBall.completeSpace_coe
  let z := ContractingWith.fixedPoint F hF
  refine ⟨z.val, ⟨z.property,congrArg Subtype.val hF.fixedPoint_isFixedPt⟩, ?_⟩
  rintro x ⟨hx,he⟩
  exact congrArg Subtype.val (hF.fixedPoint_unique
    (show Function.IsFixedPt F ⟨x,hx⟩ from Subtype.ext he))

theorem m2_contraction {E : Type*} [MetricSpace E] [CompleteSpace E]
    (T : E → E) (c : E) (ρ : ℝ) (hρ : 0 < ρ)
    (hT : ∀ x ∈ closedBall c ρ, ∀ y ∈ closedBall c ρ, dist (T x) (T y) ≤ m2MaxQ * dist x y)
    (hc : dist (T c) c ≤ m2MaxR * ρ) : ∃! x, x ∈ closedBall c ρ ∧ T x = x := by
  apply local_contraction T c ρ hρ
  · intro x hx y hy
    linarith [hT x hx y hy, mul_le_mul_of_nonneg_right m2_transport_budget.1.le
      (dist_nonneg : 0 ≤ dist x y)]
  · linarith [mul_le_mul_of_nonneg_right m2_transport_budget.2.le hρ.le]

end Rotscc
