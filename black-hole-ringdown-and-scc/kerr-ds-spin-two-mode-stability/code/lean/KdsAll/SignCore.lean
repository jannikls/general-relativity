import KdsAll.BendExistence
import KdsAll.ChartsAndAngular
import KdsAll.Deformation

/-! Composition of the left and right sign proofs over the full real deformation. -/
noncomputable section
namespace KdsAll.Geometry
open KdsAll.Right

variable {x c Ω m τ L₀ k₁ k₂ : ℝ}

theorem physicalV_eq {ω p L y : ℝ} :
    physicalV x c ω p L y = V (U x c ω p) (n x c*L+Z x c+1) y := by
  unfold physicalV V
  ring

theorem bendMin_eq {ω p L : ℝ} :
    bendMin x c ω p L = bmin (Z x c) (U x c ω p) (n x c*L+Z x c+1)
      (A x c ω p) (Q x c ω p) := by
  rw [bendMin, physicalV_eq, bmin]

theorem Seven_scale {v : ℝ} (ht : 0 < τ)
    (hs : Seven (o x c Ω m) (Z x c) (U x c Ω m) (Q x c Ω m) v) :
    Seven (o x c (τ*Ω) (τ*m)) (Z x c) (U x c (τ*Ω) (τ*m)) (Q x c (τ*Ω) (τ*m)) v := by
  rw [o_scale ht]
  refine ⟨hs.short, hs.small, hs.slope, ?_⟩
  rw [gamma, gamma_scale ht]
  exact hs.barrier

namespace Window
variable (w : Window x c Ω m)
include w

/-- At each positive deformation parameter a straight or strictly bent
comparison is possible. In the bent branch (7) uses the same bend as at τ=1. -/
theorem deformed_seven (hm : m = 1 ∨ 2 ≤ m)
    (hL₀ : 5-α x c ≤ L₀)
    (hL : Charts.lower m (m*(a x c*Ω/m)) (α x c) ≤ angular x c L₀ k₁ k₂ 1 Ω)
    (ht : 0 < τ) (ht' : τ ≤ 1) :
    let ω := τ*Ω
    let p := τ*m
    let b := n x c*angular x c L₀ k₁ k₂ τ ω+Z x c+1
    0 < V (U x c ω p) b (Z x c) ∨ ∃ v, 0 ≤ v ∧
      bmin (Z x c) (U x c ω p) b (A x c ω p) (Q x c ω p) < v ∧
      Seven (o x c ω p) (Z x c) (U x c ω p) (Q x c ω p) v := by
  dsimp only
  rcases le_or_gt (V (U x c Ω m) (n x c*angular x c L₀ k₁ k₂ 1 Ω+Z x c+1) (Z x c)) 0 with hv | hv
  · obtain ⟨v,hb,hs⟩ := w.bend_exists hm hL hv
    have hmin := w.bend_deform (k₁ := k₁) (k₂ := k₂) ht ht' hL₀
    rw [bendMin_eq, bendMin_eq] at hmin
    have hv0 : 0 ≤ v := le_trans
      (div_nonneg (neg_nonneg.mpr hv) (mul_nonneg (mul_nonneg (by norm_num) w.A_pos.le)
        w.Q_pos.le)) hb.le
    exact Or.inr ⟨v,hv0,lt_of_le_of_lt hmin hb,Seven_scale ht hs⟩
  · rw [← physicalV_eq] at hv
    rw [← physicalV_eq]
    exact Or.inl (w.plain_deform ht ht' hL₀ hv)

/-- Equations (5) and (7) together supply the two current hypotheses.
The only angular inputs here are the zero-frequency bound and (8) on
the same normalized form vector. -/
theorem deformed_signs (hm : m = 1 ∨ 2 ≤ m)
    (hL₀ : 5-α x c ≤ L₀)
    (hL : Charts.lower m (m*(a x c*Ω/m)) (α x c) ≤ angular x c L₀ k₁ k₂ 1 Ω)
    (ht : 0 < τ) (ht' : τ ≤ 1) :
    let ω := τ*Ω
    let p := τ*m
    let b := n x c*angular x c L₀ k₁ k₂ τ ω+Z x c+1
    U x c ω p/(2*o x c ω p)+2*Z x c ≤ V (U x c ω p) b (o x c ω p) ∧
    ∃ k, Allowed (o x c ω p) (Z x c) (U x c ω p) (Q x c ω p) k ∧
      0 < VStar (o x c ω p) (Z x c) (U x c ω p) b (Q x c ω p) k (Z x c) := by
  dsimp only
  constructor
  · have hf := Charts.five w hm hL
    rw [← physicalV_eq] at hf
    rw [← physicalV_eq]
    exact w.left_deform ht ht' hL₀ hf.le
  · have wt := w.scale ht
    rcases w.deformed_seven hm hL₀ hL ht ht' with hv | ⟨v,hv0,hb,hs⟩
    · exact ⟨0,Or.inl ⟨rfl,wt.U_pos.le⟩,by simpa [VStar] using hv⟩
    · have hA : Q x c (τ*Ω) (τ*m)*(Z x c-o x c (τ*Ω) (τ*m)) =
          Z x c*(Z x c-1)*A x c (τ*Ω) (τ*m) := by
        rw [← wt.q_linear]
        ring
      exact ⟨_,bend_allowed wt.o_bounds.2 hv0 hs,
        horizon_positive wt.o_bounds.1 wt.o_bounds.2 wt.Q_pos hA hb⟩

end Window
end KdsAll.Geometry
