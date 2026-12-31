import Receipt
open Set FiniteSpin
namespace Reduction
set_option maxHeartbeats 3000000
theorem finiteProblem (C R : ℝ → ℝ → ℝ)
    (e : ModePanels.OnPanels (fun a t => C a t + R a t) Receipt.rows)
    {a t : ℝ} (ha : a ∈ Icc (40/401:ℝ) (1580/6341)) (ht : t ∈ Icc 0 (Real.pi/2)) :
    2.768506 - R a t ≤ C a t ∧ 0.021496 - a^3 * R a t ≤ a^3 * C a t := by
  obtain ⟨p,q⟩ := Receipt.retained _ e ha ht
  constructor <;> linarith

theorem tenthToQuarter (C R : ℝ → ℝ → ℝ)
    (e : ModePanels.OnPanels (fun a t => C a t + R a t) Receipt.rows)
    (old : WindowPanels.Local C WindowPanels.strips)
    (a t : ℝ) (ha : a ∈ Icc (1/10:ℝ) (1/4)) (ht : t ∈ Icc 0 (Real.pi/2))
    (finiteLoss : a ≤ 1580/6341 → a^3 * R a t ≤ 0.021288) :
    0.013296 ≤ C a t ∧ 0.000013295 < a^3 * C a t := by
  have res : 0.013296 ≤ C a t := by
    rcases le_total a (1580/6341) with l | l
    · have h := (finiteProblem C R e ⟨Scale.throughTenth.le.trans ha.1,l⟩ ht).2
      have ap : 0 < a := by linarith [ha.1]
      have hcu := pow_le_pow_left₀ ap.le ha.2 3
      apply le_of_mul_le_mul_left _ (pow_pos ap 3)
      linarith [finiteLoss l]
    · have h := WindowPanels.bridge C old a ⟨l,ha.2.trans (by norm_num)⟩ t ht
      linarith
  exact ⟨res, Scale.chainScale ha.1 res⟩

theorem toExtremality (O C R : ℝ → ℝ → ℝ)
    (e : ModePanels.OnPanels (fun a t => C a t + R a t) Receipt.rows)
    (finiteLoss : ∀ a ∈ Icc (1/10:ℝ) (1580/6341), ∀ t ∈ Icc 0 (Real.pi/2),
        a^3 * R a t ≤ 0.021288)
    (fresh : WindowPanels.Local C WindowPanels.strips) (oldF : AdaptivePanels.Local C AdaptivePanels.strips)
    (oldE : BarrierPanels.Local C BarrierPanels.strips) (oldD : ModePanels.OnPanels C ModePanels.rows)
    (oldC : Inputs C LowPanels.rows) (old : Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows)
    (a : ℝ) (ha : a ∈ Ico (1/10:ℝ) 1) (t : ℝ) (ht : t ∈ Icc 0 (Real.pi/2)) :
    0.013296 ≤ C a t ∧ 0.000013295 < a^3*C a t := by
  rcases le_total a (1/4) with k|k
  · exact tenthToQuarter C R e fresh a t ⟨ha.1,k⟩ ht (fun h => finiteLoss a ⟨ha.1,h⟩ t ht)
  · have h := (WindowPanels.continuum O C fresh oldF oldE oldD oldC old raised a
        ⟨Scale.throughQuarter.le.trans k,ha.2⟩ t ht).2
    exact ⟨h, Scale.chainScale ha.1 h⟩
end Reduction
#print axioms Reduction.finiteProblem
#print axioms Reduction.tenthToQuarter
#print axioms Reduction.toExtremality
