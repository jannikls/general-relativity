import Certificate
namespace Polar
noncomputable section
open Real Set FiniteSpin
set_option maxHeartbeats 1500000
/-- Provide the intermediate assumptions of the upper certificate rather than an upper-range sign. -/
theorem fromPanels (O C : Field) (h : Inputs C rows) (sym : EvenPoles C)
    (ul : Ultra.Inputs C Ultra.rows) (middle : Join.CapInputs C)
    (fresh : WindowPanels.Local C WindowPanels.strips) (oldF : AdaptivePanels.Local C AdaptivePanels.strips)
    (oldE : BarrierPanels.Local C BarrierPanels.strips) (oldD : ModePanels.OnPanels C ModePanels.rows)
    (oldC : FiniteSpin.Inputs C LowPanels.rows) (old : FiniteSpin.Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows) : Evidence C :=
  ⟨h,sym,ul,middle,Join.oldResult O C fresh oldF oldE oldD oldC old raised⟩
theorem uniformNeighborhood {C : Field} (ev : Evidence C) :
    ∃ δ > (0:ℝ), ∀ a ∈ Ioc (0:ℝ) δ, ∀ t ∈ caps, 127/10000 ≤ N C a t :=
  ⟨1/20,by norm_num,smallSpin ev.low ev.mirror⟩
theorem spherePositive {C : Field} (ev : Evidence C) {X : Type*} [TopologicalSpace X]
    (z : X → ℝ) (hz : Continuous z) (angle : X → ℝ) (hz' : ∀ p, cos (angle p) = z p)
    (ha : ∀ p, angle p ∈ Icc (0:ℝ) π) :
    IsOpen {p | cos (1/4) < |z p|} ∧
    ∀ a ∈ Ioo (0:ℝ) 1, ∀ p ∈ {p | cos (1/4) < |z p|}, 0 < C a (angle p) := by
  refine ⟨openDomain hz,?_⟩
  intro a h p k
  apply openPositive ev a h (ha p)
  rw [hz']; exact k
theorem northPole {C : Field} (ev : Evidence C) (a : ℝ) (ha : a ∈ Ioo (0:ℝ) 1) :
    0 < C a 0 := positive ev a ha 0 (Or.inl ⟨le_rfl,by norm_num⟩)
theorem southPole {C : Field} (ev : Evidence C) (a : ℝ) (ha : a ∈ Ioo (0:ℝ) 1) :
    0 < C a π := positive ev a ha π (Or.inr ⟨by linarith,le_rfl⟩)
theorem seamStrong {C : Field} (ev : Evidence C) (t : ℝ) (ht : t ∈ caps) :
    0.0357 ≤ N C (1/500) t := by
  have h := stronger ev.low ev.mirror (1/500) ⟨le_rfl,by norm_num⟩ t ht
  linarith
theorem positiveThroughout {C : Field} (ev : Evidence C) :
    ∀ a ∈ Ioo (0:ℝ) 1, ∀ t ∈ caps, 0.013296 ≤ C a t ∧ 0.000013295 < a^3*C a t :=
  allSpin ev
theorem equatorExcluded : π/2 ∉ caps := by
  rintro (h|h)
  · linarith [h.2,pi_gt_three]
  · linarith [h.1,pi_gt_three]
theorem interiorNotEmpty : cos (1/4) < |(1:ℝ)| := by
  rw [abs_one]
  calc cos (1/4) < cos 0 := Real.strictAntiOn_cos ⟨le_rfl,pi_pos.le⟩ ⟨by norm_num,by linarith [pi_gt_three]⟩ (by norm_num)
       _ = 1 := Real.cos_zero
theorem fullLength : (1/20:ℝ)+(1-1/20)=1 := by norm_num
def exactPay (r : Cell) (n : ℕ) : Prop :=
  909*(968*r.gain) ≥ 909000*r.loss + n
instance (r : Cell) (n : ℕ) : Decidable (exactPay r n) := by unfold exactPay; infer_instance

theorem freshAll : ∀ r ∈ rows, exactPay r 2255039928 := by decide
theorem freshUpper : ∀ r ∈ upperRows, exactPay r 4626351864 := by decide
theorem fineRow {C : Field} {r : Cell} {n : ℕ} {a t : ℝ} (hc : Charges C r a t)
    (h : exactPay r n) (ha : 0 < a) (hb : a ≤ 1/20) (ht : t ∈ caps) :
    (n:ℝ)/100000000000 ≤ N C a t := by
  obtain ⟨G,L,hg,hl,k⟩ := hc uniformTransmission
  have h' : (909:ℝ)*(968*r.gain) ≥ 909000*r.loss + n := by
    unfold exactPay at h; exact_mod_cast h
  have b : (n:ℝ)/100000000000 ≤ 909/1000*(968/1000*G-L) := by linarith
  have v : 0 ≤ 968/1000*G-L := by linarith [show (0:ℝ) ≤ n by positivity]
  exact b.trans ((mul_le_mul_of_nonneg_right (dividedWeight ha hb ht) v).trans k)
theorem sharpened {C : Field} (e : Polar.Inputs C rows) (sym : EvenPoles C)
    (a : ℝ) (ha : a ∈ Ioc (0:ℝ) (1/20)) (t : ℝ) (ht : t ∈ caps) :
    0.02255039928 ≤ N C a t ∧ (1/500 ≤ a → 0.04626351864 ≤ N C a t) := by
  have hp := ha.1
  have hb := ha.2
  obtain ⟨r,hr,h,k⟩ := cover a hp.le hb
  have step (n : ℕ) (u : exactPay r n) : (n:ℝ)/100000000000 ≤ N C a t := by
    apply reflectBound sym ⟨hp,by linarith⟩ _ t ht
    intro w hw
    exact fineRow (e r hr a hp h w hw) u hp hb (northInside hw)
  constructor
  · have := step _ (freshAll r hr)
    norm_num at this ⊢
    linarith
  · intro l
    have := step _ (freshUpper r (k l))
    norm_num at this ⊢
    linarith
end
end Polar
#print axioms Polar.fromPanels
#print axioms Polar.uniformNeighborhood
#print axioms Polar.spherePositive
#print axioms Polar.northPole
#print axioms Polar.southPole
#print axioms Polar.seamStrong
#print axioms Polar.positiveThroughout
#print axioms Polar.equatorExcluded
#print axioms Polar.interiorNotEmpty
#print axioms Polar.fullLength
#print axioms Polar.freshAll
#print axioms Polar.freshUpper
#print axioms Polar.fineRow
#print axioms Polar.sharpened
