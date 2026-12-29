import Joint.Data
noncomputable section
namespace QG
open MeasureTheory Set Real
set_option linter.concreteInstances false
set_option maxHeartbeats 1500000

variable [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N : ℕ}

theorem Joint.traceBounds (H : Joint μ q h w N) {S T : ℝ}
    (tr : TraceData μ S T) : S ≤ T/4 ∧ |h| *S ≤ T/8 := by
  obtain ⟨p,hp⟩ := H.sector
  obtain ⟨σ,hσ,hσ'⟩ := H.sign
  have hh := projected_sign hσ hp H.one hσ'
  have step (b : Bool) (x : Atom) (hx : Admiss x) : branch b 1 x ≤ branch b 2 x := by
    have hu := (one_le_inv₀ hx.2.1).mpr hx.2.2
    unfold branch
    split
    · simpa only [pow_one] using pow_le_pow_right₀ hu (by decide : 1 ≤ 2)
    · exact le_rfl
  have ha := integral_mono_ae tr.invA₁ tr.invA (H.support.mono fun a h => step false a h)
  have hb := integral_mono_ae tr.invB₁ tr.invB (H.support.mono fun a h => step true a h)
  have h₁ : 1-p ≤ ∫ a, branch false 1 a ∂μ := by
    rw [← (H.one.sub hp).value]
    apply integral_mono_ae (H.one.sub hp).integrable tr.invA₁
    filter_upwards [H.support] with a h
    cases e : a.B <;> simp [mass,inB,branch,e,(one_le_inv₀ h.2.1).mpr h.2.2]
  have h₂ : p ≤ ∫ a, branch true 1 a ∂μ := by
    rw [← hp.value]
    apply integral_mono_ae hp.integrable tr.invB₁
    filter_upwards [H.support] with a h
    cases e : a.B <;> simp [inB,branch,e,(one_le_inv₀ h.2.1).mpr h.2.2]
  have hz : 1 ≤ (∫ a, branch false 2 a ∂μ) + ∫ a, branch true 2 a ∂μ := by
    linarith only [ha,hb,h₁,h₂]
  have ht : 2*|h| ≤ (∫ a, branch false 2 a ∂μ) + ∫ a, branch true 2 a ∂μ := by
    linarith only [hh,ha,hb,h₁,tr.balance]
  rw [← tr.trace]
  constructor
  · linarith only [mul_le_mul_of_nonneg_left hz tr.quartic.le]
  · linarith only [mul_le_mul_of_nonneg_left ht tr.quartic.le]
end QG
