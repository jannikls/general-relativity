module

public import Rotscc.Crossing

/-! A spin bound conditional on the small-spin strip exclusion and the
existence of a local branch of the same radiative problem. -/
@[expose] public section
noncomputable section
namespace Rotscc
open Set

def coupledWidth : ℝ := 1/10^1000

set_option exponentiation.threshold 4096 in
theorem width_dyadic : 1/2^3322 < coupledWidth ∧ coupledWidth < 1/2^3321 := by
  norm_num [coupledWidth]

theorem width_pos : 0 < coupledWidth := by unfold coupledWidth; positivity

def BelowHalf (Γ : ℝ → Set ℝ) : Set ℝ :=
  {a ∈ Icc 0 (87/200) | ∃ g ∈ Γ a, g / kappa a < 1/2}

theorem strip_lowerBound {Γ : ℝ → Set ℝ}
    (hstrip : ∀ a ∈ Icc 0 coupledWidth, ∀ g ∈ Γ a, G < g) :
    coupledWidth ∈ lowerBounds (BelowHalf Γ) := by
  rintro a ⟨ha,g,hg,he⟩
  by_contra! h
  have hh := div_lt_div_of_pos_right (hstrip a ⟨ha.1,h.le⟩ g hg) (kappa_pos a)
  linarith [ratio_uniform a]

theorem m2_bad_arbitrarily_close {Γ : ℝ → Set ℝ} {β : ℝ → ℝ} {a s δ : ℝ}
    (ha : a ∈ m2CrossSpin) (hc : β a ∈ m2CrossBeta) (hs : s ∈ m2Slope)
    (hd : HasDerivAt β s a) (hδ : 0 < δ)
    (hu : ∀ x ∈ Ioo a (a+δ), ∃ g ∈ Γ x, g / kappa x = β x) :
    ∀ b > a, ∃ x ∈ BelowHalf Γ, a < x ∧ x < b := by
  obtain ⟨ε,hε,_,h⟩ := m2_local_reversal hc hs hd
  unfold m2CrossSpin at ha
  obtain ⟨hl,hr⟩ := ha
  intro b hb
  obtain ⟨x,hx,hb'⟩ := exists_between (lt_min hb
    (lt_min (show a < 87/200 by linarith) (lt_min (lt_add_of_pos_right a hε)
      (lt_add_of_pos_right a hδ))))
  simp only [lt_min_iff] at hb'
  obtain ⟨h₁,h₂,h₃,h₄⟩ := hb'
  obtain ⟨g,hg,he⟩ := hu x ⟨hx,h₄⟩
  exact ⟨x, ⟨⟨by linarith,h₂.le⟩,g,hg,he.trans_lt (h x ⟨hx,h₃⟩)⟩,hx,h₁⟩

theorem coupled_infimum {Γ : ℝ → Set ℝ} {β : ℝ → ℝ} {a s δ : ℝ}
    (hstrip : ∀ x ∈ Icc 0 coupledWidth, ∀ g ∈ Γ x, G < g)
    (ha : a ∈ m2CrossSpin) (hc : β a ∈ m2CrossBeta) (hs : s ∈ m2Slope)
    (hd : HasDerivAt β s a) (hδ : 0 < δ)
    (hu : ∀ x ∈ Ioo a (a+δ), ∃ g ∈ Γ x, g / kappa x = β x) :
    (BelowHalf Γ).Nonempty ∧ coupledWidth ≤ sInf (BelowHalf Γ) ∧
    sInf (BelowHalf Γ) ≤ a ∧ a ≤ 3172461016129466905768733/10^25 := by
  have hb := m2_bad_arbitrarily_close ha hc hs hd hδ hu
  obtain ⟨x,hx,_⟩ := hb (a+1) (by linarith)
  have ne : (BelowHalf Γ).Nonempty := ⟨x,hx⟩
  have lb := strip_lowerBound hstrip
  refine ⟨ne,le_csInf ne (fun _ h => lb h),?_,ha.2⟩
  by_contra! h
  obtain ⟨t,ht,_,hle⟩ := hb _ h
  exact (not_lt.mpr (csInf_le ⟨_,lb⟩ ht)) hle

end Rotscc
