module

public import Rotscc.Export
public import Rotscc.Gravity
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Analysis.Calculus.Deriv.Slope
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.LinearCombination

/-! The crossing-spin column is calculated holding the frequency imaginary
part at −κ/2. This changes the column by −iκ'/2 times the frequency column. -/
@[expose] public section
noncomputable section
namespace Rotscc
open Set Filter Topology

def wedge (v w : ℂ × ℂ) : ℂ := v.1 * w.2 - v.2 * w.1

theorem crossing_wedge {u v w : ℂ × ℂ} {ω' l' : ℂ} {κ' : ℝ} (hd : wedge u w ≠ 0)
    (h₁ : u.1*(ω' + Complex.I * κ'/2) + v.1 + w.1*l' = 0)
    (h₂ : u.2*(ω' + Complex.I * κ'/2) + v.2 + w.2*l' = 0) :
    wedge v w / wedge u w = -(ω' + Complex.I * κ'/2) := by
  rw [div_eq_iff hd]
  unfold wedge
  linear_combination w.2 * h₁ - w.1 * h₂

theorem beta_deriv {u v w : ℂ × ℂ} {ω' l' : ℂ} {a κ' : ℝ} {Y K : ℝ → ℝ}
    (hd : wedge u w ≠ 0)
    (h₁ : u.1*(ω' + Complex.I * κ'/2) + v.1 + w.1*l' = 0)
    (h₂ : u.2*(ω' + Complex.I * κ'/2) + v.2 + w.2*l' = 0)
    (hY : HasDerivAt Y ω'.im a) (hK : HasDerivAt K κ' a)
    (he : Y a = -K a/2) (hk : 0 < K a) :
    HasDerivAt (fun x => -Y x / K x) ((wedge v w / wedge u w).im / K a) a := by
  rw [crossing_wedge hd h₁ h₂]
  convert hY.neg.div hK hk.ne' using 1
  simp [he]
  field_simp
  ring

theorem spin_order {a p : ℝ} (hc : a ∈ m2CrossSpin) (ho : p ∈ m2PhotoSpin) :
    0.31 < a ∧ a < 0.32 ∧ a < p ∧ p < 87/200 ∧
    0.11715605156 < p-a ∧ p-a < 0.11715605158 := by
  unfold m2CrossSpin at hc
  unfold m2PhotoSpin at ho
  obtain ⟨hl,hu⟩ := hc
  obtain ⟨pl,pu⟩ := ho
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith, by linarith⟩

theorem photo_mode_index {β : ℝ} (h : β ∈ m2PhotoBeta) :
    0.482208426435905972238979 < β ∧ β < 0.482208426435905972238980 ∧ β < 1/2 := by
  unfold m2PhotoBeta at h
  obtain ⟨hl,hu⟩ := h
  exact ⟨by linarith, by linarith, by linarith⟩

theorem photo_mode_upper {Γ : Set ℝ} {p g : ℝ} (hb : BddBelow Γ)
    (hg : g ∈ Γ) (he : g / kappa p ∈ m2PhotoBeta) :
    sInf Γ / kappa p < 1/2 :=
  (div_le_div_of_nonneg_right (csInf_le hb hg) (kappa_pos p).le).trans_lt
    (photo_mode_index he).2.2

theorem m2_slope_sign {s : ℝ} (hs : s ∈ m2Slope) :
    -2.35654 < s ∧ s < -2.35508 := by
  unfold m2Slope at hs
  obtain ⟨hl,hu⟩ := hs
  constructor <;> linarith

theorem m2_crossing_eq {x : ℝ} (hx : x ∈ m2CrossBeta) : x = 1/2 := by
  unfold m2CrossBeta at hx
  obtain ⟨hl,hu⟩ := hx
  linarith

/-- A derivative at a single point suffices for the one-sided signs.
No monotonicity on a whole interval is inferred. -/
theorem m2_local_reversal {β : ℝ → ℝ} {a s : ℝ}
    (hc : β a ∈ m2CrossBeta) (hs : s ∈ m2Slope) (hd : HasDerivAt β s a) :
    ∃ ε > 0, (∀ x ∈ Ioo (a-ε) a, 1/2 < β x) ∧ (∀ x ∈ Ioo a (a+ε), β x < 1/2) := by
  have hn : s < 0 := (m2_slope_sign hs).2.trans (by norm_num)
  have he := (hasDerivAt_iff_tendsto_slope.mp hd).eventually (gt_mem_nhds hn)
  obtain ⟨ε,hε,h⟩ := Metric.eventually_nhds_iff.mp (eventually_nhdsWithin_iff.mp he)
  have hq : ∀ x : ℝ, |x-a| < ε → x ≠ a → (β x - 1/2)/(x-a) < 0 := by
    intro x hε' hne
    have hh := h (show dist x a < ε by rwa [Real.dist_eq]) hne
    rwa [slope_def_field, m2_crossing_eq hc] at hh
  refine ⟨ε,hε,?_,?_⟩
  · rintro x ⟨hl,hu⟩
    have ht := hq x (abs_lt.mpr ⟨by linarith, by linarith⟩) hu.ne
    linarith [(div_lt_iff_of_neg (sub_neg.mpr hu)).mp ht]
  · rintro x ⟨hl,hu⟩
    have ht := hq x (abs_lt.mpr ⟨by linarith, by linarith⟩) hl.ne'
    linarith [(div_lt_iff₀ (sub_pos.mpr hl)).mp ht]

theorem scalar_crossing_order {p a₂ a₃ a₄ : ℝ} (hp : p ∈ m2PhotoSpin)
    (h₂ : a₂ ∈ scalarSpin2) (h₃ : a₃ ∈ scalarSpin3) (h₄ : a₄ ∈ scalarSpin4) :
    p < 87/200 ∧ 87/200 < a₄ ∧ a₄ < a₃ ∧ a₃ < a₂ := by
  exact ⟨by linarith [hp.2], by linarith [h₄.1],
    by linarith [h₄.2,h₃.1], by linarith [h₃.2,h₂.1]⟩

end Rotscc
