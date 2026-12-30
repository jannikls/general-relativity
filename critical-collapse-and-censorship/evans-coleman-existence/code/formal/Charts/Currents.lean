module
public import Charts.Schedule

/-! Specialization of the interval joining rule to the paired runs. -/
@[expose] public section
namespace Charts

open ModeBounds Reduction

structure Angular (P : ℕ → ℂ → Prop) : Prop where
  old : RatioInputs P
  added : ∀ v ∈ schedule, v.Accepted P

theorem Angular.current {P : ℕ → ℂ → Prop} (R : Angular P)
    {l : ℕ} (hl : 2 ≤ l) (hu : l < 194) : RationalCurrent P l (cutoff l).1 (cutoff l).2 :=
  reduce_ratio (current_check ⟨l,hu⟩ hl) (compose_valid (z := profile l) (R.old.current hl) R.added)

theorem Angular.below {P : ℕ → ℂ → Prop} {r : ℂ} (R : Angular P) (D : Prior P r)
    {l n : ℕ} (hu : l < 194) (h : hit l n = true) {s : ℂ} (hs : HalfPlane s) (hp : P l s) :
    1000*|s.im| < n := by
  obtain ⟨hl,ha,hb,hc⟩ := ratio_meets_iff.mp h
  have ht := D.rational_cut (R.current hl hu) hl ha hb hs hp
  have hq : (0:ℝ) < (cutoff l).2 := by exact_mod_cast hb
  apply (mul_lt_mul_iff_left₀ hq).mp
  nlinarith only [ht,hc]

end Charts
