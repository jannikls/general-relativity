module
public import Reduction.Classification

/-! Exact bookkeeping for the proposed angular-frequency cutoff. -/
@[expose] public section
namespace Reduction

open ModeBounds

def rows : List (ℕ × Band) :=
  plan.flatMap fun g ↦ (List.range' g.first (g.stop-g.first)).flatMap fun l ↦
    g.bands.map (Prod.mk l)

def beyond (l n : ℕ) : Bool := decide (2 ≤ l ∧ 1600000000*l*(l+1) ≤ n^2)

set_option maxRecDepth 4096 in
theorem cut_counts : rows.length = 617 ∧
    (rows.filter fun v ↦ beyond v.1 v.2.lo).length = 8 ∧
    (rows.filter fun v ↦ !beyond v.1 v.2.lo && beyond v.1 v.2.hi).length = 22 ∧
    (rows.filter fun v ↦ !beyond v.1 v.2.hi).length = 587 := by
  decide

theorem beyond_iff {l n : ℕ} : beyond l n = true ↔ 2 ≤ l ∧ 40000 * L l ≤ n := by
  simp only [beyond, decide_eq_true_eq]
  have hsq : (40000 * L l)^2 = (1600000000:ℝ)*l*(l+1) := by
    unfold L
    rw [mul_pow, Real.sq_sqrt (by positivity)]
    ring
  refine and_congr_right fun _ ↦ ?_
  conv_rhs => rw [← sq_le_sq₀ (by unfold L; positivity) (by positivity), hsq]
  norm_cast

theorem lower_high {l : ℕ} {b : Band} (h : beyond l b.lo = true) {s : ℂ}
    (hlo : (b.lo:ℝ) ≤ 1000*s.im) : High l s := by
  obtain ⟨hl,hh⟩ := beyond_iff.mp h
  exact ⟨hl, by linarith⟩

theorem upper_low {l : ℕ} {b : Band} (h : beyond l b.hi = false) {s : ℂ}
    (hhi : 1000*s.im ≤ b.hi) : ¬ High l s := by
  rintro ⟨hl,hh⟩
  have he : beyond l b.hi = true := beyond_iff.mpr ⟨hl, by linarith⟩
  simp [h] at he

theorem whole_row_exclusion {P : ℕ → ℂ → Prop} (curr : UniformCurrent P)
    {l : ℕ} {b : Band} (h : beyond l b.lo = true) {s : ℂ}
    (hs : HalfPlane s) (hr : s.re ≤ 8.9) (hlo : (b.lo:ℝ) ≤ 1000*s.im) :
    ¬ P l s := by
  have hk := lower_high (b := b) h hlo
  obtain ⟨a,b,c,d⟩ := parameters hk
  exact fun hp ↦ no_current (curr l s hs hr hk.1 a b c d hp)

end Reduction
