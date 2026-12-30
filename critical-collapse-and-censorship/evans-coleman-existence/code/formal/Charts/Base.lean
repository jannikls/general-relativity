module
public import Charts.Eleven

/-! Initial heights for radiative and exceptional degrees. At degrees
above the Reduction grid, the modulus caps reach the first parent edge. -/
@[expose] public section
namespace Charts

open ModeBounds Reduction

def anchor (l : ℕ) : ℕ :=
  if l < 112 then plannedHeight true l else
  if l < 118 then 46149 else if l < 124 then 64387 else if l < 132 then 85538 else
  if l < 140 then 113652 else if l < 150 then 144726 else if l < 162 then 189791 else
  if l < 170 then 249841 else if l < 180 then 309872 else 399900

def grants (l : ℕ) (g : Family) : Bool :=
  decide (g.first ≤ l ∧ 0 < g.cap ∧ (anchor l)^2+8900^2 ≤ (1000*g.cap)^2)

set_option maxRecDepth 4096 in
theorem cap_check :
    ∀ i : Fin 194, 112 ≤ i.val → plan.any (grants i.val) = true := by
  decide

theorem anchored {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (T : PlannedTests P true) {l : ℕ} (hl : l < 194) : Through P r l (anchor l) := by
  rcases lt_or_ge l 112 with h|h
  · rw [anchor, ite_eq_left h]
    exact T.throughout D l
  obtain ⟨g,hg,hc⟩ := List.any_eq_true.mp (cap_check ⟨l,hl⟩ h)
  simp only [grants, decide_eq_true_eq] at hc
  intro s hs hi hp
  rcases le_or_gt 8.9 s.re with hr|hr
  · exact False.elim (gauge_iff.mp (D.strip.growth l s hr) hp)
  exact False.elim (gauge_iff.mp (D.caps g hg hc.2.1 l s hs hc.1
    (through_modulus hc.2.2 hs hr hi)) hp)

end Charts
