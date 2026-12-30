module
public import Reduction.Reach

/-! Conditional arithmetic for the complete first and optional second
grids. The tally alone supplies no count or current witness. -/
@[expose] public section
namespace Reduction

open ModeBounds

def plannedHeight (extra : Bool) (l : ℕ) : ℕ :=
  if l = 0 then 83100 else if l = 1 then 130920 else if l = 2 then 69000 else
  if extra && decide (l ≤ 10) then 115455 else
  if l < 16 then 40485 else if l < 28 then 40890 else if l < 108 then 41220 else
  if l < 112 then 95547 else 0

def coveredRows (runs : Runs) (extra : Bool) : List (ℕ × Band) :=
  rows.filter (fun v ↦ rowCovered runs v.1 (plannedHeight extra v.1) v.2)

structure PlannedTests (P : ℕ → ℂ → Prop) (extra : Bool) : Prop where
  first : ∀ l, 2 ≤ l → l < 108 → First P l
  mono : ∀ b ∈ monoTiles, TileCovered P 0 b
  dip : ∀ b ∈ dipTiles, TileCovered P 1 b
  quad : ∀ b ∈ quadTiles.take 2, TileCovered P 2 b
  high : ∀ l, 108 ≤ l → l < 112 → ∀ b ∈ highTiles, TileCovered P l b
  second : extra = true → ∀ l, 3 ≤ l → l ≤ 10 → ∀ b ∈ secondTiles, TileCovered P l b

theorem PlannedTests.throughout {P : ℕ → ℂ → Prop} {r : ℂ} {extra : Bool}
    (T : PlannedTests P extra) (D : Prior P r) (l : ℕ) :
    Through P r l (plannedHeight extra l) := by
  unfold plannedHeight
  split
  · subst l
    exact D.mono_chain T.mono
  split
  · subst l
    exact D.dip_chain T.dip
  split
  · subst l
    have hb := D.through40485 (by decide) (by decide) (T.first 2 (by decide) (by decide))
    exact D.extend hb (bs := quadTiles.take 2) (by decide) T.quad
  split
  next h =>
    simp only [Bool.and_eq_true, decide_eq_true_eq] at h
    exact D.second_chain (by omega) h.2 (T.first l (by omega) (by omega))
      (T.second h.1 l (by omega) h.2)
  have ha : l ≠ 0 := by omega
  have hb : l ≠ 1 := by omega
  split
  next h => exact D.through40485 (by omega) h (T.first l (by omega) (by omega))
  next h16 =>
    split
    next h28 => exact D.through_first (T.first l) (by norm_num [height,ha,hb,h16,h28])
    next h28 =>
      split
      next h108 => exact D.through_first (T.first l) (by norm_num [height,ha,hb,h16,h28,h108])
      next h108 =>
        split
        next h112 => exact D.high_chain (by omega) (T.high l (by omega) h112)
        next h112 => exact D.through_first (T.first l) (by norm_num [height,ha,hb,h16,h28,h108])

theorem planned_row {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r) (D : Prior P r)
    (axial : AxialReduction A) {runs : Runs} (cert : ValidRuns P runs)
    {extra : Bool} (T : PlannedTests P extra) {l : ℕ} {b : Band}
    (hrow : (l,b) ∈ coveredRows runs extra) {s : ℂ} (hs : HalfPlane s)
    (hlo : (b.lo:ℝ) ≤ 1000*|s.im|) (hhi : 1000*|s.im| ≤ b.hi) :
    (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  have hok := (List.mem_filter.mp hrow).2
  refine ⟨⟨D.merge_row (b := b) cert (T.throughout D l) hok hs hlo hhi, ?_⟩,
    axial_exclusion axial l s hs⟩
  rintro ⟨rfl,rfl⟩
  exact existsMode

/- All numeric results here are exact counts of table entries selected
by the stated rule. The independent physical inputs are in planned_row. -/
set_option maxRecDepth 4096 in
theorem projected_counts :
    (coveredRows [(2,25),(9,20)] false).length = 131 ∧
    (coveredRows [(2,25),(9,20)] true).length = 139 := by
  decide

theorem two_runs {P : ℕ → ℂ → Prop} (low : ScaledCurrent P 2 25)
    (high : ScaledCurrent P 9 20) : ValidRuns P [(2,25),(9,20)] := by
  intro v hv
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hv
  rcases hv with rfl|rfl
  · exact ⟨by decide, by decide, low⟩
  exact ⟨by decide, by decide, high⟩

def strengthened (l n : ℕ) : Bool := meets 2 25 l n || meets 9 20 l n

set_option maxRecDepth 4096 in
theorem strengthened_counts :
    (rows.filter fun v ↦ strengthened v.1 v.2.lo).length = 18 ∧
    (rows.filter fun v ↦ !strengthened v.1 v.2.lo && strengthened v.1 v.2.hi).length = 45 ∧
    (rows.filter fun v ↦ !strengthened v.1 v.2.hi).length = 554 := by
  decide

/-- At threshold 25, only two, three, and four new tiles respectively
are needed after the first rectangles at degrees two to four. -/
theorem small_degrees {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (low : ScaledCurrent P 2 25)
    (grid : ∀ l, 2 ≤ l → l ≤ 4 → First P l)
    (two : ∀ b ∈ quadTiles.take 2, TileCovered P 2 b)
    (three : ∀ b ∈ secondTiles.take 3, TileCovered P 3 b)
    (four : ∀ b ∈ secondTiles, TileCovered P 4 b) :
    ∀ l, 2 ≤ l → l ≤ 4 → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  intro l hl hu
  have hh := D.through40485 hl (by omega) (grid l hl hu)
  have he : l = 2 ∨ l = 3 ∨ l = 4 := by omega
  rcases he with rfl|rfl|rfl
  · exact boosted_degree D axial low (n := 69000) (by decide)
      (D.extend hh (bs := quadTiles.take 2) (by decide) two)
  · exact boosted_degree D axial low (n := 96800) (by decide)
      (D.extend hh reach_check.2.2.2.2 three)
  exact degree_four D axial (grid 4 hl hu) four low (by decide)

end Reduction
