module
public import Charts.Base

/-! Generated from the contour geometry and parent cutoffs by table.py.
Each degree still requires its physical counts and current certificates. -/
@[expose] public section
namespace Charts

open ModeBounds Reduction

def newTiles (l : ℕ) : List Band :=
  if l = 11 then [⟨40485, 58485, 20126⟩, ⟨58485, 76485, 20126⟩, ⟨76485, 94485, 20126⟩, ⟨94485, 112485, 20126⟩, ⟨112485, 115455, 9480⟩, ⟨115455, 126381, 14157⟩] else
  if l = 12 then [⟨40485, 58485, 20126⟩, ⟨58485, 76485, 20126⟩, ⟨76485, 94485, 20126⟩, ⟨94485, 112485, 20126⟩, ⟨112485, 115455, 9480⟩, ⟨115455, 133455, 20126⟩, ⟨133455, 137390, 9825⟩] else
  if l = 13 then [⟨40485, 58485, 20126⟩, ⟨58485, 76485, 20126⟩, ⟨76485, 94485, 20126⟩, ⟨94485, 112485, 20126⟩, ⟨112485, 115455, 9480⟩, ⟨115455, 133455, 20126⟩, ⟨133455, 148399, 17446⟩] else
  if 14 ≤ l ∧ l ≤ 15 then [⟨40485, 58485, 20126⟩, ⟨58485, 76485, 20126⟩, ⟨76485, 94485, 20126⟩, ⟨94485, 112485, 20126⟩, ⟨112485, 115455, 9480⟩] else
  if 16 ≤ l ∧ l ≤ 20 then [⟨40890, 58890, 20126⟩, ⟨58890, 78150, 21260⟩, ⟨78150, 97410, 21260⟩, ⟨97410, 116670, 21260⟩] else
  if l = 21 then [⟨40890, 58890, 20126⟩, ⟨58890, 78150, 21260⟩, ⟨97410, 116670, 21260⟩] else
  if 22 ≤ l ∧ l ≤ 25 then [⟨40890, 58890, 20126⟩, ⟨58890, 78150, 21260⟩, ⟨78150, 97410, 21260⟩, ⟨97410, 116670, 21260⟩] else
  if l = 26 then [⟨40890, 58890, 20126⟩, ⟨78150, 97410, 21260⟩, ⟨97410, 116670, 21260⟩] else
  if l = 27 then [⟨40890, 58890, 20126⟩, ⟨58890, 78150, 21260⟩, ⟨78150, 97410, 21260⟩, ⟨97410, 116670, 21260⟩] else
  if 28 ≤ l ∧ l ≤ 29 then [⟨41220, 59220, 20126⟩, ⟨59220, 78700, 21460⟩, ⟨78700, 98180, 21460⟩] else
  if l = 30 then [⟨41220, 59220, 20126⟩, ⟨59220, 78700, 21460⟩, ⟨78700, 98180, 21460⟩, ⟨98180, 117660, 21460⟩] else
  if l = 31 then [⟨41220, 59220, 20126⟩, ⟨59220, 78700, 21460⟩] else
  if 32 ≤ l ∧ l ≤ 34 then [⟨41220, 59220, 20126⟩] else
  if l = 35 then [⟨41220, 59220, 20126⟩, ⟨59220, 78700, 21460⟩] else
  if l = 36 then [⟨41220, 59220, 20126⟩] else
  if l = 37 then [⟨41220, 59220, 20126⟩, ⟨59220, 78700, 21460⟩] else
  if l = 38 then [⟨41220, 59220, 20126⟩] else
  if 40 ≤ l ∧ l ≤ 94 then [⟨41220, 59220, 20126⟩] else
  if 96 ≤ l ∧ l ≤ 107 then [⟨41220, 59220, 20126⟩] else
  if 112 ≤ l ∧ l ≤ 117 then [⟨46149, 64149, 20126⟩] else
  []

def ceiling (l : ℕ) : ℕ :=
  if l = 0 then 83100 else
  if l = 1 then 130920 else
  if l = 2 then 69000 else
  if 3 ≤ l ∧ l ≤ 10 then 115455 else
  if l = 11 then 126381 else
  if l = 12 then 137390 else
  if l = 13 then 148399 else
  if 14 ≤ l ∧ l ≤ 15 then 115455 else
  if 16 ≤ l ∧ l ≤ 20 then 116670 else
  if l = 21 then 78150 else
  if 22 ≤ l ∧ l ≤ 25 then 116670 else
  if l = 26 then 58890 else
  if l = 27 then 116670 else
  if 28 ≤ l ∧ l ≤ 29 then 98180 else
  if l = 30 then 117660 else
  if l = 31 then 78700 else
  if 32 ≤ l ∧ l ≤ 34 then 59220 else
  if l = 35 then 78700 else
  if l = 36 then 59220 else
  if l = 37 then 78700 else
  if l = 38 then 59220 else
  if l = 39 then 41220 else
  if 40 ≤ l ∧ l ≤ 94 then 59220 else
  if l = 95 then 41220 else
  if 96 ≤ l ∧ l ≤ 107 then 59220 else
  if 108 ≤ l ∧ l ≤ 111 then 95547 else
  if 112 ≤ l ∧ l ≤ 117 then 64149 else
  if 118 ≤ l ∧ l ≤ 123 then 64387 else
  if 124 ≤ l ∧ l ≤ 131 then 85538 else
  if 132 ≤ l ∧ l ≤ 139 then 113652 else
  if 140 ≤ l ∧ l ≤ 149 then 144726 else
  if 150 ≤ l ∧ l ≤ 161 then 189791 else
  if 162 ≤ l ∧ l ≤ 169 then 249841 else
  if 170 ≤ l ∧ l ≤ 179 then 309872 else
  if 180 ≤ l ∧ l ≤ 193 then 399900 else
  0

def cutoff (l : ℕ) : ℕ × ℕ :=
  if 2 ≤ l ∧ l ≤ 4 then (25,1) else
  if 5 ≤ l ∧ l ≤ 6 then (89,5) else
  if 7 ≤ l ∧ l ≤ 8 then (68,5) else
  if 9 ≤ l ∧ l ≤ 11 then (11,1) else
  if 12 ≤ l ∧ l ≤ 15 then (6,1) else
  if 16 ≤ l ∧ l ≤ 24 then (9,2) else
  if 25 ≤ l ∧ l ≤ 28 then (4,1) else
  if 29 ≤ l ∧ l ≤ 34 then (37,10) else
  if 35 ≤ l ∧ l ≤ 85 then (4,1) else
  if 86 ≤ l ∧ l ≤ 102 then (27,8) else
  if 103 ≤ l ∧ l ≤ 106 then (13,4) else
  if l = 107 then (129,40) else
  if 108 ≤ l ∧ l ≤ 117 then (13,4) else
  if 118 ≤ l ∧ l ≤ 139 then (27,8) else
  if 140 ≤ l ∧ l ≤ 142 then (3,1) else
  if 143 ≤ l ∧ l ≤ 193 then (27,8) else
  (0,1)

def stripEdge : ℕ := 41220
def finalDegree : ℕ := 20

def hit (l n : ℕ) : Bool := ratioMeets l (cutoff l).1 (cutoff l).2 n

def chain (l : ℕ) := (newTiles l).filter (fun b ↦ decide (b.hi ≤ ceiling l))

def fullDegrees := (List.range 194).filter (fun l ↦ hit l (ceiling l))

def tag (v : ℕ × Band) : ℕ :=
  if hit v.1 v.2.lo then 0 else
  if v.2.hi ≤ ceiling v.1 then 1 else
  if hit v.1 (ceiling v.1) then 2 else
  if hit v.1 v.2.hi || decide (v.2.lo < ceiling v.1) then 3 else 4

def selected (k : ℕ) := rows.filter fun v ↦ tag v == k
def closedRows := rows.filter fun v ↦ decide (tag v < 3)
def openRows := rows.filter fun v ↦ decide (3 ≤ tag v)

set_option maxRecDepth 8192 in
theorem grid_check :
    (∀ i : Fin 194, linked (ceiling i.val) (anchor i.val) (chain i.val) = true ∧
      (newTiles i.val).all Band.valid = true) ∧
    ((List.range 194).map (fun i ↦ (newTiles i).length)).sum = 170 ∧
    ((List.range 194).map (fun i ↦ (chain i).length)).sum = 167 := by
  decide

set_option maxRecDepth 8192 in
theorem full_check : fullDegrees = [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22, 23, 24, 25, 27, 30] := by
  decide

set_option maxRecDepth 8192 in
theorem overlap_check :
    40485 < stripEdge ∧ 11 ≤ finalDegree ∧ finalDegree < 194 ∧
    (∀ i : Fin 194, stripEdge ≤ ceiling i.val ∨ hit i.val (ceiling i.val) = true) ∧
    ∀ i : Fin 194, 2 ≤ i.val → i.val ≤ finalDegree → hit i.val (ceiling i.val) = true := by
  decide

set_option maxRecDepth 8192 in
theorem parent_check :
    (selected 0).length = 192 ∧ (selected 1).length = 136 ∧ (selected 2).length = 2 ∧
    (selected 3).length = 247 ∧ (selected 4).length = 40 ∧
    closedRows.length = 330 ∧ openRows.length = 287 := by
  decide

end Charts
