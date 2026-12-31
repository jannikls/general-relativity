"""Generate the Lean table from outward-rounded paired estimates."""
from pathlib import Path
import json
def render(entries):
    assert len(entries)==10 and all(n==g-d-h-o-t and n>=13296 and len(z)==7 for (l,r,g,d,h,o,t,n),z in entries)
    def row(x):return '⟨'+', '.join(map(str,x))+'⟩'
    table=',\n  '.join('⟨'+row(x)+',\n    ['+', '.join('('+str(g)+', '+str(h)+')' for g,h in z)+']⟩'for x,z in entries)
    margin=min(x[-1] for x,z in entries)
    return f'''import Comparison
open Set FiniteSpin
namespace Bridge
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def strips : List Strip := [
  {table}]

def rows := strips.map Strip.row

theorem zonesChecked : strips.all valid = true := by decide
theorem arithmetic : tiles {margin} 10800000 12000000 rows = true := by decide
theorem sizes : rows.length = 10 ∧ Previous.rows.length = 10 ∧ Middle.rows.length = 8 ∧
    cells.length = 8 ∧ HalfSpin.entire.length = 270 ∧ Endpoint.capRows.length = 4 ∧
    rows.length + Previous.rows.length + Middle.rows.length + cells.length +
    Endpoint.allRows.length = 310 := by decide

theorem chart : spin 12000000 = 12/37 := by norm_num [spin]
theorem bridge (C : ℝ → ℝ → ℝ) (h : Local C strips) :
    ∀ a ∈ Icc (12/37:ℝ) (135/377), ∀ θ ∈ Icc 0 (Real.pi/2),
      ({margin}:ℝ)/1000000 ≤ C a θ := by
  intro a ha θ ht
  apply uniform arithmetic (by decide) C
    (Previous.fromPanels C rows (localToPanels C zonesChecked h)) a _ (ha.2.trans (by norm_num)) θ ht
  rw [chart, Previous.chartLeft]
  exact ha

theorem length : (1:ℝ) - 12/37 = 25/37 := by norm_num
theorem extension : (135/377:ℝ) - 12/37 = 471/13949 := by norm_num
theorem crossing : (1/3:ℝ) - 12/37 = 1/111 ∧
    (1/3:ℝ) ∈ Ioo (3675/11117) (29100/87181) := by norm_num [mem_Ioo]

theorem third (C : ℝ → ℝ → ℝ) (h : Local C strips) :
    ∀ θ ∈ Icc 0 (Real.pi/2), ({margin}:ℝ)/1000000 ≤ C (1/3) θ :=
  bridge C h (1/3) (by norm_num [mem_Icc])

theorem closed :
    Icc (12/37:ℝ) (135/377) ∪ Icc (135/377:ℝ) (240/601) =
    Icc (12/37:ℝ) (240/601) := adjacent (by norm_num) (by norm_num)

theorem allDomains :
    Icc (12/37:ℝ) (135/377) ∪ Ico (135/377:ℝ) 1 =
    Ico (12/37:ℝ) 1 := by
  ext a
  simp only [mem_union,mem_Icc,mem_Ico]
  constructor
  · rintro (⟨l,r⟩|⟨l,r⟩) <;> constructor <;> linarith
  · rintro ⟨l,r⟩
    rcases le_total a (135/377) with h|h
    · exact Or.inl ⟨l,h⟩
    · exact Or.inr ⟨h,r⟩

theorem expanded :
    Icc (12/37:ℝ) (135/377) ∪
      (Icc (135/377:ℝ) (240/601) ∪
      ((Icc (240/601:ℝ) (2675/6037) ∪ Icc (2675/6037:ℝ) (1/2)) ∪
       (Icc (18700/37469:ℝ) (1300/1301) ∪ Ico (1300/1301:ℝ) 1))) =
    Ico (12/37:ℝ) 1 := by rw [Previous.expanded, allDomains]

theorem continuum (O C : ℝ → ℝ → ℝ)
    (fresh : Local C strips) (previous : Previous.OnPanels C Previous.rows)
    (middle : Inputs C Middle.rows) (old : Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows) :
    ∀ a ∈ Ico (12/37:ℝ) 1, ∀ θ ∈ Icc 0 (Real.pi/2),
      0 < (0.013296:ℝ) ∧ 0.013296 ≤ C a θ := by
  intro a ha θ ht
  rw [← allDomains] at ha
  rcases ha with h|h
  · exact ⟨by norm_num, le_trans (by norm_num) (bridge C fresh a h θ ht)⟩
  · exact Previous.continuum O C previous middle old raised a h θ ht

theorem allLatitudes (O C : ℝ → ℝ → ℝ)
    (fresh : Local C strips) (previous : Previous.OnPanels C Previous.rows)
    (middle : Inputs C Middle.rows) (old : Inputs C cells)
    (raised : Endpoint.DataOn O C Endpoint.allRows)
    (reflection : ∀ a ∈ Ico (12/37:ℝ) 1, ∀ θ ∈ Icc 0 Real.pi,
      C a θ = C a (Real.pi - θ)) :
    ∀ a ∈ Ico (12/37:ℝ) 1, ∀ θ ∈ Icc 0 Real.pi,
      0 < (0.013296:ℝ) ∧ 0.013296 ≤ C a θ := by
  intro a ha θ ht
  have pos := continuum O C fresh previous middle old raised a ha
  rcases le_total θ (Real.pi/2) with h|h
  · exact pos θ ⟨ht.1,h⟩
  · rw [reflection a ha θ ht]
    exact pos _ ⟨sub_nonneg.mpr ht.2, by linarith⟩

end Bridge
#print axioms Bridge.zonesChecked
#print axioms Bridge.arithmetic
#print axioms Bridge.sizes
#print axioms Bridge.chart
#print axioms Bridge.bridge
#print axioms Bridge.length
#print axioms Bridge.extension
#print axioms Bridge.crossing
#print axioms Bridge.third
#print axioms Bridge.closed
#print axioms Bridge.allDomains
#print axioms Bridge.expanded
#print axioms Bridge.continuum
#print axioms Bridge.allLatitudes
'''
if __name__=='__main__':Path('lean/Bridge.lean').write_text(render(json.loads(Path('data/ledger.json').read_text())))
