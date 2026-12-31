import BarrierPanels
open Set FiniteSpin
namespace BarrierPanels
set_option maxHeartbeats 3000000

def crossingRow : Row := rows[2]'(by decide)

theorem crossingTile :
    tiles 1867073 11640000 11760000 [crossingRow] = true := by decide

theorem crossingFloor (C : ℝ → ℝ → ℝ) (h : Local C strips) :
    ∀ a ∈ Icc (3675/11117:ℝ) (29100/87181), ∀ θ ∈ Icc 0 (Real.pi/2),
      (1867073:ℝ)/1000000 ≤ C a θ := by
  intro a ha θ ht
  have he : Inputs C [crossingRow] := by
    intro i hi
    have e : i = crossingRow := List.mem_singleton.mp hi
    subst i
    exact ModePanels.fromPanels C rows (localToPanels C zonesChecked h) crossingRow
      (List.getElem_mem (by decide : 2 < rows.length))
  apply uniform crossingTile (by decide) C he a _ (ha.2.trans (by norm_num)) θ ht
  norm_num [spin]
  exact ha

theorem exactThird (C : ℝ → ℝ → ℝ) (h : Local C strips) :
    ∀ θ ∈ Icc 0 (Real.pi/2), 1.867073 ≤ C (1/3) θ := by
  intro θ ht
  exact le_trans (by norm_num)
    (crossingFloor C h (1/3) (by norm_num [mem_Icc]) θ ht)
end BarrierPanels
#print axioms BarrierPanels.crossingTile
#print axioms BarrierPanels.crossingFloor
#print axioms BarrierPanels.exactThird
