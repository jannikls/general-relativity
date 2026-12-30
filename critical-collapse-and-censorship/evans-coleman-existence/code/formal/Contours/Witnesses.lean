module
public import Contours.Marker

/-! Positive imaginary coordinates in ten-thousandths,
in the exact order of the open parent ledger. -/
@[expose] public section
namespace Contours
open ModeBounds Reduction

def markers : List ℕ := [2440000, 1450000, 3870000, 790000, 790000, 600000, 600000, 600000, 600000, 600000, 990000, 990000, 790000, 600000, 600000, 600000, 990000, 1180000, 990000, 1180000, 600000, 1180000, 600000, 1180000, 600000, 1180000, 600000, 1180000, 1180000, 1180000, 1180000, 1180000, 600000, 1180000, 1330000, 1180000]

set_option maxRecDepth 8192 in
theorem witnesses_check :
    openRows.length = markers.length ∧
    (openRows.zip markers).all (fun v ↦ validMarker v.1 v.2) = true := by
  decide

theorem every_gap_witnessed {p : ℕ × Band} (h : p ∈ openRows) :
    ∃ n, (p,n) ∈ openRows.zip markers ∧ TestPoint p n :=
  ordered_markers witnesses_check.1 witnesses_check.2 h

theorem residual_pair {p : ℕ × Band} (h : p ∈ openRows) :
    ∃ t > 0, Region stored p.1 ⟨0,t⟩ ∧ Region stored p.1 ⟨0,-t⟩ := by
  obtain ⟨_,_,ht⟩ := every_gap_witnessed h
  exact ht.both

theorem marker_list :
    markers.length = 36 ∧
    markers.all (fun n ↦ decide (0 < n ∧ n < 10000*modulusCap)) = true := by
  decide

end Contours
