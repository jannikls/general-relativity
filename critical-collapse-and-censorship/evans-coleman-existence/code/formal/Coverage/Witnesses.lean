module
public import Coverage.Marker

/-! Positive imaginary coordinates in ten-thousandths,
in the exact order of the open parent ledger. -/
@[expose] public section
namespace Coverage
open ModeBounds Reduction

def markers : List ℕ := []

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

theorem complete_from_two {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : FiniteTests P) :
    ∀ l, 2 ≤ l → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  have hm : degreeCap ≤ finalDegree + 1 := by decide
  intro l hl
  rcases le_or_gt l finalDegree with h|h
  · exact degrees D axial R T l hl h
  exact all_larger D axial R l (le_trans hm h)

theorem low_only {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : FiniteTests P)
    {l : ℕ} {s : ℂ} (hs : HalfPlane s) (hp : P l s) : l = 0 ∨ l = 1 := by
  have h : ¬2 ≤ l := fun h ↦ (complete_from_two D axial R T l h s hs).1 hp
  omega

theorem exhausted {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r)
    (realMode : r.im = 0) (D : Prior P r) (axial : AxialReduction A)
    (R : Angular P) (T : FiniteTests P) :
    ∀ l s, HalfPlane s → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  apply conditional_spectrum existsMode realMode D axial R T
  intro l b hb
  have he : openRows = [] := List.length_eq_zero_iff.mp (witnesses_check.1.trans (by decide))
  simp [he] at hb

theorem marker_list :
    markers.length = 0 ∧
    markers.all (fun n ↦ decide (0 < n ∧ n < 10000*modulusCap)) = true := by
  decide

end Coverage
