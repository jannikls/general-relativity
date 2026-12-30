module
public import Coverage.Completion

/-! Conditional implications of the residual compact plan. Each statement
has a separate premise for the proposed counts. -/
@[expose] public section
namespace Coverage

open ModeBounds Reduction

def compact (_l : ℕ) : List Band := []

set_option maxRecDepth 8192 in
theorem compact_geometry :
    ((List.range 194).map (fun i ↦ (compact i).length)).sum = 0 ∧
    ∀ i : Fin 194, (compact i).all (fun b ↦ b.valid && decide (b.r ≤ 21460)) = true := by
  decide

def focus (_l : ℕ) : List Band := []

set_option maxRecDepth 8192 in
theorem focus_geometry :
    ((List.range 194).map (fun i ↦ (focus i).length)).sum = 0 ∧
    ∀ i : Fin 194, (focus i).all (fun b ↦ b.valid && decide (b.r ≤ 21460)) = true := by
  decide

def upper (_l : ℕ) : List Band := []

set_option maxRecDepth 8192 in
theorem upper_geometry :
    ((List.range 194).map (fun i ↦ (upper i).length)).sum = 0 ∧
    ∀ i : Fin 194, (upper i).all (fun b ↦ b.valid && decide (b.r ≤ 21460)) = true := by
  decide

set_option maxRecDepth 8192 in
set_option maxHeartbeats 6000000 in
theorem compact_check : ∀ i : Fin 194, sufficient compact i.val = true := by
  decide

set_option maxRecDepth 8192 in
set_option maxHeartbeats 6000000 in
theorem focus_check : ∀ i : Fin 194,
    (78700 ≤ raised focus i.val ∨ sufficient focus i.val = true) ∧
    (2 ≤ i.val → i.val ≤ 54 → sufficient focus i.val = true) := by
  decide

set_option maxRecDepth 8192 in
set_option maxHeartbeats 6000000 in
theorem upper_check : ∀ i : Fin 194, 94 ≤ i.val → sufficient upper i.val = true := by
  decide

set_option maxRecDepth 8192 in
theorem all_parents_closed : closedRows.length = 617 ∧ openRows = [] := by
  constructor
  · decide
  apply List.length_eq_zero_iff.mp
  decide

/-- All natural degrees and the full closed half-plane. No extra count hypothesis. -/
theorem certified_spectrum {P A : ℕ → ℂ → Prop} {r : ℂ}
    (existsMode : P 0 r) (D : Prior P r) (axial : AxialReduction A)
    (R : Angular P) (T : CertifiedTests P) :
    ∀ l s, HalfPlane s → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  exact sufficient_all existsMode D axial R T (by simp [Needed,compact]) compact_check

end Coverage
