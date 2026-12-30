module
public import Coverage.Supplement

/-! Sufficient extra counts. All three groups refer to the current
residual geometry after subtracting the certified intervals. -/
@[expose] public section
namespace Coverage
open ModeBounds Reduction

variable {P A : ℕ → ℂ → Prop} {r : ℂ}

theorem compact_if_counted (existsMode : P 0 r) (D : Prior P r) (axial : AxialReduction A)
    (R : Angular P) (T : CertifiedTests P) (U : Needed P compact) :
    ∀ l s, HalfPlane s → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s :=
  sufficient_all existsMode D axial R T U compact_check

theorem focus_if_counted (existsMode : P 0 r) (D : Prior P r) (axial : AxialReduction A)
    (R : Angular P) (T : CertifiedTests P) (U : Needed P focus) :
    (∀ l s, HalfPlane s → |s.im| ≤ 78.700 → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s) ∧
    ∀ l, 2 ≤ l → l ≤ 54 → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  constructor
  · have eq : (78.700:ℝ) = ((78700:ℕ):ℝ)/1000 := by norm_num
    rw [eq]
    exact sufficient_strip existsMode D axial R T U (fun i ↦ (focus_check i).1)
  intro l hl hh s hs
  have hr := sufficient_spectrum existsMode D axial R T U
    ((focus_check ⟨l,by omega⟩).2 hl hh) s hs
  exact ⟨fun hp ↦ (by omega : l ≠ 0) (hr.1.mp hp).1,hr.2⟩

theorem upper_if_counted (existsMode : P 0 r) (D : Prior P r) (axial : AxialReduction A)
    (R : Angular P) (T : CertifiedTests P) (U : Needed P upper) :
    ∀ l, 94 ≤ l → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  intro l hl s hs
  rcases lt_or_ge l 194 with hu|hu
  · have hr := sufficient_spectrum existsMode D axial R T U (upper_check ⟨l,hu⟩ hl) s hs
    exact ⟨fun hp ↦ (by omega : l ≠ 0) (hr.1.mp hp).1,hr.2⟩
  exact all_larger D axial R l (le_trans (by decide : degreeCap ≤ 194) hu) s hs

end Coverage
