module
public import Coverage.Witnesses
public import Coverage.Composition

/-! What is proved at every degree, and exactly what is still needed.
The equivalence only tests positive imaginary frequencies in the regional
ledger. It uses no premise excluding the remaining parent windows. -/
@[expose] public section
namespace Coverage
open ModeBounds Reduction

def Residual (l : ℕ) (s : ℂ) : Prop :=
  l < tailFrom ∧ (l < 2 ∨ finalDegree < l) ∧ (stripEdge:ℝ) < 1000*|s.im| ∧
  l ∉ fullDegrees ∧ OutsideTiles l |s.im| ∧ Region stored l s ∧
  ∃ b, (l,b) ∈ openRows ∧ (b.lo:ℝ) ≤ 1000*|s.im| ∧ 1000*|s.im| ≤ b.hi

variable {P A : ℕ → ℂ → Prop} {r : ℂ}

theorem localized (existsMode : P 0 r) (realMode : r.im = 0)
    (D : Prior P r) (axial : AxialReduction A) (R : Angular P)
    (T : CertifiedTests P) (Z : ZoneInputs P) {l : ℕ} {s : ℂ}
    (hs : HalfPlane s) (hp : P l s) (extra : ¬ (l = 0 ∧ s = r)) :
    Residual l s := by
  obtain ⟨_,he,_,_,_,_,_,ho,hf,_,_,_,_,_,b,_,hb,hl,hh⟩ :=
    remainder_region existsMode realMode D axial R T.finite hs hp extra
  refine ⟨?_,he,?_,hf,ho,(regions_complete existsMode realMode D axial R T.finite Z hs hp extra).2,
          b,hb,hl,hh⟩
  · exact lt_of_not_ge (fun h ↦ (certified_tail D axial R T l h s hs).1 hp)
  apply lt_of_not_ge
  intro hi
  exact extra ((certified_strip existsMode D axial R T l s hs (by linarith)).1.mp hp)

theorem covered_complement (existsMode : P 0 r) (realMode : r.im = 0)
    (D : Prior P r) (axial : AxialReduction A) (R : Angular P)
    (T : CertifiedTests P) (Z : ZoneInputs P) (l : ℕ) (s : ℂ)
    (hs : HalfPlane s) (covered : ¬ Residual l s) :
    (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  refine ⟨⟨?_,?_⟩,axial_exclusion axial l s hs⟩
  · intro hp
    by_contra hn
    exact covered (localized existsMode realMode D axial R T Z hs hp hn)
  rintro ⟨rfl,rfl⟩
  exact existsMode

theorem spectrum_iff (existsMode : P 0 r) (realMode : r.im = 0)
    (D : Prior P r) (axial : AxialReduction A) (R : Angular P)
    (T : CertifiedTests P) (Z : ZoneInputs P) :
    (∀ l s, HalfPlane s → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s) ↔
    (∀ l s, HalfPlane s → 0 < s.im → Residual l s → ¬ P l s) := by
  constructor
  · intro spec l s hs hi _ hp
    exact hi.ne' (by rw [((spec l s hs).1.mp hp).2,realMode])
  intro rest l s hs
  refine ⟨⟨?_,?_⟩,axial_exclusion axial l s hs⟩
  · intro hp
    by_contra hn
    have h := (localized existsMode realMode D axial R T Z hs hp hn).2.2.1
    obtain ⟨z,hz,hp',_,him,_⟩ := D.upper_rep hs hp
    have hi : 0 < z.im := by
      rw [him]
      linarith [Nat.cast_nonneg (α := ℝ) stripEdge]
    have hn' : ¬ (l = 0 ∧ z = r) := fun h ↦ hi.ne' (by rw [h.2,realMode])
    exact rest l z hz hi (localized existsMode realMode D axial R T Z hz hp' hn') hp'
  rintro ⟨rfl,rfl⟩
  exact existsMode

end Coverage
