module
public import Coverage.Composition

/-! A compact proposal is covered by a counted prefix, an angular suffix,
or both. Both endpoints belong to the exclusion. No sector cap is used
in the arithmetic that checks the join. All heights are in thousandths. -/
@[expose] public section
namespace Coverage
open ModeBounds Reduction
open Contours (Return)

structure Piece where
  l : ℕ
  band : Band
  id : ℕ
  cut : ℕ

def Piece.matches (p : Piece) (v : Return) : Bool :=
  v.passed && decide (v.row.id = p.id ∧ v.lo ≤ p.band.lo ∧ p.cut ≤ v.hi)

def Piece.valid (p : Piece) : Bool :=
  p.band.valid && decide (p.l < 194 ∧ p.band.lo ≤ p.cut ∧ p.cut ≤ p.band.hi) &&
  ((decide (p.id = 0 ∧ p.cut = p.band.lo)) ||
    (decide (0 < p.id ∧ p.band.lo < p.cut) && (book p.l).any p.matches)) &&
  (decide (p.cut = p.band.hi) || hit p.l p.cut)

theorem Piece.excludes {P : ℕ → ℂ → Prop} {r : ℂ}
    (D : Prior P r) (R : Angular P) (T : CertifiedTests P)
    {p : Piece} (ok : p.valid = true) {s : ℂ} (hs : HalfPlane s)
    (lo : (p.band.lo:ℝ) ≤ 1000*|s.im|) (hi : 1000*|s.im| ≤ p.band.hi) :
    ¬ P p.l s := by
  intro hp
  simp only [Piece.valid,Bool.and_eq_true,Bool.or_eq_true,decide_eq_true_eq] at ok
  obtain ⟨⟨⟨geometry,hl,_,_⟩,prefixOK⟩,suffixOK⟩ := ok
  have bound : 1000*|s.im| ≤ p.cut := by
    rcases suffixOK with h|h
    · rwa [h]
    exact (R.below D hl h hs hp).le
  rcases prefixOK with ⟨_,h⟩|⟨_,hv⟩
  · rcases suffixOK with e|e
    · have hlt : p.band.lo < p.band.hi := by
        have ht := geometry
        simp only [Band.valid,decide_eq_true_eq] at ht
        exact ht.1
      omega
    rw [← h] at lo
    exact (R.below D hl e hs hp).not_ge lo
  obtain ⟨v,hv,hmatch⟩ := List.any_eq_true.mp hv
  simp only [Piece.matches,Bool.and_eq_true,decide_eq_true_eq] at hmatch
  obtain ⟨passed,_,left,right⟩ := hmatch
  have hb : v.band ∈ newTiles p.l := (tiles_iff hl _).mpr (Or.inr ⟨v,hv,passed,rfl⟩)
  have hlo : (v.lo:ℝ) ≤ p.band.lo := by exact_mod_cast left
  have hhi : (p.cut:ℝ) ≤ v.hi := by exact_mod_cast right
  rcases T.finite.outside D hl hs hp v.band hb with h|h
  · exact h.not_ge (hlo.trans lo)
  exact h.not_ge (bound.trans hhi)

end Coverage
