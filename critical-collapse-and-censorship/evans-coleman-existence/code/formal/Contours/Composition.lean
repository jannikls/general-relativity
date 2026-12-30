module
public import Contours.Archive
public import Contours.Coverage
public import Charts.Coverage
public import Contours.Milestones
public import Contours.Polygon

/-! Composition down to individual interpolation tapes. The supplied
analytic estimates are indexed by the exact returned grid records. -/
@[expose] public section
namespace Contours
open ModeBounds Reduction

theorem entry_checked {l : ℕ} (hl : l < 194) {v : Return} (hv : v ∈ book l) :
    Return.ok l v = true ∧ v.row.check bounds12 bounds17 bounds27 = true := by
  refine ⟨List.all_eq_true.mp (book_check.2.2.2 ⟨l,hl⟩) v hv, anchor_valid _ ?_⟩
  apply List.mem_map.mpr
  refine ⟨v, List.mem_flatten.mpr ⟨book l, ?_, hv⟩, rfl⟩
  exact List.mem_map.mpr ⟨l,List.mem_range.mpr hl,rfl⟩

theorem tiles_iff {l : ℕ} (hl : l < 194) (b : Band) :
    b ∈ newTiles l ↔ b ∈ Charts.newTiles l ∨ ∃ v ∈ book l, v.passed = true ∧ v.band = b := by
  have h := source_check ⟨l,hl⟩
  have h' : b ∈ newTiles l ↔ b ∈ Charts.newTiles l ++ credited l := by
    constructor
    · intro hb
      obtain ⟨b',hb',he⟩ := List.any_eq_true.mp (List.all_eq_true.mp h.1 b hb)
      exact (sameBand_iff _ _ |>.mp he).symm ▸ hb'
    intro hb
    obtain ⟨b',hb',he⟩ := List.any_eq_true.mp (List.all_eq_true.mp h.2 b hb)
    exact (sameBand_iff _ _ |>.mp he).symm ▸ hb'
  simp only [h',List.mem_append,credited,List.mem_map,List.mem_filter,and_assoc]

structure CertifiedTests (P : ℕ → ℂ → Prop) : Prop where
  old : Charts.FiniteTests P
  material : ∀ l, l < 194 → ∀ v ∈ book l, v.passed = true →
    Return.ok l v = true → v.row.check bounds12 bounds17 bounds27 = true →
      Nonempty (Tape P l v)

theorem CertifiedTests.finite {P : ℕ → ℂ → Prop} (H : CertifiedTests P) : FiniteTests P := by
  refine ⟨H.old.old,?_⟩
  intro l hl b hb
  rcases (tiles_iff hl b).mp hb with h|⟨v,hv,hp,rfl⟩
  · exact H.old.tiles l hl b h
  obtain ⟨ok,good⟩ := entry_checked hl hv
  obtain ⟨t⟩ := H.material l hl v hv hp ok good
  exact t.covered

theorem certified_strip {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r) (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : CertifiedTests P) :
    ∀ l s, HalfPlane s → |s.im| ≤ (stripEdge:ℝ)/1000 →
      (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s :=
  common_strip existsMode D axial R T.finite

theorem certified_degrees {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : CertifiedTests P) :
    ∀ l, 2 ≤ l → l ≤ finalDegree → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s :=
  degrees D axial R T.finite


theorem CertifiedTests.prefix {P : ℕ → ℂ → Prop} (H : CertifiedTests P)
    (k : ℕ) : PrefixTests P k := by
  intro v hv
  have he := List.mem_of_mem_take hv
  have hl : priority.all (fun p ↦ decide (p.1 < 194)) = true := by decide
  have hu := of_decide_eq_true (List.all_eq_true.mp hl v he)
  obtain ⟨b,hb,hm⟩ := List.any_eq_true.mp (List.all_eq_true.mp priority_link v he)
  have heq : v.2 = b := (sameBand_iff _ _).mp hm
  exact H.finite.tiles v.1 hu v.2 (heq.symm ▸ hb)

theorem Tape.polygon {P : ℕ → ℂ → Prop} {l : ℕ} {g : Return}
    (t : Tape P l g) (p : PolygonTest (t.f ∘ t.C.path)) : p.count = 0 := by
  have h : LocalTest (t.f ∘ t.C.path) t.Q 0 :=
    fromLeaves (n := 0) t.S g.pieces t.v t.c t.e t.start t.finish t.order
      t.qcont t.qloop t.fcont t.floop t.tests (by simpa using t.lower) (by simpa using t.upper)
  exact polygon_agrees h p

end Contours
