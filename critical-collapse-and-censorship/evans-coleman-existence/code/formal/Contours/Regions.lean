module
public import Contours.Zones

/-! Ungrouped coverage.csv rows. Each tuple gives two imaginary
edges, two modulus caps and the numerator and denominator of C. -/
@[expose] public section
namespace Contours

open ModeBounds Reduction

abbrev Cell := ℕ × ℕ × ℕ × ℕ × ℕ × ℕ

theorem real_edges : (List.range 8).map (fun k ↦ (leftEdge k,rightEdge k)) =
    [(0, 2000), (2000, 4000), (4000, 6000), (6000, 7000), (7000, 8000), (8000, 8300), (8300, 8450), (8450, 8900)] := by
  decide

def cells0 (l : ℕ) : List Cell :=
  if l = 0 then [(243300, 945000, 0, 723000, 0, 1)] else
  if l = 1 then [(144726, 945000, 0, 723000, 0, 1)] else
  if 53 ≤ l ∧ l ≤ 54 then [(78700, 945000, 0, 723000, 53, 25)] else
  if l = 55 then [(59220, 945000, 0, 723000, 53, 25)] else
  if 56 ≤ l ∧ l ≤ 58 then [(59220, 945000, 0, 723000, 37, 20)] else
  if l = 59 then [(59220, 98180, 0, 723000, 37, 20)] else
  if l = 60 then [(98180, 945000, 0, 723000, 37, 20)] else
  if l = 71 then [(98180, 945000, 0, 723000, 8, 5)] else
  if l = 72 then [(78700, 98180, 0, 723000, 8, 5)] else
  if l = 73 then [(59220, 945000, 0, 723000, 8, 5)] else
  if l = 74 then [(59220, 945000, 0, 723000, 3, 2)] else
  if l = 75 then [(59220, 98180, 0, 723000, 3, 2)] else
  if l = 77 then [(98180, 945000, 0, 723000, 3, 2)] else
  if l = 86 then [(117660, 945000, 0, 723000, 137, 100)] else
  if l = 87 then [(98180, 945000, 0, 723000, 137, 100)] else
  if 88 ≤ l ∧ l ≤ 90 then [(59220, 945000, 0, 723000, 137, 100)] else
  if l = 91 then [(59220, 98180, 0, 723000, 137, 100)] else
  if 92 ≤ l ∧ l ≤ 93 then [(117660, 945000, 0, 723000, 137, 100)] else
  if 94 ≤ l ∧ l ≤ 96 then [(117660, 945000, 0, 723000, 37, 20)] else
  if l = 97 then [(59220, 78700, 0, 723000, 37, 20), (117660, 945000, 0, 723000, 37, 20)] else
  if l = 98 then [(132447, 945000, 0, 723000, 37, 20)] else
  if l = 99 then [(117660, 945000, 0, 723000, 37, 20)] else
  []

def cells1 (l : ℕ) : List Cell :=
  if l = 0 then [(243300, 765000, 0, 723000, 0, 1)] else
  if l = 1 then [(144726, 765000, 0, 723000, 0, 1)] else
  if 53 ≤ l ∧ l ≤ 54 then [(78700, 765000, 0, 723000, 53, 25)] else
  if l = 55 then [(59220, 765000, 0, 723000, 53, 25)] else
  if 56 ≤ l ∧ l ≤ 58 then [(59220, 765000, 0, 723000, 37, 20)] else
  if l = 59 then [(59220, 98180, 0, 723000, 37, 20)] else
  if l = 60 then [(98180, 765000, 0, 723000, 37, 20)] else
  if l = 71 then [(98180, 765000, 0, 723000, 8, 5)] else
  if l = 72 then [(78700, 98180, 0, 723000, 8, 5)] else
  if l = 73 then [(59220, 765000, 0, 723000, 8, 5)] else
  if l = 74 then [(59220, 765000, 0, 723000, 3, 2)] else
  if l = 75 then [(59220, 98180, 0, 723000, 3, 2)] else
  if l = 77 then [(98180, 765000, 0, 723000, 3, 2)] else
  if l = 86 then [(117660, 765000, 0, 723000, 137, 100)] else
  if l = 87 then [(98180, 765000, 0, 723000, 137, 100)] else
  if 88 ≤ l ∧ l ≤ 90 then [(59220, 765000, 44000, 723000, 137, 100)] else
  if l = 91 then [(59220, 98180, 44000, 723000, 137, 100)] else
  if 92 ≤ l ∧ l ≤ 93 then [(117660, 765000, 44000, 723000, 137, 100)] else
  if 94 ≤ l ∧ l ≤ 95 then [(117660, 765000, 44000, 723000, 37, 20)] else
  if l = 96 then [(117660, 765000, 70000, 723000, 37, 20)] else
  if l = 97 then [(59220, 78700, 70000, 723000, 37, 20), (117660, 765000, 70000, 723000, 37, 20)] else
  if l = 98 then [(132447, 765000, 70000, 723000, 37, 20)] else
  if l = 99 then [(117660, 765000, 70000, 723000, 37, 20)] else
  []

def cells2 (l : ℕ) : List Cell :=
  if l = 0 then [(243300, 605000, 0, 605000, 0, 1)] else
  if l = 1 then [(144726, 605000, 0, 605000, 0, 1)] else
  if 53 ≤ l ∧ l ≤ 54 then [(78700, 605000, 0, 605000, 53, 25)] else
  if l = 55 then [(59220, 605000, 0, 605000, 53, 25)] else
  if 56 ≤ l ∧ l ≤ 58 then [(59220, 605000, 0, 605000, 37, 20)] else
  if l = 59 then [(59220, 98180, 0, 605000, 37, 20)] else
  if l = 60 then [(98180, 605000, 0, 605000, 37, 20)] else
  if l = 71 then [(98180, 605000, 0, 605000, 8, 5)] else
  if l = 72 then [(78700, 98180, 60000, 605000, 8, 5)] else
  if l = 73 then [(59220, 605000, 60000, 605000, 8, 5)] else
  if l = 74 then [(59220, 605000, 60000, 605000, 3, 2)] else
  if l = 75 then [(59220, 98180, 60000, 605000, 3, 2)] else
  if l = 77 then [(98180, 605000, 60000, 605000, 3, 2)] else
  if l = 86 then [(117660, 605000, 110000, 605000, 137, 100)] else
  if l = 87 then [(98180, 605000, 110000, 605000, 137, 100)] else
  if 88 ≤ l ∧ l ≤ 90 then [(59220, 605000, 110000, 605000, 137, 100)] else
  if 92 ≤ l ∧ l ≤ 93 then [(117660, 605000, 110000, 605000, 137, 100)] else
  if 94 ≤ l ∧ l ≤ 97 then [(117660, 605000, 110000, 605000, 37, 20)] else
  if l = 98 then [(132447, 605000, 110000, 605000, 37, 20)] else
  if l = 99 then [(117660, 605000, 110000, 605000, 37, 20)] else
  []

def cells3 (l : ℕ) : List Cell :=
  if l = 0 then [(243300, 445000, 0, 445000, 0, 1)] else
  if l = 1 then [(144726, 445000, 0, 445000, 0, 1)] else
  if 53 ≤ l ∧ l ≤ 54 then [(78700, 445000, 60000, 445000, 53, 25)] else
  if l = 55 then [(59220, 445000, 60000, 445000, 53, 25)] else
  if 56 ≤ l ∧ l ≤ 58 then [(59220, 445000, 60000, 445000, 37, 20)] else
  if l = 59 then [(59220, 98180, 60000, 445000, 37, 20)] else
  if l = 60 then [(98180, 445000, 60000, 445000, 37, 20)] else
  if l = 71 then [(98180, 445000, 60000, 445000, 8, 5)] else
  []

def cells4 (l : ℕ) : List Cell :=
  if l = 0 then [(243300, 445000, 0, 445000, 0, 1)] else
  if l = 1 then [(144726, 445000, 0, 445000, 0, 1)] else
  if 53 ≤ l ∧ l ≤ 54 then [(78700, 445000, 60000, 445000, 53, 25)] else
  if l = 55 then [(59220, 445000, 60000, 445000, 53, 25)] else
  if 56 ≤ l ∧ l ≤ 58 then [(59220, 445000, 60000, 445000, 37, 20)] else
  if l = 59 then [(59220, 98180, 60000, 445000, 37, 20)] else
  if l = 60 then [(98180, 445000, 60000, 445000, 37, 20)] else
  if l = 71 then [(98180, 445000, 60000, 445000, 8, 5)] else
  []

def cells5 (l : ℕ) : List Cell :=
  if l = 0 then [(243300, 260000, 0, 260000, 0, 1)] else
  if l = 1 then [(144726, 260000, 0, 260000, 0, 1)] else
  []

def cells6 (_l : ℕ) : List Cell := []

def cells7 (_l : ℕ) : List Cell := []

def cells (k l : ℕ) : List Cell :=
  [cells0,cells1,cells2,cells3,cells4,cells5,cells6,cells7][k]?.getD (fun _ ↦ []) l

def rowOf (k l : ℕ) (g : ℕ × ℕ) : Cell :=
  (g.1,g.2,innerCap k l,outerCap k,(cutoff l).1,(cutoff l).2)

def stored (k l : ℕ) : List (ℕ × ℕ) := (cells k l).map (fun c ↦ (c.1,c.2.1))

set_option maxRecDepth 8192 in
set_option synthInstance.maxSize 512 in
theorem cells_check : ∀ k : Fin 8, ∀ i : Fin 194,
    (candidate k.val i.val).map (rowOf k.val i.val) = cells k.val i.val := by
  decide

theorem regions_complete {P A : ℕ → ℂ → Prop} {r : ℂ}
    (existsMode : P 0 r) (realMode : r.im = 0) (D : Prior P r) (axial : AxialReduction A)
    (R : Angular P) (T : FiniteTests P) (Z : ZoneInputs P) {l : ℕ} {s : ℂ}
    (hs : HalfPlane s) (hp : P l s) (hne : ¬ (l = 0 ∧ s = r)) :
    l < 194 ∧ Region stored l s := by
  obtain ⟨hl,k,hk,hz,ht,hf,hc,g,hg,hb⟩ :=
    candidate_complete existsMode realMode D axial R T Z hs hp hne
  refine ⟨hl,k,hk,hz,ht,hf,hc,g,?_,hb⟩
  have he : (candidate k l).map (rowOf k l) = cells k l :=
    cells_check ⟨k,hk⟩ ⟨l,hl⟩
  unfold stored
  rw [← he]
  exact List.mem_map.mpr ⟨_,List.mem_map.mpr ⟨g,hg,rfl⟩,rfl⟩

end Contours
