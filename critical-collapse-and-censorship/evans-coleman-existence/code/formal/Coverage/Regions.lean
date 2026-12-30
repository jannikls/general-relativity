module
public import Coverage.Zones

/-! Ungrouped coverage.csv rows. Each tuple gives two imaginary
edges, two modulus caps and the numerator and denominator of C. -/
@[expose] public section
namespace Coverage

open ModeBounds Reduction

abbrev Cell := ℕ × ℕ × ℕ × ℕ × ℕ × ℕ

theorem real_edges : (List.range 8).map (fun k ↦ (leftEdge k,rightEdge k)) =
    [(0, 2000), (2000, 4000), (4000, 6000), (6000, 7000), (7000, 8000), (8000, 8300), (8300, 8450), (8450, 8900)] := by
  decide

def cells0 (_l : ℕ) : List Cell := []

def cells1 (_l : ℕ) : List Cell := []

def cells2 (_l : ℕ) : List Cell := []

def cells3 (_l : ℕ) : List Cell := []

def cells4 (_l : ℕ) : List Cell := []

def cells5 (_l : ℕ) : List Cell := []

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

end Coverage
