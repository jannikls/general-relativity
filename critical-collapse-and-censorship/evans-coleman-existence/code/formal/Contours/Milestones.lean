module
public import Contours.Reach
public import Charts.Coverage

/-! The two requested prefixes use only Charts data and the indicated
initial contours. Neither the new angular currents nor the new jet
bounds occur in these statements. -/
@[expose] public section
namespace Contours
open ModeBounds Reduction

def prefixTiles (k l : ℕ) : List Band :=
  (((priority.take k).filter (fun p ↦ p.1 == l)).map Prod.snd) ++ Charts.newTiles l

def prefixTop (k l : ℕ) : ℕ := reach (Charts.ceiling l) (prefixTiles k l)

set_option maxRecDepth 8192 in
theorem prefix_check :
    (∀ i : Fin 194, 59220 ≤ prefixTop 4 i.val) ∧
    (∀ i : Fin 194, 2 ≤ i.val → i.val ≤ 27 → Charts.hit i.val (prefixTop 4 i.val) = true) ∧
    (∀ i : Fin 194, 2 ≤ i.val → i.val ≤ 31 → Charts.hit i.val (prefixTop 8 i.val) = true) ∧
    Charts.hit 28 (prefixTop 4 28) = false ∧
    Charts.hit 32 (prefixTop 8 32) = false ∧ prefixTop 4 39 = 59220 := by
  decide

def PrefixTests (P : ℕ → ℂ → Prop) (k : ℕ) : Prop :=
  ∀ p ∈ priority.take k, TileCovered P p.1 p.2

theorem prefix_covered {P : ℕ → ℂ → Prop} {r : ℂ} {k l : ℕ} (D : Prior P r)
    (T : Charts.FiniteTests P) (U : PrefixTests P k) (hl : l < 194) :
    Through P r l (prefixTop k l) := by
  intro s hs hi hp
  rcases le_or_gt (1000*|s.im|) (Charts.ceiling l:ℝ) with h|h
  · exact T.throughout D hl s hs h hp
  apply False.elim
  refine (reach_strict (bs := prefixTiles k l) ?_ h).not_ge hi
  intro b hb
  rcases List.mem_append.mp hb with ha|ha
  · obtain ⟨⟨j,b⟩,hj,rfl⟩ := List.mem_map.mp ha
    obtain ⟨hm,he⟩ := List.mem_filter.mp hj
    have hjl : j = l := beq_iff_eq.mp he
    subst j
    obtain ⟨z,hz,hp',_,him,_⟩ := D.upper_rep hs hp
    rcases le_or_gt 8.9 z.re with hr|hr
    · exact False.elim (gauge_iff.mp (D.strip.growth l z hr) hp')
    by_contra! h
    exact (U (l,b) hm z hz hr.le (by rw [him]; exact h.1)
      (by rw [him]; exact h.2)).excludes hp'
  exact T.outside D hl hs hp b ha

theorem first_four {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r) (D : Prior P r)
    (axial : AxialReduction A) (R : Charts.Angular P) (T : Charts.FiniteTests P)
    (U : PrefixTests P 4) :
    (∀ l, 2 ≤ l → l ≤ 27 → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s) ∧
    (∀ l s, HalfPlane s → |s.im| ≤ 59.220 →
      (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s) := by
  constructor
  · intro l hl hh
    have hu : l < 194 := by omega
    exact rational_degree D axial (R.current hl hu)
      (prefix_check.2.1 ⟨l,hu⟩ hl hh) (prefix_covered D T U hu)
  intro l s hs hi
  refine ⟨⟨?_,?_⟩,axial_exclusion axial l s hs⟩
  · intro hp
    rcases lt_or_ge l 194 with hu|hu
    · have he : (59220:ℝ) ≤ prefixTop 4 l := by exact_mod_cast prefix_check.1 ⟨l,hu⟩
      exact prefix_covered D T U hu s hs (by linarith) hp
    exact False.elim (gauge_iff.mp (D.degree_or_radius l s hs (Or.inl hu)) hp)
  rintro ⟨rfl,rfl⟩
  exact existsMode

theorem first_eight {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (R : Charts.Angular P) (T : Charts.FiniteTests P)
    (U : PrefixTests P 8) :
    ∀ l, 2 ≤ l → l ≤ 31 → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  intro l hl hh
  have hu : l < 194 := by omega
  exact rational_degree D axial (R.current hl hu)
    (prefix_check.2.2.1 ⟨l,hu⟩ hl hh) (prefix_covered D T U hu)

end Contours
