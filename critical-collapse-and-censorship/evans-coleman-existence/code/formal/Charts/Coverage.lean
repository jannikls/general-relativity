module
public import Charts.Currents

/-! Conditional physical consequences of the nonnegative frequency
grids, angular slab certificates, and inherited reductions. -/
@[expose] public section
namespace Charts

open ModeBounds Reduction

theorem linked_eleven : newTiles 11 = eleven := by rfl

structure FiniteTests (P : ℕ → ℂ → Prop) : Prop where
  old : PlannedTests P true
  tiles : ∀ l, l < 194 → ∀ b ∈ newTiles l, TileCovered P l b

theorem FiniteTests.throughout {P : ℕ → ℂ → Prop} {r : ℂ}
    (T : FiniteTests P) (D : Prior P r) {l : ℕ} (hu : l < 194) :
    Through P r l (ceiling l) :=
  D.extend (anchored D T.old hu) (grid_check.1 ⟨l,hu⟩).1
    (fun b hb ↦ T.tiles l hu b (List.mem_filter.mp hb).1)

theorem grid_disk {l : ℕ} (hu : l < 194) {b : Band} (hb : b ∈ newTiles l)
    {s : ℂ} (hs : HalfPlane s) (hr : s.re ≤ 8.9)
    (hlo : (b.lo:ℝ) ≤ 1000*s.im) (hhi : 1000*s.im ≤ b.hi) :
    (s.re-4.5)^2 + (s.im-b.y)^2 < (b.R/2)^2 :=
  sampling_disk (List.all_eq_true.mp (grid_check.1 ⟨l,hu⟩).2 b hb)
    (by unfold HalfPlane at hs; linarith) hr hlo hhi

def OutsideTiles (l : ℕ) (t : ℝ) : Prop :=
  ∀ b ∈ newTiles l, 1000*t < b.lo ∨ (b.hi:ℝ) < 1000*t

/-- This uses every tile, including those after a gap. -/
theorem FiniteTests.outside {P : ℕ → ℂ → Prop} {r : ℂ}
    (T : FiniteTests P) (D : Prior P r) {l : ℕ} (hu : l < 194)
    {s : ℂ} (hs : HalfPlane s) (hp : P l s) : OutsideTiles l |s.im| := by
  obtain ⟨z,hz,hp',_,him,_⟩ := D.upper_rep hs hp
  rcases le_or_gt 8.9 z.re with hr|hr
  · exact False.elim (gauge_iff.mp (D.strip.growth l z hr) hp')
  intro b hb
  by_contra! h
  exact (T.tiles l hu b hb z hz hr.le (by rw [him]; exact h.1)
    (by rw [him]; exact h.2)).excludes hp'

theorem all_completed {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : FiniteTests P) {l : ℕ}
    (h : l ∈ fullDegrees) : ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  obtain ⟨hr,hh⟩ := List.mem_filter.mp h
  have hu := List.mem_range.mp hr
  exact rational_degree D axial (R.current (ratio_meets_iff.mp hh).1 hu) hh (T.throughout D hu)

theorem degrees {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : FiniteTests P) :
    ∀ l, 2 ≤ l → l ≤ finalDegree → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  intro l hl hh
  have hu := hh.trans_lt overlap_check.2.2.1
  exact rational_degree D axial (R.current hl hu)
    (overlap_check.2.2.2.2 ⟨l,hu⟩ hl hh) (T.throughout D hu)

theorem common_strip {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r) (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : FiniteTests P) :
    ∀ l s, HalfPlane s → |s.im| ≤ (stripEdge:ℝ)/1000 →
      (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  intro l s hs hi
  refine ⟨⟨?_, ?_⟩, axial_exclusion axial l s hs⟩
  · intro hp
    rcases lt_or_ge l 194 with hu|hu
    · apply T.throughout D hu s hs _ hp
      rcases overlap_check.2.2.2.1 ⟨l,hu⟩ with h|h
      · have hb : (stripEdge:ℝ) ≤ ceiling l := by exact_mod_cast h
        linarith
      exact (R.below D hu h hs hp).le
    exact False.elim (gauge_iff.mp (D.degree_or_radius l s hs (Or.inl hu)) hp)
  rintro ⟨rfl,rfl⟩
  exact existsMode

theorem covered_row {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r) (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : FiniteTests P)
    {l : ℕ} {b : Band} (hrow : (l,b) ∈ closedRows) {s : ℂ} (hs : HalfPlane s)
    (hlo : (b.lo:ℝ) ≤ 1000*|s.im|) (hhi : 1000*|s.im| ≤ b.hi) :
    (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  refine ⟨⟨?_, ?_⟩, axial_exclusion axial l s hs⟩
  · intro hp
    have hu : l < 194 := lt_of_not_ge (fun h ↦
      gauge_iff.mp (D.degree_or_radius l s hs (Or.inl h)) hp)
    have h : tag (l,b) < 3 := of_decide_eq_true (List.mem_filter.mp hrow).2
    by_cases h0 : hit l b.lo = true
    · exact False.elim ((R.below D hu h0 hs hp).not_ge hlo)
    by_cases h1 : b.hi ≤ ceiling l
    · exact T.throughout D hu s hs (hhi.trans (by exact_mod_cast h1)) hp
    by_cases h2 : hit l (ceiling l) = true
    · exact T.throughout D hu s hs (R.below D hu h2 hs hp).le hp
    simp only [tag, ite_eq_right h0, ite_eq_right h1, ite_eq_right h2] at h
    split at h <;> omega
  rintro ⟨rfl,rfl⟩
  exact existsMode

def Below (l : ℕ) (t : ℝ) : Prop :=
  2 ≤ l → ((cutoff l).2:ℝ)*t < ((cutoff l).1:ℝ)*L l

theorem remainder_region {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r)
    (realMode : r.im = 0) (D : Prior P r) (axial : AxialReduction A)
    (R : Angular P) (T : FiniteTests P) {l : ℕ} {s : ℂ}
    (hs : HalfPlane s) (hp : P l s) (hne : ¬ (l = 0 ∧ s = r)) :
    l < 194 ∧ (l < 2 ∨ finalDegree < l) ∧ ‖s‖ < 945 ∧ s.re < 8.9 ∧
    (16 ≤ l → s.re < 8.45) ∧ (ceiling l:ℝ) < 1000*|s.im| ∧ Below l |s.im| ∧
    OutsideTiles l |s.im| ∧ l ∉ fullDegrees ∧
    ∃ g ∈ plan, g.first ≤ l ∧ l < g.stop ∧ (0 < g.cap → (g.cap:ℝ) < ‖s‖) ∧
      ∃ b ∈ g.bands, (l,b) ∈ openRows ∧ (b.lo:ℝ) ≤ 1000*|s.im| ∧ 1000*|s.im| ≤ b.hi := by
  obtain ⟨hl,hm,hr,hgth,_,_,g,hg,h₁,h₂,_,hcap,b,hb,hlo,hhi⟩ :=
    residual D R.old.original realMode hs hp hne
  refine ⟨hl,?_,hm,hr,hgth,lt_of_not_ge (fun h ↦ hne (T.throughout D hl s hs h hp)),
    ?_,T.outside D hl hs hp,fun h ↦ (all_completed D axial R T h s hs).1 hp,
    g,hg,h₁,h₂,hcap,b,hb,?_,hlo,hhi⟩
  · rcases lt_or_ge l 2 with h|h
    · exact Or.inl h
    exact Or.inr (lt_of_not_ge fun hz ↦ (degrees D axial R T l h hz s hs).1 hp)
  · intro h
    have hc := current_check ⟨l,hl⟩ h
    exact D.rational_cut (R.current h hl) h hc.1 hc.2.1 hs hp
  have he := row_mem hg h₁ h₂ hb
  refine List.mem_filter.mpr ⟨he,decide_eq_true ?_⟩
  apply le_of_not_gt
  intro h
  have hc : (l,b) ∈ closedRows := List.mem_filter.mpr ⟨he,decide_eq_true h⟩
  exact hne ((covered_row existsMode D axial R T hc hs hlo hhi).1.mp hp)

/-- The extra count premise below is open. -/
theorem conditional_spectrum {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r)
    (realMode : r.im = 0) (D : Prior P r) (axial : AxialReduction A)
    (R : Angular P) (T : FiniteTests P)
    (rest : ∀ l b, (l,b) ∈ openRows → ∀ s, HalfPlane s → s.re < 8.9 →
      (b.lo:ℝ) ≤ 1000*s.im → 1000*s.im ≤ b.hi → (ceiling l:ℝ) < 1000*s.im →
      Below l s.im → OutsideTiles l s.im → Counted s (P l s)) :
    ∀ l s, HalfPlane s → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  intro l s hs
  refine ⟨⟨?_, ?_⟩, axial_exclusion axial l s hs⟩
  · intro hp
    by_contra hn
    obtain ⟨_,_,_,hr,_,ht,hc,ho,_,_,_,_,_,_,b,_,hb,hlo,hhi⟩ :=
      remainder_region existsMode realMode D axial R T hs hp hn
    obtain ⟨z,hz,hp',hre,him,_⟩ := D.upper_rep hs hp
    exact (rest l b hb z hz (hre.le.trans_lt hr) (by rwa [him]) (by rwa [him])
      (by rwa [him]) (by rwa [him]) (by rwa [him])).excludes hp'
  rintro ⟨rfl,rfl⟩
  exact existsMode

end Charts
