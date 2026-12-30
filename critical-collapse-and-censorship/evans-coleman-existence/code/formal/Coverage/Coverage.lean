module
public import Coverage.Angular

/-! Conditional physical consequences of the nonnegative frequency
grids, angular slab certificates, and inherited reductions. -/
@[expose] public section
namespace Coverage

open ModeBounds Reduction
open Contours (Outside reach_strict progress_escape)

structure FiniteTests (P : ℕ → ℂ → Prop) : Prop where
  old : PlannedTests P true
  tiles : ∀ l, l < 194 → ∀ b ∈ newTiles l, TileCovered P l b

theorem grid_disk {l : ℕ} (hu : l < 194) {b : Band} (hb : b ∈ newTiles l)
    {s : ℂ} (hs : HalfPlane s) (hr : s.re ≤ 8.9)
    (hlo : (b.lo:ℝ) ≤ 1000*s.im) (hhi : 1000*s.im ≤ b.hi) :
    (s.re-4.5)^2 + (s.im-b.y)^2 < (b.R/2)^2 ∧ b.R ≤ (maxRadius:ℝ)/1000 := by
  have hv := List.all_eq_true.mp (grid_check.1 ⟨l,hu⟩).2 b hb
  simp only [Bool.and_eq_true, decide_eq_true_eq] at hv
  refine ⟨sampling_disk hv.1 (by unfold HalfPlane at hs; linarith) hr hlo hhi,?_⟩
  have hr' : (b.r:ℝ) ≤ maxRadius := by exact_mod_cast hv.2
  unfold Band.R
  linarith

def OutsideTiles (l : ℕ) (t : ℝ) : Prop :=
  Outside (1000*t) (newTiles l)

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

theorem FiniteTests.throughout {P : ℕ → ℂ → Prop} {r : ℂ}
    (T : FiniteTests P) (D : Prior P r) {l : ℕ} (hu : l < 194) :
    Through P r l (ceiling l) := by
  intro s hs hi hp
  rcases le_or_gt (1000*|s.im|) (Charts.anchor l:ℝ) with h|h
  · exact Charts.anchored D T.old hu s hs h hp
  have he := reach_strict (T.outside D hu hs hp) h
  rw [(grid_check.1 ⟨l,hu⟩).1] at he
  exact False.elim (he.not_ge hi)

theorem all_completed {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : FiniteTests P) {l : ℕ}
    (h : l ∈ fullDegrees) : ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  obtain ⟨hr,hh⟩ := List.mem_filter.mp h
  have hu := List.mem_range.mp hr
  simp only [finished,Bool.and_eq_true,Bool.or_eq_true,decide_eq_true_eq] at hh
  rcases hh with ⟨hl,h⟩|h
  · intro s hs
    refine ⟨?_,axial_exclusion axial l s hs⟩
    intro hp
    obtain ⟨h0,_⟩ := T.throughout D hu s hs (R.parent_below D hu h hs hp).le hp
    omega
  exact fun s hs ↦ ⟨fun hp ↦ (R.prior_degree D hs hp).not_ge h, axial_exclusion axial l s hs⟩

theorem all_larger {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) :
    ∀ l, degreeCap ≤ l → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s :=
  fun l h s hs ↦ ⟨fun hp ↦ (R.prior_degree D hs hp).not_ge h, axial_exclusion axial l s hs⟩

theorem degrees {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : FiniteTests P) :
    ∀ l, 2 ≤ l → l ≤ finalDegree → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  intro l hl hh
  have hu := hh.trans_lt overlap_check.2.2.1
  exact all_completed D axial R T (List.mem_filter.mpr
    ⟨List.mem_range.mpr hu,overlap_check.2.2.2.2 ⟨l,hu⟩ hl hh⟩)

/-- The first degree of the infinite completed tail can precede
the direct degree estimate, because the finite tiles close the seam. -/
theorem tail {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : FiniteTests P) :
    ∀ l, tailFrom ≤ l → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  intro l hl
  rcases lt_or_ge l 194 with hu|hu
  · exact all_completed D axial R T (List.mem_filter.mpr
      ⟨List.mem_range.mpr hu,tail_check ⟨l,hu⟩ hl⟩)
  exact all_larger D axial R l (le_trans (by decide : degreeCap ≤ 194) hu)

theorem common_strip {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r) (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : FiniteTests P) :
    ∀ l s, HalfPlane s → |s.im| ≤ (stripEdge:ℝ)/1000 →
      (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  intro l s hs hi
  refine ⟨⟨?_, ?_⟩, axial_exclusion axial l s hs⟩
  · intro hp
    rcases lt_or_ge l 194 with hu|hu
    · apply T.throughout D hu s hs _ hp
      rcases overlap_check.2.2.2.1 ⟨l,hu⟩ with h|h|h
      · have hb : (stripEdge:ℝ) ≤ ceiling l := by exact_mod_cast h
        linarith
      · have he := all_completed D axial R T (List.mem_filter.mpr ⟨List.mem_range.mpr hu,h⟩)
        exact False.elim ((he s hs).1 hp)
      have hm : 1000*(modulusCap:ℝ) ≤ ceiling l := by exact_mod_cast h
      linarith [Complex.abs_im_le_norm s,R.modulus D hs hp]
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
    have h : tag (l,b) < 4 := of_decide_eq_true (List.mem_filter.mp hrow).2
    have hc := R.prior_degree D hs hp
    by_cases h0 : parentHit l b.lo = true
    · exact False.elim ((R.parent_below D hu h0 hs hp).not_ge hlo)
    rcases le_or_gt (1000*|s.im|) (Charts.anchor l:ℝ) with ha|ha
    · exact Charts.anchored D T.old hu s hs ha hp
    have he : (reached (l,b):ℝ) < 1000*|s.im| ∨
        (reached (l,b) = b.lo ∧ (b.lo:ℝ) = 1000*|s.im|) :=
      progress_escape (T.outside D hu hs hp) ha hlo
    have h1 : ¬ (b.lo < b.hi ∧ b.hi ≤ reached (l,b)) := by
      rintro ⟨hl,hr⟩
      rcases he with hz|⟨hz,_⟩
      · exact hz.not_ge (hhi.trans (by exact_mod_cast hr))
      omega
    by_cases h2 : parentHit l (reached (l,b)) = true
    · have ht := R.parent_below D hu h2 hs hp
      rcases he with hz|⟨hz,he'⟩
      · exact False.elim (ht.not_ge hz.le)
      rw [hz,he'] at ht
      exact False.elim (lt_irrefl _ ht)
    simp only [tag, ite_eq_right h0, ite_eq_right h1, ite_eq_right h2,
      ite_eq_right hc.not_ge] at h
    split at h <;> omega
  rintro ⟨rfl,rfl⟩
  exact existsMode

def Below (l : ℕ) (t : ℝ) : Prop :=
  2 ≤ l → ((cutoff l).2:ℝ)*t < ((cutoff l).1:ℝ)*L l

theorem remainder_region {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r)
    (realMode : r.im = 0) (D : Prior P r) (axial : AxialReduction A)
    (R : Angular P) (T : FiniteTests P) {l : ℕ} {s : ℂ}
    (hs : HalfPlane s) (hp : P l s) (hne : ¬ (l = 0 ∧ s = r)) :
    l < degreeCap ∧ (l < 2 ∨ finalDegree < l) ∧ ‖s‖ < modulusCap ∧ s.re < 8.9 ∧
    (16 ≤ l → s.re < 8.45) ∧ (ceiling l:ℝ) < 1000*|s.im| ∧ Below l |s.im| ∧
    OutsideTiles l |s.im| ∧ l ∉ fullDegrees ∧
    ∃ g ∈ plan, g.first ≤ l ∧ l < g.stop ∧ (0 < g.cap → (g.cap:ℝ) < ‖s‖) ∧
      ∃ b ∈ g.bands, (l,b) ∈ openRows ∧ (b.lo:ℝ) ≤ 1000*|s.im| ∧ 1000*|s.im| ≤ b.hi := by
  obtain ⟨hl,_,hr,hgth,_,_,g,hg,h₁,h₂,_,hcap,b,hb,hlo,hhi⟩ :=
    residual D R.old.old.old.original realMode hs hp hne
  refine ⟨R.prior_degree D hs hp,?_,R.modulus D hs hp,hr,hgth,lt_of_not_ge (fun h ↦ hne (T.throughout D hl s hs h hp)),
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

/-- Reduce the conclusion to the open rows of any ledger. -/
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

end Coverage
