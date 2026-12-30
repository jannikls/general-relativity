module
public import Contours.Milestones
public import Contours.Schedule

/-! Separate the effects of the two priority prefixes and the
143–144 bridge from the later cuts. -/
@[expose] public section
namespace Contours
open ModeBounds Reduction

def prefixOpen (k : ℕ) (p : ℕ × Band) : Bool :=
  let n := reach (max (Charts.ceiling p.1) p.2.lo) (prefixTiles k p.1)
  decide (n < p.2.hi) && !Charts.hit p.1 n

set_option maxRecDepth 8192 in
set_option maxHeartbeats 3000000 in
theorem prefix_counts :
    (rows.filter (prefixOpen 0)).length = 287 ∧
    (rows.filter (prefixOpen 4)).length = 285 ∧
    (rows.filter (prefixOpen 8)).length = 282 := by
  decide

def bridgeTarget (p : ℕ × Band) := decide ((p.1 = 143 ∨ p.1 = 144) ∧ 428178 ≤ p.2.lo)

set_option maxRecDepth 8192 in
theorem bridge_indices :
    ((rows.zipIdx.filter (fun v ↦ prefixOpen 0 v.1 && bridgeTarget v.1)).map Prod.snd) =
      [530,532] := by
  decide

theorem third_check {l : ℕ} (hl : l = 143 ∨ l = 144) :
    2 ≤ l ∧ l < 194 ∧ run_bridge.legal = true ∧
    Charts.sameRatio (74,25) (Charts.update l (Charts.cutoff l) run_bridge.slab) ∧
    ratioMeets l 74 25 428178 = true := by
  rcases hl with rfl|rfl <;> decide

/-- This bridge discharges the two upper parents. The separate lower
parents still require additional estimates. -/
theorem third_only {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (R : Charts.Angular P) (h : run_bridge.Sweep P)
    {l : ℕ} (hl : l = 143 ∨ l = 144) {s : ℂ} (hs : HalfPlane s)
    (hi : 428.178 ≤ |s.im|) : ¬ P l s ∧ ¬ A l s := by
  obtain ⟨hl',hu,legal,hc,hit⟩ := third_check hl
  have hc' : RationalCurrent P l 74 25 := Charts.reduce_ratio hc
    (Charts.update_valid (R.current hl' hu) (Run.accepted legal (h.certified legal)))
  refine ⟨?_,axial_exclusion axial l s hs⟩
  intro hp
  obtain ⟨_,ha,hb,hb'⟩ := ratio_meets_iff.mp hit
  have ht := D.rational_cut hc' hl' ha hb hs hp
  norm_num at ht hb'
  linarith


theorem prefix_outside {P : ℕ → ℂ → Prop} {r : ℂ} {k l : ℕ} (D : Prior P r)
    (T : Charts.FiniteTests P) (U : PrefixTests P k) (hl : l < 194)
    {s : ℂ} (hs : HalfPlane s) (hp : P l s) :
    Outside (1000*|s.im|) (prefixTiles k l) := by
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

theorem prefix_parent {P A : ℕ → ℂ → Prop} {r : ℂ} {k : ℕ} (existsMode : P 0 r)
    (D : Prior P r) (axial : AxialReduction A) (R : Charts.Angular P)
    (T : Charts.FiniteTests P) (U : PrefixTests P k) {l : ℕ} {b : Band}
    (hb : b.lo < b.hi) (h : prefixOpen k (l,b) = false) {s : ℂ} (hs : HalfPlane s)
    (hlo : (b.lo:ℝ) ≤ 1000*|s.im|) (hhi : 1000*|s.im| ≤ b.hi) :
    (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  refine ⟨⟨?_,?_⟩,axial_exclusion axial l s hs⟩
  · intro hp
    have hu : l < 194 := lt_of_not_ge (fun hh ↦
      gauge_iff.mp (D.degree_or_radius l s hs (Or.inl hh)) hp)
    rcases le_or_gt (1000*|s.im|) (Charts.ceiling l:ℝ) with hc|hc
    · exact T.throughout D hu s hs hc hp
    let n := reach (max (Charts.ceiling l) b.lo) (prefixTiles k l)
    have ho := prefix_outside D T U hu hs hp
    have hh : (n:ℝ) ≤ 1000*|s.im| ∧ n < b.hi := by
      rcases lt_or_eq_of_le hlo with ha|ha
      · have ht : (n:ℝ) < 1000*|s.im| := reach_strict ho
          (by rw [Nat.cast_max]; exact max_lt hc ha)
        exact ⟨ht.le,by exact_mod_cast ht.trans_le hhi⟩
      have hh : Charts.ceiling l ≤ b.lo := by exact_mod_cast hc.le.trans_eq ha.symm
      have he : n = b.lo := by
        unfold n
        rw [max_eq_right hh,reach_edge (show Outside b.lo (prefixTiles k l) by rwa [ha])]
      rw [he]
      exact ⟨hlo,hb⟩
    have hit : Charts.hit l n = true := by
      change (decide (n < b.hi) && !Charts.hit l n) = false at h
      simpa [hh.2] using h
    exact False.elim (hh.1.not_gt (R.below D hu hit hs hp))
  rintro ⟨rfl,rfl⟩
  exact existsMode

end Contours
