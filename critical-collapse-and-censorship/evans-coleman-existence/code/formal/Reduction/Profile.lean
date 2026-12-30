module
public import Reduction.Slabs

/-!
Projected coverage if every listed ratio interval and planned count
is supplied. These are explicit inputs, independently of any subset
already validated. The upper interval overlaps the larger far interval.
-/
@[expose] public section
namespace Reduction

open ModeBounds

structure RatioInputs (P : ℕ → ℂ → Prop) : Prop where
  low : ScaledCurrent P 2 25
  boost : ScaledCurrent P 9 20
  middle : ∀ l, 5 ≤ l → l ≤ 6 → Slab P l (1/25) (5/89)
  upper : ∀ l, 17 ≤ l → Slab P l (1/20) (1/15)
  join : ∀ l, 7 ≤ l → l ≤ 8 → Slab P l (1/25) (5/68)
  link : ∀ l, 9 ≤ l → l ≤ 10 → Slab P l (1/20) (1/11)
  span : ∀ l, 11 ≤ l → l ≤ 25 → Slab P l (1/20) (1/11)
  far : ∀ l, 26 ≤ l → Slab P l (1/20) (1/10)
  edge : ∀ l, 35 ≤ l → Slab P l (1/10) (4/37)

def profile (l : ℕ) : ℕ × ℕ :=
  if l ≤ 4 then (25,1) else if l ≤ 6 then (89,5) else if l ≤ 8 then (68,5) else
  if l ≤ 25 then (11,1) else if l ≤ 34 then (10,1) else (37,4)

theorem RatioInputs.current {P : ℕ → ℂ → Prop} (R : RatioInputs P) {l : ℕ} (hl : 2 ≤ l) :
    RationalCurrent P l (profile l).1 (profile l).2 := by
  have ha : Slab P l 0 (1/25) := by
    simpa [RationalCurrent] using R.low.specialize (by decide) hl
  have hb : 9 ≤ l → Slab P l 0 (1/20) := by
    intro h
    simpa [RationalCurrent] using R.boost.specialize (by decide) h
  have hc : 17 ≤ l → Slab P l 0 (1/15) := fun h ↦
    (hb (by omega)).join (R.upper l h) le_rfl
  unfold profile
  split
  · simpa [RationalCurrent] using ha
  split
  · simpa [RationalCurrent] using ha.join (R.middle l (by omega) (by omega)) le_rfl
  split
  · simpa [RationalCurrent] using ha.join (R.join l (by omega) (by omega)) le_rfl
  split
  · rcases le_or_gt l 10 with h|h
    · simpa [RationalCurrent] using (hb (by omega)).join (R.link l (by omega) h) le_rfl
    simpa [RationalCurrent] using
      (hb (by omega)).join (R.span l (by omega) (by omega)) le_rfl
  have hd := (hc (by omega)).join (R.far l (by omega)) (by norm_num)
  split
  · simpa [RationalCurrent] using hd
  simpa [RationalCurrent] using hd.join (R.edge l (by omega)) le_rfl

def profileHit (l n : ℕ) : Bool := ratioMeets l (profile l).1 (profile l).2 n

theorem profile_overlap : ∀ i : Fin 11, 2 ≤ i.val →
    profileHit i.val (plannedHeight true i.val) = true := by
  decide

theorem degrees_two_to_ten {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (R : RatioInputs P) (T : PlannedTests P true) :
    ∀ l, 2 ≤ l → l ≤ 10 → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  intro l hl hu
  exact rational_degree D axial (R.current hl) (profile_overlap ⟨l,by omega⟩ hl)
    (T.throughout D l)

/-- Tags 0,1,2 mark whole rows by current, count or overlap. Tag 3 is
partial. Tag 4 has no coverage from the two tests used for this tally. -/
def profileTag (v : ℕ × Band) : ℕ :=
  if profileHit v.1 v.2.lo then 0 else
  if v.2.hi ≤ plannedHeight true v.1 then 1 else
  if profileHit v.1 (plannedHeight true v.1) then 2 else
  if profileHit v.1 v.2.hi || decide (v.2.lo < plannedHeight true v.1) then 3 else 4

def tagged (k : ℕ) : List (ℕ × Band) := rows.filter fun v ↦ profileTag v == k
def discharged : List (ℕ × Band) := rows.filter fun v ↦ decide (profileTag v < 3)
def outstanding : List (ℕ × Band) := rows.filter fun v ↦ decide (3 ≤ profileTag v)

set_option maxRecDepth 4096 in
theorem profile_counts :
    (tagged 0).length = 45 ∧ (tagged 1).length = 120 ∧ (tagged 2).length = 1 ∧
    (tagged 3).length = 91 ∧ (tagged 4).length = 360 ∧
    discharged.length = 166 ∧ outstanding.length = 451 := by
  decide

theorem RatioInputs.below {P : ℕ → ℂ → Prop} {r : ℂ} (R : RatioInputs P) (D : Prior P r)
    {l n : ℕ} (h : profileHit l n = true) {s : ℂ} (hs : HalfPlane s) (hp : P l s) :
    1000*|s.im| < n := by
  obtain ⟨hl,ha,hb,hc⟩ := ratio_meets_iff.mp h
  have ht := D.rational_cut (R.current hl) hl ha hb hs hp
  have hq : (0:ℝ) < (profile l).2 := by exact_mod_cast hb
  apply (mul_lt_mul_iff_left₀ hq).mp
  nlinarith only [ht,hc]

theorem profile_row {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r) (D : Prior P r)
    (axial : AxialReduction A) (R : RatioInputs P) (T : PlannedTests P true)
    {l : ℕ} {b : Band} (hrow : (l,b) ∈ discharged) {s : ℂ} (hs : HalfPlane s)
    (hlo : (b.lo:ℝ) ≤ 1000*|s.im|) (hhi : 1000*|s.im| ≤ b.hi) :
    (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  refine ⟨⟨?_, ?_⟩, axial_exclusion axial l s hs⟩
  · intro hp
    have h : profileTag (l,b) < 3 := of_decide_eq_true (List.mem_filter.mp hrow).2
    by_cases h0 : profileHit l b.lo = true
    · exact False.elim ((R.below D h0 hs hp).not_ge hlo)
    by_cases h1 : b.hi ≤ plannedHeight true l
    · exact T.throughout D l s hs (hhi.trans (by exact_mod_cast h1)) hp
    by_cases h2 : profileHit l (plannedHeight true l) = true
    · exact T.throughout D l s hs (R.below D h2 hs hp).le hp
    simp only [profileTag, ite_eq_right h0, ite_eq_right h1, ite_eq_right h2] at h
    split at h <;> omega
  rintro ⟨rfl,rfl⟩
  exact existsMode

theorem profile_result {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r) (D : Prior P r)
    (axial : AxialReduction A) (R : RatioInputs P) (T : PlannedTests P true) :
    discharged.length = 166 ∧ outstanding.length = 451 ∧
    (∀ l b, (l,b) ∈ discharged → ∀ s, HalfPlane s →
      (b.lo:ℝ) ≤ 1000*|s.im| → 1000*|s.im| ≤ b.hi →
      (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s) ∧
    (∀ l, 2 ≤ l → l ≤ 10 → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s) := by
  have hc := profile_counts.2.2.2.2.2
  exact ⟨hc.1,hc.2,fun _ _ h _ ↦ profile_row existsMode D axial R T h,
    degrees_two_to_ten D axial R T⟩

theorem row_mem {g : Family} (hg : g ∈ plan) {l : ℕ} (hl : g.first ≤ l)
    (hu : l < g.stop) {b : Band} (hb : b ∈ g.bands) : (l,b) ∈ rows := by
  refine List.mem_flatMap.mpr ⟨g,hg,List.mem_flatMap.mpr ⟨l,?_,List.mem_map.mpr ⟨b,hb,rfl⟩⟩⟩
  exact List.mem_range'_1.mpr ⟨hl,by omega⟩

theorem RatioInputs.original {P : ℕ → ℂ → Prop} (R : RatioInputs P) : UniformCurrent P := by
  intro l s hs hr hl ha hb hc hd
  have he : L 2 = Real.sqrt 6 := by norm_num [L]
  exact R.low l s hs hr hl ha (by rw [he]; exact hb) hc (hd.trans (by norm_num))

def BelowProfile (l : ℕ) (t : ℝ) : Prop :=
  2 ≤ l → ((profile l).2:ℝ)*t < ((profile l).1:ℝ)*L l

theorem profile_remainder {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r)
    (realMode : r.im = 0) (D : Prior P r) (axial : AxialReduction A)
    (R : RatioInputs P) (T : PlannedTests P true) {l : ℕ} {s : ℂ}
    (hs : HalfPlane s) (hp : P l s) (hne : ¬ (l = 0 ∧ s = r)) :
    s.re < 8.9 ∧ (plannedHeight true l:ℝ) < 1000*|s.im| ∧ BelowProfile l |s.im| ∧
    ∃ b, (l,b) ∈ outstanding ∧ (b.lo:ℝ) ≤ 1000*|s.im| ∧ 1000*|s.im| ≤ b.hi := by
  obtain ⟨_,_,hr,_,_,_,g,hg,hl,hu,_,_,b,hb,hlo,hhi⟩ :=
    residual D R.original realMode hs hp hne
  refine ⟨hr,lt_of_not_ge (fun h ↦ hne (T.throughout D l s hs h hp)),?_,b,?_,hlo,hhi⟩
  · intro h
    apply D.rational_cut (R.current h) h _ _ hs hp
    all_goals unfold profile; split_ifs <;> decide
  have hm := row_mem hg hl hu hb
  refine List.mem_filter.mpr ⟨hm,decide_eq_true ?_⟩
  apply le_of_not_gt
  intro he
  have hh : (l,b) ∈ discharged := List.mem_filter.mpr ⟨hm,decide_eq_true he⟩
  exact hne ((profile_row existsMode D axial R T hh hs hlo hhi).1.mp hp)

/-- Counts on the remaining subregions alone would finish this implication.
This does not assert that any of those counts have been obtained. -/
theorem profile_spectrum {P A : ℕ → ℂ → Prop} {r : ℂ} (existsMode : P 0 r)
    (realMode : r.im = 0) (D : Prior P r) (axial : AxialReduction A)
    (R : RatioInputs P) (T : PlannedTests P true)
    (rest : ∀ l b, (l,b) ∈ outstanding → ∀ s, HalfPlane s → s.re < 8.9 →
      (b.lo:ℝ) ≤ 1000*s.im → 1000*s.im ≤ b.hi → (plannedHeight true l:ℝ) < 1000*s.im →
      BelowProfile l s.im → Counted s (P l s)) :
    ∀ l s, HalfPlane s → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  intro l s hs
  refine ⟨⟨?_, ?_⟩, axial_exclusion axial l s hs⟩
  · intro hp
    by_contra hn
    obtain ⟨hr,ht,hc,b,hb,hlo,hhi⟩ :=
      profile_remainder existsMode realMode D axial R T hs hp hn
    obtain ⟨z,hz,hp',hre,him,_⟩ := D.upper_rep hs hp
    exact (rest l b hb z hz (hre.le.trans_lt hr) (by rwa [him]) (by rwa [him])
      (by rwa [him]) (by rwa [him])).excludes hp'
  rintro ⟨rfl,rfl⟩
  exact existsMode

end Reduction
