module
public import Coverage.Resolution

/-! The new restricted gauge obligation is exactly the degree-99 one.
At degrees 94 to 98 the low frequencies are supplied by the contour
cover. All conclusions retain the old and new analytical inputs. -/
@[expose] public section
namespace Coverage
open ModeBounds Reduction
open Contours (CalibratedGauge Return Tape reach_strict)

variable {P A : ℕ → ℂ → Prop} {r : ℂ}

def Gauge99 (P : ℕ → ℂ → Prop) : Prop :=
  ∀ s, HalfPlane s → s.re < 8.9 → 10*|s.im| < 17*L 99 →
    Nonempty (CalibratedGauge s (P 99 s) 23 26)

theorem calibrated_range :
    degreeCap = 99 ∧ directCap = 100 ∧ lowRatio = (17,10) ∧
    lowMetric = 23 ∧ lowVector = 26 ∧ tailFrom = 2 := by decide

theorem restricted_degree (l : ℕ) : degreeCap ≤ l ∧ l < directCap ↔ l = 99 := by
  rw [calibrated_range.1,calibrated_range.2.1]
  omega

theorem angular_inputs :
    Angular P ↔ Contours.Angular P ∧ (∀ t ∈ runs, t.Sweep P) ∧ Gauge99 P := by
  constructor
  · intro R
    obtain ⟨hl,hu⟩ := (restricted_degree 99).mpr rfl
    exact ⟨R.old,R.added,by simpa [Gauge99,lowRatio,lowMetric,lowVector] using R.restricted 99 hl hu⟩
  rintro ⟨old,added,cap⟩
  refine ⟨old,added,?_⟩
  intro l hl hu
  obtain rfl := (restricted_degree l).mp ⟨hl,hu⟩
  simpa [Gauge99,lowRatio,lowMetric,lowVector] using cap

theorem tidal_span :
    Charts.sameRatio (17,10) (Charts.compose 99 (Contours.cutoff 99) [slab_tidal.slab]) := by
  decide

theorem tidal_99 (old : Contours.Angular P) (sweep : slab_tidal.Sweep P) :
    RationalCurrent P 99 17 10 := by
  apply Charts.reduce_ratio tidal_span
  apply Charts.compose_valid (z := Contours.cutoff 99) (old.current (by decide) (by decide))
  intro v hv
  obtain rfl := List.mem_singleton.mp hv
  exact accepted (List.all_eq_true.mp weights_check _ (by simp [runs])) sweep

/-- This part of the tail requires the tidal slab and no new contours. -/
theorem from_99 (D : Prior P r) (axial : AxialReduction A)
    (old : Contours.Angular P) (sweep : slab_tidal.Sweep P) (cap : Gauge99 P) :
    ∀ l, 99 ≤ l → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  intro l hl s hs
  refine ⟨?_,axial_exclusion axial l s hs⟩
  intro hp
  have hu : l < 100 := old.prior_degree D hs hp
  obtain rfl : l = 99 := by omega
  rcases le_or_gt 8.9 s.re with hr|hr
  · exact gauge_iff.mp (D.strip.growth 99 s hr) hp
  have ht := D.rational_cut (tidal_99 old sweep) (by decide) (by decide) (by decide) hs hp
  exact (cap s hs hr (by simpa using ht)).elim fun g ↦ g.excludes hp

theorem profile_upper : ∀ i : Fin 100, 94 ≤ i.val → cutoff i.val = (137,100) := by
  decide

theorem current_upper (R : Angular P) (l : ℕ) (hl : 94 ≤ l) (hu : l ≤ 99) :
    RationalCurrent P l 137 100 := by
  have hc := R.current (by omega : 2 ≤ l) (by omega)
  have he : cutoff l = (137,100) := profile_upper ⟨l,by omega⟩ hl
  rwa [he] at hc

theorem restricted_overlap (D : Prior P r) (R : Angular P)
    {s : ℂ} (hs : HalfPlane s) (hp : P 99 s) :
    100*|s.im| < 137*L 99 ∧ 10*|s.im| < 17*L 99 := by
  have ht := D.rational_cut (current_upper R 99 (by decide) (by decide))
    (by decide) (by decide) (by decide) hs hp
  norm_num at ht
  exact ⟨ht,by linarith [abs_nonneg s.im]⟩

/-- All degrees from two onward, including both parities of the physical problem. -/
theorem certified_from_two (D : Prior P r) (axial : AxialReduction A)
    (R : Angular P) (T : CertifiedTests P) :
    ∀ l, 2 ≤ l → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  rw [← calibrated_range.2.2.2.2.2]
  exact certified_tail D axial R T

/-- The extra contour inputs for the high-degree statement stop before
the sector cap and begin at two. In particular neither exceptional system
needs any new contour result for this implication. -/
structure RadiativeTests (P : ℕ → ℂ → Prop) : Prop where
  old : Contours.CertifiedTests P
  material : ∀ l, 2 ≤ l → l < 99 → ∀ v ∈ book l, v.passed = true →
    Return.ok l v = true → checked v.row = true → Nonempty (Tape P l v)

theorem CertifiedTests.radiative (T : CertifiedTests P) : RadiativeTests P :=
  ⟨T.old,fun l _ hl ↦ T.material l (by omega)⟩

theorem RadiativeTests.outside (T : RadiativeTests P) (D : Prior P r)
    {l : ℕ} (hl : 2 ≤ l) (hu : l < 99) {s : ℂ} (hs : HalfPlane s) (hp : P l s) :
    OutsideTiles l |s.im| := by
  obtain ⟨z,hz,hp',_,him,_⟩ := D.upper_rep hs hp
  rcases le_or_gt 8.9 z.re with hr|hr
  · exact False.elim (gauge_iff.mp (D.strip.growth l z hr) hp')
  intro b hb
  have ht : TileCovered P l b := by
    have hu' : l < 194 := by omega
    rcases (tiles_iff hu' b).mp hb with h|⟨v,hv,ok,rfl⟩
    · exact T.old.finite.tiles l hu' b h
    obtain ⟨test,good⟩ := entry_checked hu' hv
    obtain ⟨t⟩ := T.material l hl hu v hv ok test good
    exact t.covered
  by_contra! h
  exact (ht z hz hr.le (by rw [him]; exact h.1) (by rw [him]; exact h.2)).excludes hp'

theorem from_two_with_inputs (D : Prior P r) (axial : AxialReduction A)
    (old : Contours.Angular P) (new : ∀ t ∈ runs, t.Sweep P) (cap : Gauge99 P)
    (T : RadiativeTests P) :
    ∀ l, 2 ≤ l → ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  intro l hl s hs
  rcases lt_or_ge l 99 with hu|hu
  · refine ⟨?_,axial_exclusion axial l s hs⟩
    intro hp
    have hu' : l < 194 := by omega
    have ha := tail_check ⟨l,hu'⟩ hl
    have hc : ¬ degreeCap ≤ l := hu.not_ge
    simp only [finished,Bool.and_eq_true,Bool.or_eq_true,decide_eq_true_eq,
      hc,or_false] at ha
    have R : Angular P := angular_inputs.mpr ⟨old,new,cap⟩
    have hh := R.parent_below D hu' ha.2 hs hp
    rcases le_or_gt (1000*|s.im|) (Charts.anchor l:ℝ) with h|h
    · have h0 := (Charts.anchored D T.old.finite.old hu' s hs h hp).1
      omega
    have he := reach_strict (T.outside D hl hu hs hp) h
    rw [(grid_check.1 ⟨l,hu'⟩).1] at he
    exact he.not_ge hh.le
  exact from_99 D axial old (new _ (by simp [runs])) cap l hu s hs

theorem exceptional_windows (existsMode : P 0 r) (D : Prior P r)
    (axial : AxialReduction A) (T : CertifiedTests P) :
    (∀ s, HalfPlane s → |s.im| ≤ (ceiling 0:ℝ)/1000 → (P 0 s ↔ s = r) ∧ ¬ A 0 s) ∧
    (∀ s, HalfPlane s → |s.im| ≤ (ceiling 1:ℝ)/1000 → ¬ P 1 s ∧ ¬ A 1 s) := by
  constructor
  · intro s hs hi
    refine ⟨⟨fun hp ↦ ?_,fun h ↦ h.symm ▸ existsMode⟩,axial_exclusion axial 0 s hs⟩
    exact (T.finite.throughout D (by decide : 0 < 194) s hs (by linarith) hp).2
  intro s hs hi
  refine ⟨?_,axial_exclusion axial 1 s hs⟩
  intro hp
  exact Nat.one_ne_zero (T.finite.throughout D (by decide : 1 < 194) s hs (by linarith) hp).1

theorem exceptional_iff (existsMode : P 0 r) (realMode : r.im = 0)
    (D : Prior P r) (axial : AxialReduction A) (R : Angular P)
    (T : CertifiedTests P) (Z : ZoneInputs P) :
    (∀ l s, HalfPlane s → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s) ↔
    ((∀ s, HalfPlane s → 0 < s.im → Residual 0 s → ¬ P 0 s) ∧
     (∀ s, HalfPlane s → 0 < s.im → Residual 1 s → ¬ P 1 s)) := by
  rw [spectrum_iff existsMode realMode D axial R T Z]
  constructor
  · exact fun h ↦ ⟨h 0,h 1⟩
  rintro ⟨h0,h1⟩ l s hs hi h
  rcases l with _ | _ | l
  · exact h0 s hs hi h
  · exact h1 s hs hi h
  exact (certified_from_two D axial R T (l+2) (by omega) s hs).1

end Coverage
