module
public import Reduction.Classification

/-! Conditional consequences useful before the entire upper table is filled. -/
@[expose] public section
namespace Reduction

open ModeBounds

noncomputable def lowerEdge (l : ℕ) : ℝ :=
  if l < 16 then 15.495 else if l < 28 then 15.63 else 15.74

noncomputable def height (l : ℕ) : ℝ :=
  if l = 0 then 29.70 else if l = 1 then 45.64 else
  if l < 16 then 40.485 else if l < 28 then 40.89 else if l < 108 then 41.22 else 29.70

theorem height_lower (l : ℕ) : 29.70 ≤ height l := by
  unfold height
  split_ifs <;> norm_num

/-- Required only at degrees 2 through 107. -/
def First (P : ℕ → ℂ → Prop) (l : ℕ) : Prop :=
  ∀ s, HalfPlane s → s.re < 8.9 → lowerEdge l < s.im → s.im ≤ height l → Counted s (P l s)

theorem Prior.upper_rep {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    {l : ℕ} {s : ℂ} (hs : HalfPlane s) (hp : P l s) :
    ∃ z, HalfPlane z ∧ P l z ∧ z.re = s.re ∧ z.im = |s.im| ∧ ‖z‖ = ‖s‖ := by
  rcases le_or_gt 0 s.im with hi|hi
  · exact ⟨s,hs,hp,rfl,(abs_of_nonneg hi).symm,rfl⟩
  exact ⟨star s, by simpa [HalfPlane] using hs, D.reflect l s hs hi hp,
    by simp, by simp [abs_of_neg hi], by simp⟩

theorem first_modulus {s : ℂ} (hs : HalfPlane s) (hr : s.re < 8.9)
    (hi : |s.im| ≤ 29.70) : ‖s‖ ≤ 35 := by
  unfold HalfPlane at hs
  obtain ⟨hl,hu⟩ := abs_le.mp hi
  have hx : s.re^2 ≤ (8.9:ℝ)^2 := by nlinarith
  have hy : s.im^2 ≤ (29.7:ℝ)^2 := by nlinarith
  apply le_of_sq_le_sq _ (by norm_num)
  rw [Complex.sq_norm, Complex.normSq_apply]
  nlinarith only [hx,hy]

/-- At each degree separately, a first rectangle extends the old strip
through the closed top of that rectangle. -/
theorem Prior.first_height {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    {l : ℕ} (grid : 2 ≤ l → l < 108 → First P l)
    {s : ℂ} (hs : HalfPlane s) (hi : |s.im| ≤ height l) (hp : P l s) : l = 0 ∧ s = r := by
  rcases le_or_gt |s.im| 15.495 with hlo|hlo
  · exact (D.strip.cover l s hs hlo).classify hp
  rcases le_or_gt 8.9 s.re with hr|hr
  · exact False.elim (gauge_iff.mp (D.strip.growth l s hr) hp)
  obtain ⟨z,hz,hp',hre,him,_⟩ := D.upper_rep hs hp
  have ht := him.le.trans hi
  have hbot := hlo.trans_le him.ge
  have hright := hre.le.trans_lt hr
  by_cases h0 : l = 0
  · subst l
    exact False.elim ((D.mono z hz hright.le hbot (by norm_num [height] at ht ⊢; exact ht)).excludes hp')
  by_cases h1 : l = 1
  · subst l
    exact False.elim ((D.dip z hz hright.le hbot (by simpa [height] using ht)).excludes hp')
  rcases le_or_gt 108 l with h108|h108
  · have hh : height l = 29.70 := by
      simp [height, h0, h1, show ¬ l < 16 by omega, show ¬ l < 28 by omega, h108.not_gt]
    rw [hh] at hi
    exact False.elim (gauge_iff.mp (D.strip.capped l s hs h108 (first_modulus hs hr hi)) hp)
  rcases lt_or_ge (lowerEdge l) z.im with he|he
  · exact False.elim ((grid (by omega) h108 z hz hright he ht).excludes hp')
  rw [him] at he
  unfold lowerEdge at he
  split at he
  · exact False.elim (hlo.not_ge he)
  next h16 =>
    rcases le_or_gt 8.45 s.re with hx|hx
    · exact False.elim (gauge_iff.mp (D.strip.right l s (by omega) hx) hp)
    split at he
    · exact (D.strip.second l s hs (by omega) (by omega) hx.le he).classify hp
    exact (D.strip.third l s hs (by omega) h108 hr.le he).classify hp

theorem first_strip {P A : ℕ → ℂ → Prop} {r : ℂ}
    (existsMode : P 0 r) (D : Prior P r) (axial : AxialReduction A)
    (grid : ∀ l, 2 ≤ l → l < 108 → First P l) :
    ∀ l s, HalfPlane s → |s.im| ≤ 29.70 → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  intro l s hs hi
  refine ⟨⟨D.first_height (grid l) hs (hi.trans (height_lower l)), ?_⟩,
    axial_exclusion axial l s hs⟩
  rintro ⟨rfl,rfl⟩
  exact existsMode

/-- Upper bounds for a hypothetical additional polar mode. The strict
angular cut uses the current. The first-rectangle test is optional. -/
def Residual (P : ℕ → ℂ → Prop) (l : ℕ) (s : ℂ) : Prop :=
  l < 194 ∧ ‖s‖ < 945 ∧ s.re < 8.9 ∧ (16 ≤ l → s.re < 8.45) ∧
  (2 ≤ l → |s.im| < 40*L l) ∧ ((2 ≤ l → l < 108 → First P l) → height l < |s.im|) ∧
  ∃ g ∈ plan, g.first ≤ l ∧ l < g.stop ∧ (g.start:ℝ) < 1000*|s.im| ∧
    (0 < g.cap → (g.cap:ℝ) < ‖s‖) ∧
    ∃ b ∈ g.bands, (b.lo:ℝ) ≤ 1000*|s.im| ∧ 1000*|s.im| ≤ b.hi

theorem residual {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) (curr : UniformCurrent P)
    (realMode : r.im = 0) {l : ℕ} {s : ℂ} (hs : HalfPlane s) (hp : P l s)
    (hne : ¬ (l = 0 ∧ s = r)) : Residual P l s := by
  have h : ¬ (194 ≤ l ∨ 945 ≤ ‖s‖) := fun h ↦ gauge_iff.mp (D.degree_or_radius l s hs h) hp
  push Not at h
  have hr : s.re < 8.9 := lt_of_not_ge fun h ↦ gauge_iff.mp (D.strip.growth l s h) hp
  have hlo : 15.495 < |s.im| := lt_of_not_ge fun h ↦ hne ((D.strip.cover l s hs h).classify hp)
  obtain ⟨z,hz,hp',hre,him,hn⟩ := D.upper_rep hs hp
  have hright := hre.le.trans_lt hr
  refine ⟨h.1,h.2,hr,fun hl ↦ lt_of_not_ge fun he ↦ gauge_iff.mp (D.strip.right l s hl he) hp,
    ?_, fun grid ↦ lt_of_not_ge fun hh ↦ hne (D.first_height grid hs hh hp), ?_⟩
  · intro hl
    apply lt_of_not_ge
    intro ht
    obtain ⟨a,b,c,d⟩ := parameters (show High l z from ⟨hl, ht.trans him.ge⟩)
    exact no_current (curr l z hz hright.le hl a b c d hp')
  obtain ⟨g,hg,hl,hu⟩ := find_family plan_check.1 (Nat.zero_le _) h.1
  have hstart : (g.start:ℝ) < 1000*|s.im| := by
    apply lt_of_not_ge
    intro ht
    obtain ⟨_,e⟩ := D.base hg hl hu hz hright (him ▸ abs_nonneg s.im)
      (by rw [him]; exact ht) hp'
    rw [e, realMode] at him
    linarith
  have hc := plan_valid hg
  simp only [Family.valid, Bool.and_eq_true] at hc
  refine ⟨g,hg,hl,hu,hstart,fun he ↦ lt_of_not_ge fun hx ↦
    gauge_iff.mp (D.caps g hg he l s hs hl hx) hp, ?_⟩
  exact find_band hc.1.1 hstart.le (by linarith [Complex.abs_im_le_norm s, h.2])

end Reduction
