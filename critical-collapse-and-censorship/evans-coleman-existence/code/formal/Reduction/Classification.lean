module
public import ModeBounds.Strip
public import Reduction.Flux
public import Reduction.Geometry

/-!
Physical interface for the table. The construction of each Count,
the matching reduction and the current data are external hypotheses.
Neither the table geometry nor the logical interface produces those
analytic objects.
-/
@[expose] public section
namespace Reduction

open ModeBounds

/-- Scope check on the old interface. Existential gauge data without
an independent construction can encode the desired conclusion. -/
theorem gauge_iff {s : ℂ} {physical : Prop} :
    Nonempty (GaugeProblem s physical) ↔ ¬ physical := by
  constructor
  · rintro ⟨G⟩
    exact G.excludes
  intro hn
  exact ⟨{
    dim := 0
    equations := 0
    size := le_rfl
    L := 0
    rhs := 0
    vector := fun _ _ h ↦ False.elim (h (Subsingleton.elim _ _))
    metric := fun _ _ h ↦ False.elim (hn h)
  }⟩

noncomputable def L (l : ℕ) : ℝ := Real.sqrt ((l:ℝ)*((l:ℝ)+1))
def High (l : ℕ) (s : ℂ) : Prop := 2 ≤ l ∧ 40*L l ≤ s.im

theorem parameters {l : ℕ} {s : ℂ} (h : High l s) :
    0 < 1 / L l ∧ 1 / L l ≤ 1 / Real.sqrt 6 ∧ 0 < L l / s.im ∧ L l / s.im ≤ 1/40 := by
  have hl : (2:ℝ) ≤ l := by exact_mod_cast h.1
  have hL : Real.sqrt 6 ≤ L l := Real.sqrt_le_sqrt (by nlinarith)
  have hp : 0 < L l := lt_of_lt_of_le (by positivity) hL
  have hi := h.2
  have hs : 0 < s.im := by linarith
  exact ⟨by positivity, one_div_le_one_div_of_le (by positivity) hL, by positivity,
    (div_le_iff₀ hs).mpr (by linarith)⟩

def Counted (s : ℂ) (physical : Prop) : Prop :=
  ∃ B : Count, B.known = ∅ ∧ s ∈ B.region.K ∧ (physical → B.f s = 0)

theorem Counted.excludes {s : ℂ} {physical : Prop} (h : Counted s physical) : ¬ physical := by
  obtain ⟨B,he,hs,hp⟩ := h
  exact fun p ↦ B.no_zero he s hs (hp p)

structure Prior (P : ℕ → ℂ → Prop) (r : ℂ) : Prop where
  strip : StripData P r
  degree_or_radius : ∀ l s, HalfPlane s → 194 ≤ l ∨ 945 ≤ ‖s‖ →
    Nonempty (GaugeProblem s (P l s))
  caps : ∀ g ∈ plan, 0 < g.cap → ∀ l s, HalfPlane s → g.first ≤ l → ‖s‖ ≤ g.cap →
    Nonempty (GaugeProblem s (P l s))
  mono : ∀ s, HalfPlane s → s.re ≤ 8.9 → 15.495 < s.im → s.im ≤ 29.7 → Counted s (P 0 s)
  dip : ∀ s, HalfPlane s → s.re ≤ 8.9 → 15.495 < s.im → s.im ≤ 45.64 → Counted s (P 1 s)
  reflect : ∀ l s, HalfPlane s → s.im < 0 → P l s → P l (star s)

/-- Each point above the base must use a certified count or the high
frequency current. It is legal to use counts throughout. -/
def UpperTable (need : ℕ → ℂ → Prop) : Prop :=
  ∀ g ∈ plan, ∀ b ∈ g.bands, ∀ l, g.first ≤ l → l < g.stop → ∀ s, HalfPlane s →
    s.re < 8.9 → (b.lo:ℝ) ≤ 1000*s.im → 1000*s.im ≤ b.hi → need l s

def Solved (P : ℕ → ℂ → Prop) (l : ℕ) (s : ℂ) : Prop :=
  Counted s (P l s) ∨ (High l s ∧ (P l s → NonzeroCurrent))

theorem Solved.excludes {P : ℕ → ℂ → Prop} {l : ℕ} {s : ℂ} (h : Solved P l s) :
    ¬ P l s := by
  rcases h with hc|⟨_,hk⟩
  · exact hc.excludes
  exact fun p ↦ no_current (hk p)

def UniformCurrent (P : ℕ → ℂ → Prop) : Prop :=
  ∀ l s, HalfPlane s → s.re ≤ 8.9 → 2 ≤ l → 0 < 1 / L l →
      1 / L l ≤ 1 / Real.sqrt 6 → 0 < L l / s.im → L l / s.im ≤ 1/40 →
      P l s → NonzeroCurrent

/-- A sufficient way to fill the table. The residual counts can cover
smaller boxes after cutting at the angular threshold. -/
theorem table_from_current {P : ℕ → ℂ → Prop}
    (curr : UniformCurrent P)
    (counts : UpperTable (fun l s ↦ ¬ High l s → Counted s (P l s))) :
    UpperTable (Solved P) := by
  intro g hg b hb l hl hu s hs hr hlo hhi
  by_cases h : High l s
  · obtain ⟨a,b,c,d⟩ := parameters h
    exact Or.inr ⟨h, curr l s hs hr.le h.1 a b c d⟩
  exact Or.inl (counts g hg b hb l hl hu s hs hr hlo hhi h)

theorem base_modulus {g : Family} {s : ℂ} (hs : HalfPlane s) (hr : s.re ≤ 8.9)
    (hi : 0 ≤ s.im) (h : 1000*s.im ≤ g.start)
    (hc : g.start^2 + 8900^2 ≤ (1000*g.cap)^2) : ‖s‖ ≤ g.cap := by
  have hx : (g.start:ℝ)^2 + 8900^2 ≤ (1000*(g.cap:ℝ))^2 := by exact_mod_cast hc
  unfold HalfPlane at hs
  have h1 : s.re^2 ≤ (8.9:ℝ)^2 := by nlinarith
  have h2 : (1000*s.im)^2 ≤ (g.start:ℝ)^2 :=
    pow_le_pow_left₀ (by positivity) h 2
  apply le_of_sq_le_sq _ (by positivity)
  rw [Complex.sq_norm, Complex.normSq_apply]
  nlinarith only [h1,h2,hx]

theorem Prior.base {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    {g : Family} (hg : g ∈ plan) {l : ℕ} (hl : g.first ≤ l) (hu : l < g.stop)
    {s : ℂ} (hs : HalfPlane s) (hr : s.re < 8.9) (hi : 0 ≤ s.im)
    (ht : 1000*s.im ≤ g.start) (hp : P l s) : l = 0 ∧ s = r := by
  have h := plan_valid hg
  simp only [Family.valid, Bool.and_eq_true, decide_eq_true_eq] at h
  rcases h.2 with ⟨_,hcase⟩|⟨hc,hm⟩
  · have hs' : s.im = |s.im| := (abs_of_nonneg hi).symm
    rcases le_or_gt s.im 15.495 with hlo|hlo
    · exact (D.strip.cover l s hs (hs' ▸ hlo)).classify hp
    rcases hcase with ⟨a,b,c⟩|⟨a,b,c⟩|⟨_,c⟩|⟨a,b,c⟩|⟨a,b,c⟩
    all_goals have hx0 := (Nat.cast_le (α := ℝ)).mpr c
    all_goals push_cast at hx0
    · have he : l = 0 := by omega
      subst l
      exact False.elim ((D.mono s hs hr.le hlo (by linarith)).excludes hp)
    · have he : l = 1 := by omega
      subst l
      exact False.elim ((D.dip s hs hr.le hlo (by linarith)).excludes hp)
    · exfalso
      linarith
    · rcases le_or_gt 8.45 s.re with hx|hx
      · exact False.elim (gauge_iff.mp (D.strip.right l s (by omega) hx) hp)
      exact (D.strip.second l s hs (by omega) (by omega) hx.le (by linarith)).classify hp
    exact (D.strip.third l s hs (by omega) (by omega) hr.le (by linarith)).classify hp
  exact False.elim (gauge_iff.mp (D.caps g hg hc l s hs hl (base_modulus hs hr.le hi ht hm)) hp)

theorem Prior.positive {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (table : UpperTable (Solved P)) {l : ℕ} {s : ℂ}
    (hs : HalfPlane s) (hi : 0 ≤ s.im) (hp : P l s) : l = 0 ∧ s = r := by
  by_cases h : 194 ≤ l ∨ 945 ≤ ‖s‖
  · exact False.elim (gauge_iff.mp (D.degree_or_radius l s hs h) hp)
  push Not at h
  rcases le_or_gt 8.9 s.re with hr|hr
  · exact False.elim (gauge_iff.mp (D.strip.growth l s hr) hp)
  obtain ⟨g,hg,hl,hu⟩ := find_family plan_check.1 (Nat.zero_le _) h.1
  rcases le_or_gt (1000*s.im) (g.start:ℝ) with ht|ht
  · exact D.base hg hl hu hs hr hi ht hp
  have hc := plan_valid hg
  simp only [Family.valid, Bool.and_eq_true] at hc
  have hs' := (le_abs_self s.im).trans (Complex.abs_im_le_norm s)
  obtain ⟨b,hb,hlo,hhi⟩ := find_band hc.1.1 ht.le (by linarith [h.2])
  exact False.elim ((table g hg b hb l hl hu s hs hr hlo hhi).excludes hp)

/-- All degrees and all frequencies, conditional on the specified
physical and arithmetic inputs. -/
theorem spectrum {P A : ℕ → ℂ → Prop} {r : ℂ}
    (existsMode : P 0 r) (growth : 0 < r.re) (realMode : r.im = 0)
    (D : Prior P r) (table : UpperTable (Solved P)) (axial : AxialReduction A) :
    (0 < r.re ∧ P 0 r) ∧ ∀ l s, HalfPlane s →
      (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  refine ⟨⟨growth,existsMode⟩, ?_⟩
  intro l s hs
  refine ⟨⟨?_, ?_⟩, axial_exclusion axial l s hs⟩
  · intro hp
    rcases le_or_gt 0 s.im with hi|hi
    · exact D.positive table hs hi hp
    have hc : HalfPlane (star s) := by simpa [HalfPlane] using hs
    have ht : 0 ≤ (star s).im := by simpa using hi.le
    obtain ⟨hl,he⟩ := D.positive table hc ht (D.reflect l s hs hi hp)
    have hneg := congrArg Complex.im he
    simp [realMode] at hneg
    exact False.elim (hi.ne hneg)
  rintro ⟨rfl,rfl⟩
  exact existsMode

end Reduction
