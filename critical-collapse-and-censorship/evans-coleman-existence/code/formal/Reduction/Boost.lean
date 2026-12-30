module
public import Reduction.Cut
public import Reduction.Tiles

/-! Independent current reduction for any validated degree floor m and
frequency coefficient C. No numerical success is built into this interface. -/
@[expose] public section
namespace Reduction

open ModeBounds

def ScaledCurrent (P : ℕ → ℂ → Prop) (m C : ℕ) : Prop :=
  ∀ l s, HalfPlane s → s.re ≤ 8.9 → m ≤ l → 0 < 1 / L l →
    1 / L l ≤ 1 / L m → 0 < L l / s.im → L l / s.im ≤ 1/(C:ℝ) →
    P l s → NonzeroCurrent

theorem scaled_parameters {l m C : ℕ} {s : ℂ} (hm : 2 ≤ m) (hc : 0 < C) (hl : m ≤ l)
    (h : (C:ℝ)*L l ≤ s.im) :
    0 < 1 / L l ∧ 1 / L l ≤ 1 / L m ∧ 0 < L l / s.im ∧ L l / s.im ≤ 1/(C:ℝ) := by
  have ha : (2:ℝ) ≤ m := by exact_mod_cast hm
  have hb : (m:ℝ) ≤ l := by exact_mod_cast hl
  have hc' : (0:ℝ) < C := by exact_mod_cast hc
  have hL : L m ≤ L l := Real.sqrt_le_sqrt (by nlinarith)
  have h0 : 0 < L m := Real.sqrt_pos.mpr (by nlinarith)
  have hp := h0.trans_le hL
  have hs := (mul_pos hc' hp).trans_le h
  refine ⟨by positivity, one_div_le_one_div_of_le h0 hL, by positivity, ?_⟩
  rw [div_le_div_iff₀ hs hc', one_mul, mul_comm]
  exact h

theorem boost_support {x : ℝ} (hl : 1/10 ≤ x) (hu : x ≤ 5/6) :
    0.17 < Real.sqrt 3*x ∧ Real.sqrt 3*x < 1.45 := by
  have hs := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)
  have hp := Real.sqrt_nonneg 3
  have ha : 1.7 < Real.sqrt 3 := by nlinarith
  have hb : Real.sqrt 3 < 1.74 := by nlinarith
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left hl hp]
  · nlinarith [mul_le_mul_of_nonneg_left hu hp]

/-- The modified acoustic denominator after removing the pole.
The scalar shear bound follows from the anchor values and 0 ≤ χ ≤ 1. -/
theorem boost_separation {y d η g : ℝ} (hy : 0.17 < y) (hu : y < 1.45)
    (hd : 1/3 < d) (he : 0 ≤ η) (hm : η ≤ 1/16)
    (hg : |g| ≤ 1.25 + 5*|1-y|) :
    0 < d*y - η^2*g*(1-y^2) := by
  have h1 : |1-y| ≤ 0.83 := abs_le.mpr ⟨by linarith, by linarith⟩
  have h2 : |1-y^2| ≤ 1.11 := abs_le.mpr ⟨by nlinarith, by nlinarith⟩
  have h3 : |g| ≤ 5.4 := by linarith
  have h4 : η^2 ≤ (1/16:ℝ)^2 := pow_le_pow_left₀ he hm 2
  have h5 : d*y > 0.05 := by nlinarith
  have heq : |η^2*g*(1-y^2)| ≤ (1/16:ℝ)^2*5.4*1.11 := by
    rw [abs_mul, abs_mul, abs_of_nonneg (sq_nonneg _)]
    exact mul_le_mul (mul_le_mul h4 h3 (abs_nonneg _) (by norm_num)) h2
      (abs_nonneg _) (by norm_num)
  linarith [le_abs_self (η^2*g*(1-y^2))]

theorem Prior.scaled_cut {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    {l m C : ℕ} (curr : ScaledCurrent P m C) (hm : 2 ≤ m) (hc : 0 < C) (hl : m ≤ l)
    {s : ℂ} (hs : HalfPlane s) (hp : P l s) : |s.im| < (C:ℝ) * L l := by
  obtain ⟨z,hz,hp',_,him,_⟩ := D.upper_rep hs hp
  rcases le_or_gt 8.9 z.re with hr|hr
  · exact False.elim (gauge_iff.mp (D.strip.growth l z hr) hp')
  apply lt_of_not_ge
  intro h
  obtain ⟨a,b,c,d⟩ := scaled_parameters (s := z) hm hc hl (h.trans him.ge)
  exact no_current (curr l z hz hr.le hl a b c d hp')

/-- Integer comparison with a threshold at height n/1000. -/
def meets (m C l n : ℕ) : Bool :=
  decide (2 ≤ m ∧ 0 < C ∧ m ≤ l ∧ (1000*C)^2*l*(l+1) ≤ n^2)

theorem meets_iff {m C l n : ℕ} : meets m C l n = true ↔
    2 ≤ m ∧ 0 < C ∧ m ≤ l ∧ 1000*(C:ℝ)*L l ≤ n := by
  simp only [meets, decide_eq_true_eq]
  have hsq : (1000*(C:ℝ)*L l)^2 = (1000*(C:ℝ))^2*l*(l+1) := by
    unfold L
    rw [mul_pow, Real.sq_sqrt (by positivity)]
    ring
  refine and_congr_right fun _ ↦ and_congr_right fun _ ↦ and_congr_right fun _ ↦ ?_
  conv_rhs => rw [← sq_le_sq₀ (by unfold L; positivity) (by positivity), hsq]
  norm_cast

theorem Prior.below_cutoff {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    {l m C n : ℕ} (curr : ScaledCurrent P m C) (cut : meets m C l n = true)
    {s : ℂ} (hs : HalfPlane s) (hp : P l s) : 1000*|s.im| < n := by
  obtain ⟨hm,hc,hl,hh⟩ := meets_iff.mp cut
  linarith [D.scaled_cut curr hm hc hl hs hp]

abbrev Runs := List (ℕ × ℕ)

def ValidRuns (P : ℕ → ℂ → Prop) (runs : Runs) : Prop :=
  ∀ v ∈ runs, 2 ≤ v.1 ∧ 0 < v.2 ∧ ScaledCurrent P v.1 v.2

def BelowRuns (runs : Runs) (l : ℕ) (s : ℂ) : Prop :=
  ∀ v ∈ runs, v.1 ≤ l → |s.im| < (v.2:ℝ)*L l

theorem Prior.below_runs {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    {runs : Runs} (cert : ValidRuns P runs) {l : ℕ} {s : ℂ} (hs : HalfPlane s) (hp : P l s) :
    BelowRuns runs l s := by
  intro v hv hl
  obtain ⟨hm,hc,curr⟩ := cert v hv
  exact D.scaled_cut curr hm hc hl hs hp

/-- Each row may be supplied by a count, a current, or an overlap of
the two. n is the height already classified, in thousandths. -/
def rowCovered (runs : Runs) (l n : ℕ) (b : Band) : Bool :=
  decide (b.hi ≤ n) || runs.any (fun v ↦ meets v.1 v.2 l b.lo || meets v.1 v.2 l n)

theorem Prior.merge_row {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    {runs : Runs} (cert : ValidRuns P runs) {l n : ℕ} {b : Band} (base : Through P r l n)
    (ok : rowCovered runs l n b = true) {s : ℂ} (hs : HalfPlane s)
    (hlo : (b.lo:ℝ) ≤ 1000*|s.im|) (hhi : 1000*|s.im| ≤ b.hi) (hp : P l s) :
    l = 0 ∧ s = r := by
  simp only [rowCovered, Bool.or_eq_true, decide_eq_true_eq, List.any_eq_true] at ok
  rcases ok with h|⟨v,hv,h|h⟩
  · exact base s hs (hhi.trans (by exact_mod_cast h)) hp
  · exact False.elim ((D.below_cutoff (cert v hv).2.2 h hs hp).not_ge hlo)
  exact base s hs (D.below_cutoff (cert v hv).2.2 h hs hp).le hp

/-- A further current can reduce the required domains of the counts
without changing any of the inherited geometry or scalar arguments. -/
theorem spectrum_with_runs {P A : ℕ → ℂ → Prop} {r : ℂ}
    (existsMode : P 0 r) (growth : 0 < r.re) (realMode : r.im = 0)
    (D : Prior P r) (axial : AxialReduction A) (curr : UniformCurrent P)
    {runs : Runs} (cert : ValidRuns P runs)
    (counts : UpperTable (fun l s ↦ BelowRuns runs l s → ¬ High l s → Counted s (P l s))) :
    (0 < r.re ∧ P 0 r) ∧ ∀ l s, HalfPlane s →
      (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  refine ⟨⟨growth,existsMode⟩, ?_⟩
  intro l s hs
  refine ⟨⟨?_, ?_⟩, axial_exclusion axial l s hs⟩
  · intro hp
    by_contra hn
    obtain ⟨_,_,hr,_,cut,_,g,hg,hl,hu,_,_,b,hb,hlo,hhi⟩ := residual D curr realMode hs hp hn
    obtain ⟨z,hz,hp',hre,him,_⟩ := D.upper_rep hs hp
    have hc := counts g hg b hb l hl hu z hz (hre.le.trans_lt hr)
      (by rw [him]; exact hlo) (by rw [him]; exact hhi) (D.below_runs cert hz hp')
    exact (hc (fun h ↦ (cut h.1).not_ge (h.2.trans him.le))).excludes hp'
  rintro ⟨rfl,rfl⟩
  exact existsMode

end Reduction
