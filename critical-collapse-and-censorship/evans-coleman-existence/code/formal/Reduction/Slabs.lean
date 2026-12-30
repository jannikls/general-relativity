module
public import Reduction.Parents

/-! A rational angular cutoff at a fixed degree. Separate interval
witnesses may use different currents on adjacent ratio intervals. -/
@[expose] public section
namespace Reduction

open ModeBounds

def Slab (P : ℕ → ℂ → Prop) (l : ℕ) (a b : ℝ) : Prop :=
  ∀ s, HalfPlane s → s.re ≤ 8.9 → 0 < s.im →
    a ≤ L l / s.im → L l / s.im ≤ b → P l s → NonzeroCurrent

def RationalCurrent (P : ℕ → ℂ → Prop) (l p q : ℕ) : Prop :=
  Slab P l 0 ((q:ℝ)/p)

theorem Slab.join {P : ℕ → ℂ → Prop} {l : ℕ} {a b c d : ℝ}
    (left : Slab P l a b) (right : Slab P l c d) (overlap : c ≤ b) : Slab P l a d := by
  intro s hs hr hi ha hd
  rcases le_or_gt (L l / s.im) b with h|h
  · exact left s hs hr hi ha h
  exact right s hs hr hi (overlap.trans h.le) hd

theorem ScaledCurrent.specialize {P : ℕ → ℂ → Prop} {m C l : ℕ}
    (curr : ScaledCurrent P m C) (hm : 2 ≤ m) (hl : m ≤ l) : RationalCurrent P l C 1 := by
  intro s hs hr hi _ he
  have ha : (2:ℝ) ≤ m := by exact_mod_cast hm
  have hb : (m:ℝ) ≤ l := by exact_mod_cast hl
  have hL : L m ≤ L l := Real.sqrt_le_sqrt (by nlinarith)
  have h0 : 0 < L m := Real.sqrt_pos.mpr (by nlinarith)
  have hp := h0.trans_le hL
  exact curr l s hs hr hl (by positivity) (one_div_le_one_div_of_le h0 hL)
    (div_pos hp hi) (by simpa using he)

theorem Prior.rational_cut {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    {l p q : ℕ} (curr : RationalCurrent P l p q) (hl : 2 ≤ l)
    (hp : 0 < p) (hq : 0 < q) {s : ℂ} (hs : HalfPlane s) (mode : P l s) :
    (q:ℝ)*|s.im| < (p:ℝ)*L l := by
  have hl' : (2:ℝ) ≤ l := by exact_mod_cast hl
  have ht : 0 < L l := Real.sqrt_pos.mpr (by nlinarith)
  have hp' : (0:ℝ) < p := by exact_mod_cast hp
  have hq' : (0:ℝ) < q := by exact_mod_cast hq
  obtain ⟨z,hz,hpZ,_,him,_⟩ := D.upper_rep hs mode
  rcases le_or_gt 8.9 z.re with hr|hr
  · exact False.elim (gauge_iff.mp (D.strip.growth l z hr) hpZ)
  apply lt_of_not_ge
  intro h
  rw [← him] at h
  have hi := pos_of_mul_pos_right ((mul_pos hp' ht).trans_le h) hq'.le
  have he : L l / z.im ≤ (q:ℝ)/p := by
    rw [div_le_div_iff₀ hi hp', mul_comm]
    exact h
  exact no_current (curr z hz hr.le hi (div_pos ht hi).le he hpZ)

def ratioMeets (l p q n : ℕ) : Bool :=
  decide (2 ≤ l ∧ 0 < p ∧ 0 < q ∧ (1000*p)^2*l*(l+1) ≤ (n*q)^2)

theorem ratio_meets_iff {l p q n : ℕ} : ratioMeets l p q n = true ↔
    2 ≤ l ∧ 0 < p ∧ 0 < q ∧ 1000*(p:ℝ)*L l ≤ (n:ℝ)*q := by
  simp only [ratioMeets, decide_eq_true_eq]
  have hsq : (1000*(p:ℝ)*L l)^2 = (1000*(p:ℝ))^2*l*(l+1) := by
    unfold L
    rw [mul_pow, Real.sq_sqrt (by positivity)]
    ring
  refine and_congr_right fun _ ↦ and_congr_right fun _ ↦ and_congr_right fun _ ↦ ?_
  conv_rhs => rw [← sq_le_sq₀ (by unfold L; positivity) (by positivity), hsq]
  norm_cast

theorem rational_degree {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) (axial : AxialReduction A)
    {l p q n : ℕ} (curr : RationalCurrent P l p q) (cut : ratioMeets l p q n = true)
    (cover : Through P r l n) : ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  obtain ⟨hl,hp,hq,hb⟩ := ratio_meets_iff.mp cut
  intro s hs
  refine ⟨fun mode ↦ ?_, axial_exclusion axial l s hs⟩
  have ht := D.rational_cut curr hl hp hq hs mode
  have hq' : (0:ℝ) < q := by exact_mod_cast hq
  have hi : 1000*|s.im| ≤ n := by
    apply (mul_le_mul_iff_left₀ hq').mp
    nlinarith only [ht,hb]
  have he := (cover s hs hi mode).1
  omega

def numerator (l : ℕ) : ℕ := if l ≤ 6 then 89 else if l ≤ 8 then 68 else 11
def denominator (l : ℕ) : ℕ := if l ≤ 8 then 5 else 1

theorem ratio_overlaps : ∀ i : Fin 11, 5 ≤ i.val →
    ratioMeets i.val (numerator i.val) (denominator i.val) 115455 = true := by
  decide

/-- At each degree separately only a full ratio cover at that degree
and four upper tiles after the first rectangle are required. -/
theorem degree_five_to_ten {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) {l : ℕ} (hl : 5 ≤ l) (hu : l ≤ 10)
    (grid : First P l) (tiles : ∀ b ∈ secondTiles, TileCovered P l b)
    (curr : RationalCurrent P l (numerator l) (denominator l)) :
    ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s :=
  rational_degree D axial curr (ratio_overlaps ⟨l, by omega⟩ hl)
    (D.second_chain (by omega) hu grid tiles)

end Reduction
