module
public import Coverage.Schedule
public import Contours.Angular

/-! Composition with the inherited angular profile. Outside the new
degree cap, the additional jet hypothesis stops at the Contours cap. -/
@[expose] public section
namespace Coverage

open ModeBounds Reduction
open Contours (CalibratedGauge Sector sector_penalties)

structure Angular (P : ℕ → ℂ → Prop) : Prop where
  old : Contours.Angular P
  added : ∀ r ∈ runs, r.Sweep P
  restricted : ∀ l, degreeCap ≤ l → l < directCap → ∀ s, HalfPlane s → s.re < 8.9 →
    (lowRatio.2:ℝ)*|s.im| < (lowRatio.1:ℝ)*L l →
    Nonempty (CalibratedGauge s (P l s) lowMetric lowVector)

theorem Angular.current {P : ℕ → ℂ → Prop} (R : Angular P)
    {l : ℕ} (hl : 2 ≤ l) (hu : l < 194) : RationalCurrent P l (cutoff l).1 (cutoff l).2 := by
  apply Charts.reduce_ratio (current_check ⟨l,hu⟩ hl)
  apply Charts.compose_valid (z := Contours.cutoff l) (R.old.current hl hu)
  intro v hv
  obtain ⟨r,hr,rfl⟩ := List.mem_map.mp hv
  have hr' := List.all_eq_true.mp weights_check r hr
  exact accepted hr' (R.added r hr)

theorem Angular.below {P : ℕ → ℂ → Prop} {r : ℂ} (R : Angular P) (D : Prior P r)
    {l n : ℕ} (hu : l < 194) (h : hit l n = true) {s : ℂ} (hs : HalfPlane s) (hp : P l s) :
    1000*|s.im| < n := by
  obtain ⟨hl,ha,hb,hc⟩ := ratio_meets_iff.mp h
  have ht := D.rational_cut (R.current hl hu) hl ha hb hs hp
  have hq : (0:ℝ) < (cutoff l).2 := by exact_mod_cast hb
  apply (mul_lt_mul_iff_left₀ hq).mp
  nlinarith only [ht,hc]

theorem Angular.band {P : ℕ → ℂ → Prop} {r : ℂ} (R : Angular P) (D : Prior P r)
    {l : ℕ} (h : degreeCap ≤ l) (hu : l < directCap)
    {s : ℂ} (hs : HalfPlane s) (hp : P l s) :
    (lowRatio.2:ℝ)*|s.im| < (lowRatio.1:ℝ)*L l := by
  obtain ⟨hl,_,hhi,hq,hc⟩ := band_check
  have hl' := hl.trans h
  have hu' := hu.trans_le hhi
  have hd := current_check ⟨l,hu'⟩ hl'
  have ht := D.rational_cut (R.current hl' hu') hl' hd.1 hd.2.1 hs hp
  have hn : (0:ℝ) < (cutoff l).2 := by exact_mod_cast hd.2.1
  have hq' : (0:ℝ) < lowRatio.2 := by exact_mod_cast hq
  have hk : ((cutoff l).1:ℝ) * lowRatio.2 ≤ (lowRatio.1:ℝ) * (cutoff l).2 := by
    exact_mod_cast hc ⟨l,hu'⟩ h hu
  have hL : 0 ≤ L l := by unfold L; positivity
  apply (mul_lt_mul_iff_right₀ hn).mp
  linarith only [mul_lt_mul_of_pos_left ht hq',mul_le_mul_of_nonneg_right hk hL]

theorem Angular.signed {P : ℕ → ℂ → Prop} {r : ℂ} (R : Angular P) (D : Prior P r)
    {l : ℕ} (h : degreeCap ≤ l) (hu : l < directCap)
    {s : ℂ} (hs : HalfPlane s) (hr : s.re < 8.9) (hp : P l s)
    {J : Type*} [Fintype J] {k : ℕ}
    (a : J → Sector k s ((lowRatio.1:ℝ)/lowRatio.2*L l))
    {κ Z G N : ℝ} (hk : 0 ≤ κ) (hz : 0 ≤ Z) (hg : Z ≤ G*N) :
    κ*(Z^2-G^2*N^2) + (∑ b, (a b).penalty) ≤ 0 := by
  apply sector_penalties a hs hr _ hk hz hg
  have hd : (0:ℝ) < lowRatio.2 := by exact_mod_cast band_check.2.2.2.1
  rw [div_mul_eq_mul_div, le_div_iff₀ hd,mul_comm]
  exact (R.band D h hu hs hp).le

theorem Angular.prior_degree {P : ℕ → ℂ → Prop} {r : ℂ} (R : Angular P) (D : Prior P r)
    {l : ℕ} {s : ℂ} (hs : HalfPlane s) (hp : P l s) : l < degreeCap := by
  by_contra! h
  have hu : l < directCap := R.old.prior_degree D hs hp
  rcases le_or_gt 8.9 s.re with hr|hr
  · exact gauge_iff.mp (D.strip.growth l s hr) hp
  exact (R.restricted l h hu s hs hr (R.band D h hu hs hp)).elim (fun G ↦ G.excludes hp)

theorem Angular.modulus {P : ℕ → ℂ → Prop} {r : ℂ} (R : Angular P) (D : Prior P r)
    {l : ℕ} {s : ℂ} (hs : HalfPlane s) (hp : P l s) : ‖s‖ < modulusCap :=
  R.old.modulus D hs hp

theorem Angular.parent_below {P : ℕ → ℂ → Prop} {r : ℂ} (R : Angular P) (D : Prior P r)
    {l n : ℕ} (hu : l < 194) (h : parentHit l n = true) {s : ℂ} (hs : HalfPlane s) (hp : P l s) :
    1000 * |s.im| < n := by
  simp only [parentHit,Bool.or_eq_true] at h
  rcases h with h|h
  · exact R.below D hu h hs hp
  have he : 1000*(modulusCap:ℝ) ≤ n := by exact_mod_cast of_decide_eq_true h
  linarith [Complex.abs_im_le_norm s,R.modulus D hs hp]

end Coverage
