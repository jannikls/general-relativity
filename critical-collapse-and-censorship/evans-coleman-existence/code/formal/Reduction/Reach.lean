module
public import Reduction.Boost

/-! Second bands at degrees three through ten, with an additional
two-tile continuation at degree three. -/
@[expose] public section
namespace Reduction

open ModeBounds

def secondTiles : List Band :=
  [⟨40485, 59200, 20768⟩, ⟨59200, 78000, 20845⟩,
   ⟨78000, 96800, 20845⟩, ⟨96800, 115455, 20714⟩]

def thirdTail : List Band := [⟨115455, 127000, 14640⟩, ⟨127000, 138565, 14656⟩]
def thirdTiles : List Band := secondTiles ++ thirdTail

def extraPlan : List (ℕ × Band) :=
  thirdTiles.map (Prod.mk 3) ++
  [4,5,6,7,8,9,10].flatMap (fun l ↦ secondTiles.map (Prod.mk l))

theorem reach_check : extraPlan.length = 34 ∧
    extraPlan.all (fun v ↦ v.2.valid) = true ∧
    linked 115455 40485 secondTiles = true ∧ linked 138565 40485 thirdTiles = true ∧
    linked 96800 40485 (secondTiles.take 3) = true := by
  decide

theorem extra_gap {l : ℕ} {b : Band} (hb : (l,b) ∈ extraPlan)
    {d : ℝ} (hd : 0 ≤ d) (hu : d ≤ 1.480741)
    {μ z : ℂ} (hre : μ.re ≤ 0) (him : μ.im^2 = (d*b.y)^2)
    (hp : ‖z-μ‖ ≤ d*b.R) {j : ℕ} (hj : 313 ≤ j) :
    56 < ‖(j:ℂ)-z‖ := by
  have hv : b.valid = true := List.all_eq_true.mp reach_check.2.1 (l,b) hb
  obtain ⟨hR,h0,hy,hcase⟩ := disk_envelope hv
  exact shifted_gap hd (hu.trans (by norm_num)) hR h0 (by linarith) hcase hre him hp hj

theorem Prior.through40485 {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    {l : ℕ} (hl : 2 ≤ l) (hu : l < 16) (grid : First P l) : Through P r l 40485 := by
  have h0 : l ≠ 0 := by omega
  have h1 : l ≠ 1 := by omega
  exact D.through_first (fun _ _ ↦ grid) (by norm_num [height,h0,h1,hu])

theorem Prior.second_chain {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    {l : ℕ} (hl : 3 ≤ l) (hu : l ≤ 10) (grid : First P l)
    (tiles : ∀ b ∈ secondTiles, TileCovered P l b) : Through P r l 115455 :=
  D.extend (D.through40485 (by omega) (by omega) grid) reach_check.2.2.1 tiles

theorem Prior.third_chain {P : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (grid : First P 3) (tiles : ∀ b ∈ thirdTiles, TileCovered P 3 b) : Through P r 3 138565 :=
  D.extend (D.through40485 (by decide) (by decide) grid) reach_check.2.2.2.1 tiles

theorem third_overlap : 40 * L 3 < 138.565 := by
  have hs : (L 3)^2 = 12 := by norm_num [L, Real.sq_sqrt]
  nlinarith

/-- Only the original current is used at degree three. -/
theorem degree_three {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) (axial : AxialReduction A)
    (grid : First P 3) (tiles : ∀ b ∈ thirdTiles, TileCovered P 3 b) (curr : UniformCurrent P) :
    ∀ s, HalfPlane s → ¬ P 3 s ∧ ¬ A 3 s := by
  have hu := D.third_chain grid tiles
  intro s hs
  refine ⟨fun hp ↦ ?_, axial_exclusion axial 3 s hs⟩
  rcases le_or_gt (1000*|s.im|) (138565:ℝ) with h|h
  · exact (by decide : (3:ℕ) ≠ 0) (hu s hs (by simpa using h) hp).1
  obtain ⟨z,hz,hp',_,him,_⟩ := D.upper_rep hs hp
  rcases le_or_gt 8.9 z.re with hr|hr
  · exact gauge_iff.mp (D.strip.growth 3 z hr) hp'
  have ht : High 3 z := ⟨by decide, by linarith [third_overlap]⟩
  obtain ⟨a,b,c,d⟩ := parameters ht
  exact no_current (curr 3 z hz hr.le ht.1 a b c d hp')

theorem boosted_degree {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) (axial : AxialReduction A)
    {m C l n : ℕ} (curr : ScaledCurrent P m C) (cut : meets m C l n = true) (cover : Through P r l n) :
    ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s := by
  obtain ⟨hm,_,hl,_⟩ := meets_iff.mp cut
  intro s hs
  refine ⟨fun hp ↦ ?_, axial_exclusion axial l s hs⟩
  have he := (cover s hs (D.below_cutoff curr cut hs hp).le hp).1
  omega

theorem second_band_degree {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) {m C l : ℕ} (hl : 3 ≤ l) (hu : l ≤ 10)
    (grid : First P l) (tiles : ∀ b ∈ secondTiles, TileCovered P l b)
    (curr : ScaledCurrent P m C) (cut : meets m C l 115455 = true) :
    ∀ s, HalfPlane s → ¬ P l s ∧ ¬ A l s :=
  boosted_degree D axial curr cut (D.second_chain hl hu grid tiles)

theorem degree_four {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) (axial : AxialReduction A)
    (grid : First P 4) (tiles : ∀ b ∈ secondTiles, TileCovered P 4 b)
    {m C : ℕ} (curr : ScaledCurrent P m C) (cut : meets m C 4 115455 = true) :
    ∀ s, HalfPlane s → ¬ P 4 s ∧ ¬ A 4 s :=
  second_band_degree D axial (by decide) (by decide) grid tiles curr cut

/-- The first three second-band tiles already reach 96.8 at degree five.
For a higher current threshold use second_band_degree with four tiles. -/
theorem degree_five {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) (axial : AxialReduction A)
    (grid : First P 5) (tiles : ∀ b ∈ secondTiles.take 3, TileCovered P 5 b)
    {m C : ℕ} (curr : ScaledCurrent P m C) (cut : meets m C 5 96800 = true) :
    ∀ s, HalfPlane s → ¬ P 5 s ∧ ¬ A 5 s :=
  boosted_degree D axial curr cut
    (D.extend (D.through40485 (by decide) (by decide) grid) reach_check.2.2.2.2 tiles)

theorem degree_six {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r) (axial : AxialReduction A)
    (grid : First P 6) (tiles : ∀ b ∈ secondTiles, TileCovered P 6 b)
    {m C : ℕ} (curr : ScaledCurrent P m C) (cut : meets m C 6 115455 = true) :
    ∀ s, HalfPlane s → ¬ P 6 s ∧ ¬ A 6 s :=
  second_band_degree D axial (by decide) (by decide) grid tiles curr cut

/-- Arithmetic comparisons only. Each of the proposed current domains
requires a separate analytic and interval verification. -/
theorem example_overlaps :
    meets 2 25 4 115455 = true ∧ meets 2 25 5 115455 = false ∧
    meets 5 16 5 96800 = true ∧ meets 5 16 6 115455 = true ∧
    meets 9 20 5 115455 = false ∧ meets 9 20 6 115455 = false := by
  decide

end Reduction
