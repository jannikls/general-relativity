module

public import Rotscc.Persistence
public import Mathlib.Topology.Instances.Int

/-! Compact first contact for joint zeros. The compact box includes both
signs of the real frequency. Remove the isolated ground branch in joint
space before projecting out the azimuth and separation parameter. -/

@[expose] public section
namespace Rotscc

open Complex Filter Metric Set Topology

abbrev Joint := ℝ × ℤ × ℂ × ℂ

noncomputable def bounds (l u R B : ℝ) (M : ℤ) : Set Joint :=
  Icc l u ×ˢ Icc (-M) M ×ˢ closedBall 0 R ×ˢ closedBall 0 B

theorem compact_bounds (l u R B : ℝ) (M : ℤ) : IsCompact (bounds l u R B M) := by
  exact isCompact_Icc.prod ((Set.finite_Icc (-M) M).isCompact.prod
    ((isCompact_closedBall _ _).prod (isCompact_closedBall _ _)))

def projected (K : Set Joint) (D : Joint → ℂ × ℂ) (U : Set Joint)
    (g : ℝ → ℝ) : Set (ℝ × ℂ) :=
  (fun x : Joint => (x.1, x.2.2.1)) ''
    (({x ∈ K | D x = 0} ∩ Uᶜ) ∩
      {x | 0 ≤ x.2.2.1.re} ∩ {x | x.2.2.1.re ≤ g x.1})

theorem compact_projection {K : Set Joint} {D : Joint → ℂ × ℂ} {U : Set Joint}
    {g : ℝ → ℝ} (hK : IsCompact K) (hD : ContinuousOn D K)
    (hU : IsOpen U) (hg : Continuous g) :
    IsCompact (projected K D U g) := by
  have hc : IsCompact {x ∈ K | D x = 0} :=
    hK.of_isClosed_subset (hK.isClosed.isClosed_eq hD continuousOn_const)
      (fun _ hx => hx.1)
  have hz : Continuous (fun x : Joint => x.2.2.1.re) := by fun_prop
  exact (((hc.inter_right hU.isClosed_compl).inter_right
    (isClosed_le continuous_const hz)).inter_right
    (isClosed_le hz (hg.comp continuous_fst))).image (by fun_prop)

/-- A local determinant for a strict competitor may be a whole angular cluster.
Only a one-way implication from nearby determinant zeros to membership is needed.
The connected extension to a nonzero value rules out an identically zero germ. -/
def hasChart (S : Set (ℝ × ℂ)) (g : ℝ → ℝ) (l u a : ℝ) (c : ℂ) : Prop :=
  ∃ (F : ℝ → ℂ → ℂ) (V : Set ℂ),
    F a c = 0 ∧ c ∈ V ∧ IsPreconnected V ∧ AnalyticOnNhd ℂ (F a) V ∧
    (∃ w ∈ V, F a w ≠ 0) ∧
    (∀ᶠ p in 𝓝 (a, c), ContinuousAt (Function.uncurry F) p ∧ AnalyticAt ℂ (F p.1) p.2) ∧
    ∀ᶠ p in 𝓝 (a, c), p.1 ∈ Icc l u → 0 < p.2.re → p.2.re < g p.1 →
      F p.1 p.2 = 0 → p ∈ S

theorem earlier_strict {S : Set (ℝ × ℂ)} {g : ℝ → ℝ} {l u a : ℝ} {c : ℂ}
    (hg : Continuous g) (hl : l < a) (hu : a ≤ u)
    (hc : 0 < c.re) (hstrict : c.re < g a) (hchart : hasChart S g l u a c) :
    ∃ b < a, ∃ z, (b, z) ∈ S ∧ z.re < g b := by
  obtain ⟨F, V, hz, hv, hV, ha, ⟨w, hw, hne⟩, hreg, hmem⟩ := hchart
  have hproper : ¬ ∀ᶠ z in 𝓝 c, F a z = 0 := by
    intro he
    exact hne (ha.eqOn_zero_of_preconnected_of_eventuallyEq_zero hV hv he hw)
  have hr : Continuous (fun p : ℝ × ℂ => p.2.re) := by fun_prop
  have hlow : ∀ᶠ p in 𝓝 (a, c), 0 < p.2.re := hr.continuousAt.eventually (lt_mem_nhds hc)
  have hhigh : ∀ᶠ p in 𝓝 (a, c), p.2.re < g p.1 :=
    hr.continuousAt.eventually_lt (hg.comp continuous_fst).continuousAt hstrict
  have hP : ∀ᶠ p in 𝓝 (a, c), p.2.re < g p.1 ∧
      (p.1 ∈ Icc l u → F p.1 p.2 = 0 → p ∈ S) := by
    filter_upwards [hlow, hhigh, hmem] with p hp hq hm
    exact ⟨hq, fun hb => hm hb hp hq⟩
  have he := persist_zero (P := fun b z => z.re < g b ∧
    (b ∈ Icc l u → F b z = 0 → (b, z) ∈ S)) hreg hz hproper hP
  obtain ⟨b, ⟨⟨z, hb, hi, hh⟩, hbl⟩, hba⟩ :=
    (((he.and (lt_mem_nhds hl)).filter_mono (nhdsWithin_le_nhds
      (s := Iio a))).and self_mem_nhdsWithin).exists
  exact ⟨b, hba, z, hh ⟨le_of_lt hbl, le_trans (le_of_lt hba) hu⟩ hb, hi⟩

theorem first_contact {S : Set (ℝ × ℂ)} {g : ℝ → ℝ} {l u : ℝ}
    (hK : IsCompact S) (hne : S.Nonempty) (hg : Continuous g)
    (hbox : ∀ p ∈ S, l < p.1 ∧ p.1 ≤ u ∧ 0 < p.2.re ∧ p.2.re ≤ g p.1)
    (hc : ∀ p ∈ S, p.2.re < g p.1 → hasChart S g l u p.1 p.2) :
    ∃ p ∈ S, p.2.re = g p.1 ∧ ∀ q ∈ S, p.1 ≤ q.1 := by
  obtain ⟨⟨a, z⟩, hp, hmin⟩ := hK.exists_isMinOn hne continuous_fst.continuousOn
  obtain ⟨hl, hu, hz, hle⟩ := hbox _ hp
  refine ⟨(a, z), hp, hle.eq_or_lt.resolve_right ?_, isMinOn_iff.mp hmin⟩
  intro hlt
  obtain ⟨b, hb, w, hw, _⟩ := earlier_strict hg hl hu hz hlt (hc _ hp hlt)
  exact (not_le_of_gt hb) (isMinOn_iff.mp hmin (b, w) hw)

end Rotscc
