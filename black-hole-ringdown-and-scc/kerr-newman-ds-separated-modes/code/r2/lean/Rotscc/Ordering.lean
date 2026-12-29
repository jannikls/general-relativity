module

public import Mathlib.Topology.Order.IntermediateValue
public import Mathlib.Topology.Order.Compact
public import Mathlib.Topology.Instances.Real.Lemmas
public import Mathlib.Topology.Semicontinuity.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Positivity

/-! β i a is a candidate index on a fixed mass path. The path's ground
index is g a. An equality point and an onset of strict half-index gap loss may differ. -/
@[expose] public section
noncomputable section
namespace Rotscc
open Set

variable {ι : Type*}

def contacts (β : ι → ℝ → ℝ) (g : ℝ → ℝ) (L U : ℝ) : Set ℝ :=
  ⋃ i, Icc L U ∩ (β i - g) ⁻¹' Iic 0

def overtakes (β : ι → ℝ → ℝ) (g : ℝ → ℝ) (L U : ℝ) : Set ℝ :=
  {a ∈ Icc L U | ∃ i, β i a < g a}

theorem mem_contacts {β : ι → ℝ → ℝ} {g : ℝ → ℝ} {L U a : ℝ} :
    a ∈ contacts β g L U ↔ a ∈ Icc L U ∧ ∃ i, β i a ≤ g a := by
  simp only [contacts, mem_iUnion, mem_inter_iff, mem_preimage, mem_Iic,
    Pi.sub_apply, sub_nonpos, exists_and_left]

theorem half_path {β : ι → ℝ → ℝ} {g : ℝ → ℝ} {L U : ℝ}
    (h : ∀ a ∈ Icc L U, g a = 1/2) :
    contacts β g L U = {a ∈ Icc L U | ∃ i, β i a ≤ 1/2} ∧
    overtakes β g L U = {a ∈ Icc L U | ∃ i, β i a < 1/2} := by
  constructor
  · ext a
    rw [mem_contacts]
    exact and_congr_right (fun ha => by rw [h a ha])
  · ext a
    exact and_congr_right (fun ha => by rw [h a ha])

theorem first_contact_exists [Finite ι] {β : ι → ℝ → ℝ} {g : ℝ → ℝ} {L U : ℝ}
    (hc : ∀ i, ContinuousOn (β i) (Icc L U)) (hg : ContinuousOn g (Icc L U))
    (hne : (contacts β g L U).Nonempty) : ∃ a, IsLeast (contacts β g L U) a := by
  have hk : IsCompact (contacts β g L U) :=
    isCompact_iUnion fun i =>
      ((hc i).sub hg).lowerSemicontinuousOn.isCompact_inter_preimage_Iic isCompact_Icc 0
  exact hk.exists_isLeast hne

theorem earlier_strict {f g : ℝ → ℝ} {L a U : ℝ}
    (hf : ContinuousOn f (Icc L U)) (hg : ContinuousOn g (Icc L U))
    (hl : g L ≤ f L) (ha : a ∈ Icc L U) (hv : f a < g a) :
    ∃ b ∈ Ico L a, f b < g b := by
  have hd := (hf.sub hg).mono (Icc_subset_Icc_right ha.2)
  have hm : (f a - g a)/2 ∈ Icc ((f-g) a) ((f-g) L) := by
    simp only [mem_Icc, Pi.sub_apply]
    constructor <;> linarith
  obtain ⟨b,hb,he⟩ := intermediate_value_Icc' ha.1 hd hm
  simp only [Pi.sub_apply] at he
  refine ⟨b, ⟨hb.1, lt_of_le_of_ne hb.2 ?_⟩, by linarith⟩
  intro h
  subst b
  linarith

theorem strict_has_no_first {β : ι → ℝ → ℝ} {g : ℝ → ℝ} {L U : ℝ}
    (hc : ∀ i, ContinuousOn (β i) (Icc L U)) (hg : ContinuousOn g (Icc L U))
    (hl : ∀ i, g L ≤ β i L) : ¬∃ a, IsLeast (overtakes β g L U) a := by
  rintro ⟨a, ⟨ha,i,hi⟩, hmin⟩
  obtain ⟨b,hb,he⟩ := earlier_strict (hc i) hg (hl i) ha hi
  exact (not_le.mpr hb.2) (hmin (show b ∈ overtakes β g L U from
    ⟨⟨hb.1, hb.2.le.trans ha.2⟩, i, he⟩))

theorem first_contact_order {β : ι → ℝ → ℝ} {g : ℝ → ℝ} {L U a : ℝ}
    (hc : ∀ i, ContinuousOn (β i) (Icc L U)) (hg : ContinuousOn g (Icc L U))
    (hl : ∀ i, g L ≤ β i L) (hmin : IsLeast (contacts β g L U) a) :
    (∃ i, β i a = g a) ∧ (∀ j, g a ≤ β j a) ∧
      ∀ b ∈ Ico L a, ∀ j, g b < β j b := by
  obtain ⟨ha,i,hi⟩ := mem_contacts.mp hmin.1
  have before : ∀ b ∈ Ico L a, ∀ j, g b < β j b := by
    intro b hb j
    by_contra! h
    exact (not_le.mpr hb.2) (hmin.2 (mem_contacts.mpr
      ⟨⟨hb.1, hb.2.le.trans ha.2⟩, j, h⟩))
  have atPoint : ∀ j, g a ≤ β j a := by
    intro j
    by_contra! h
    obtain ⟨b,hb,he⟩ := earlier_strict (hc j) hg (hl j) ha h
    exact (not_lt.mpr he.le) (before b hb j)
  exact ⟨⟨i, le_antisymm hi (atPoint i)⟩, atPoint, before⟩

theorem crossing_unique {f g : ℝ → ℝ} {L U : ℝ}
    (hLU : L ≤ U) (hf : ContinuousOn f (Icc L U)) (hg : ContinuousOn g (Icc L U))
    (ht : StrictAntiOn (f-g) (Icc L U)) (hl : g L < f L) (hu : f U < g U) :
    ∃! a, a ∈ Ioo L U ∧ f a = g a := by
  have hm : (0 : ℝ) ∈ Icc ((f-g) U) ((f-g) L) :=
    ⟨sub_nonpos.mpr hu.le, sub_nonneg.mpr hl.le⟩
  obtain ⟨a,ha,he⟩ := intermediate_value_Icc' hLU (hf.sub hg) hm
  have eq := sub_eq_zero.mp (show f a - g a = 0 from he)
  refine ⟨a, ⟨⟨lt_of_le_of_ne ha.1 ?_, lt_of_le_of_ne ha.2 ?_⟩, eq⟩, ?_⟩
  · intro h
    subst a
    exact hl.ne eq.symm
  · intro h
    subst a
    exact hu.ne eq
  · rintro b ⟨hb,hb'⟩
    exact ht.injOn (Ioo_subset_Icc_self hb) ha
      (show f b - g b = f a - g a by simp [eq,hb'])

theorem crossing_is_onset {β : ι → ℝ → ℝ} {g : ℝ → ℝ} {L U a : ℝ} {i : ι}
    (hmin : IsLeast (contacts β g L U) a) (ha : a < U)
    (hi : β i a = g a) (ht : StrictAntiOn (β i - g) (Icc a U)) :
    IsGLB (overtakes β g L U) a := by
  have hal := (mem_contacts.mp hmin.1).1.1
  constructor
  · rintro b ⟨hb,j,hj⟩
    exact hmin.2 (mem_contacts.mpr ⟨hb, j, hj.le⟩)
  · intro b hb
    by_contra! h
    obtain ⟨c,hac,hc⟩ := exists_between (lt_min h ha)
    obtain ⟨hcb,hcu⟩ := lt_min_iff.mp hc
    have hc' := ht (left_mem_Icc.mpr ha.le) (show c ∈ Icc a U from ⟨hac.le,hcu.le⟩) hac
    simp only [Pi.sub_apply, hi, sub_self, sub_neg] at hc'
    exact (not_le.mpr hcb) (hb (show c ∈ overtakes β g L U from
      ⟨⟨hal.trans hac.le,hcu.le⟩,i,hc'⟩))

/-- The idealized sequence aₙ = A + 1/(n+1) has an unattained infimum. -/
theorem accumulating_thresholds (A : ℝ) :
    let S := Set.range (fun n : ℕ => A + 1/((n:ℝ)+1))
    sInf S = A ∧ A ∉ S ∧ ¬∃ a, IsLeast S a := by
  intro S
  have lb : A ∈ lowerBounds S := by
    rintro b ⟨n,rfl⟩
    exact le_add_of_nonneg_right (by positivity)
  have hg : IsGLB S A := by
    refine ⟨lb, ?_⟩
    intro b hb
    by_contra! h
    obtain ⟨n,hn⟩ := exists_nat_one_div_lt (sub_pos.mpr h)
    have h' := hb (show A + 1/((n:ℝ)+1) ∈ S from ⟨n,rfl⟩)
    linarith
  have hne : A ∉ S := by
    rintro ⟨n,hn⟩
    have hp : (0:ℝ) < 1/((n:ℝ)+1) := by positivity
    linarith
  refine ⟨hg.sInf_eq, hne, ?_⟩
  rintro ⟨a,ha,hla⟩
  exact hne ((le_antisymm (hg.2 hla) (lb ha)) ▸ ha)

end Rotscc
