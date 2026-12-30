module
public import Charts.Affine

/-! Fixed-prefix background repair on the enlarged disks.
The polynomial defect and Lipschitz bounds are external estimates. -/
@[expose] public section
namespace Charts

open Set Metric

noncomputable def radius : ℝ := 2/10^72
noncomputable def lowCost : ℝ := (2/10^77)*(6/5)^32

theorem extension_cost {b G : ℝ} (hb : b ≤ 4/10^92) (hG : G ≤ 24.305) :
    lowCost + (b + radius*G)/33 ≤ 1.48/10^72 ∧ 1.48/10^72 < radius := by
  constructor
  · have hr : 0 ≤ radius := by unfold radius; positivity
    have hc := mul_le_mul_of_nonneg_left hG hr
    unfold lowCost radius
    unfold radius at hc
    linarith
  norm_num [radius]

theorem extension {X : Type*} [NormedAddCommGroup X] [CompleteSpace X]
    (Φ : X → X) (C : Set X) (hC : IsClosed C) (seed : ∃ x ∈ C, ‖x‖ ≤ radius)
    {G b : ℝ} (hg : 0 ≤ G) (hG : G ≤ 24.305) (hb : b ≤ 4/10^92)
    (image : ∀ x ∈ C, ‖x‖ ≤ radius → Φ x ∈ C ∧ ‖Φ x‖ ≤ lowCost + (b + radius*G)/33)
    (lip : ∀ x ∈ C, ‖x‖ ≤ radius → ∀ y ∈ C, ‖y‖ ≤ radius →
      33*‖Φ x - Φ y‖ ≤ G*‖x-y‖) :
    ∃ x ∈ C, ‖x‖ < radius ∧ Φ x = x ∧ ∀ y ∈ C, ‖y‖ ≤ radius → Φ y = y → y = x := by
  let S := C ∩ closedBall (0:X) radius
  have : IsClosed S := hC.inter isClosed_closedBall
  obtain ⟨x,hx,hs⟩ := seed
  have : Nonempty S := ⟨⟨x,hx,by simpa using hs⟩⟩
  have bound (u : S) : ‖u.val‖ ≤ radius := by simpa using u.property.2
  have hm (u : S) : Φ u ∈ C ∧ ‖Φ u‖ < radius := by
    obtain ⟨hm,hu⟩ := image u u.property.1 (bound u)
    obtain ⟨ha,hr⟩ := extension_cost hb hG
    exact ⟨hm,hu.trans_lt (ha.trans_lt hr)⟩
  let f : S → S := fun u ↦ ⟨Φ u,(hm u).1,by simpa using (hm u).2.le⟩
  let K : NNReal := ⟨G/33,div_nonneg hg (by norm_num)⟩
  have h : ContractingWith K f := by
    refine ⟨?_,LipschitzWith.of_dist_le_mul fun u v ↦ ?_⟩
    · change G/33 < (1:ℝ)
      linarith
    change dist (Φ u) (Φ v) ≤ G/33 * dist u.val v.val
    rw [dist_eq_norm,dist_eq_norm]
    linarith only [lip u u.property.1 (bound u) v v.property.1 (bound v)]
  let e := ContractingWith.fixedPoint f h
  have he : f e = e := h.fixedPoint_isFixedPt
  have hΦ : Φ e = e.val := congrArg Subtype.val he
  refine ⟨e,e.property.1,hΦ ▸ (hm e).2,hΦ,?_⟩
  intro y hy hb' hy'
  let u : S := ⟨y,hy,by simpa using hb'⟩
  have hu : f u = u := Subtype.ext hy'
  exact congrArg Subtype.val (h.fixedPoint_unique hu)

end Charts
