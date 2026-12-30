module
public import ModeBounds.Disks

/-!
A single winding at the centre of a convex contour suffices. Use the
covering-space lift over the whole square to transport the index to
every interior point.
-/
@[expose] public section
namespace ModeBounds

open Function Set Complex Topology
open scoped unitInterval

theorem Winds.homotopy {F : I × I → ℂ}
    (hc : Continuous F) (hn : ∀ p, F p ≠ 0) (hl : ∀ t, F (t,1) = F (t,0))
    {n : ℤ} (h : Winds (fun t ↦ F (0,t)) n) : Winds (fun t ↦ F (1,t)) n := by
  have cv : Convex ℝ I := convex_Icc _ _
  let := cv.contractibleSpace ⟨0, unitInterval.zero_mem⟩
  let := cv.locallyPathConnectedSpace
  obtain ⟨L, ⟨_, he⟩, _⟩ := isCoveringMapOn_exp.existsUnique_continuousMap_lifts
    ⟨F, hc⟩ (a₀ := (0,0)) (e₀ := log (F (0,0))) (exp_log (hn _)) hn
  have hp : ∀ p, exp (L p) = F p := fun p ↦ congrFun he p
  let d t := L (t,1) - L (t,0)
  have hc' : Continuous d := by unfold d; fun_prop
  have hd : ∀ t, exp (d t) = 1 := by
    intro t
    unfold d
    rw [exp_sub, hp, hp, hl, div_self (hn _)]
  have heq : d = fun _ ↦ d 0 := by
    refine isCoveringMap_exp.eq_of_comp_eq hc' continuous_const ?_ 0 rfl
    funext t
    exact Subtype.ext ((hd t).trans (hd 0).symm)
  obtain ⟨k, hk⟩ := exp_eq_exp_iff_exists_int.mp
    ((hp (0,1)).trans <| (hl 0).trans (hp (0,0)).symm)
  have h0 : d 0 = k * turn := by unfold d; rw [hk, add_sub_cancel_left]; rfl
  have wk : Winds (fun t ↦ F (0,t)) k :=
    ⟨fun t ↦ L (0,t), by fun_prop, fun t ↦ hp _, h0⟩
  have hekn := wk.unique h
  have h1 : d 1 = k * turn := (congrFun heq 1).trans h0
  exact ⟨fun t ↦ L (1,t), by fun_prop, fun t ↦ hp _, hekn ▸ h1⟩

theorem interior_index {K : Set ℂ} {γ : I → ℂ}
    (cv : Convex ℝ K) (hc : Continuous γ) (hl : γ 1 = γ 0)
    (hb : ∀ t, γ t ∉ interior K) {c : ℂ} (hcin : c ∈ interior K)
    (hw : Winds (fun t ↦ γ t - c) 1) (z : ℂ) (hz : z ∈ interior K) :
    Winds (fun t ↦ γ t - z) 1 := by
  let F : I × I → ℂ := fun p ↦ γ p.2 - AffineMap.lineMap c z (p.1 : ℝ)
  have hF : Continuous F := by unfold F; fun_prop
  have hn : ∀ p, F p ≠ 0 := by
    intro p he
    have e : γ p.2 = AffineMap.lineMap c z (p.1 : ℝ) := sub_eq_zero.mp he
    exact hb p.2 (e.symm ▸ cv.interior.lineMap_mem hcin hz p.1.property)
  have he : ∀ t, F (t,1) = F (t,0) := by simp [F, hl]
  have hw' : Winds (fun t ↦ F (0,t)) 1 := by simpa [F] using hw
  simpa [F] using hw'.homotopy hF hn he

def orientedContour (K : Set ℂ) (γ : I → ℂ)
    (hk : IsCompact K) (cv : Convex ℝ K) (hnt : K.Nontrivial)
    (hc : Continuous γ) (hl : γ 1 = γ 0) (hb : range γ = frontier K)
    (c : ℂ) (hcin : c ∈ interior K) (test : Disks (fun t ↦ γ t - c) 1) : Contour where
  K := K
  compact := hk
  convex := cv
  nontrivial := hnt
  path := γ
  cont := hc
  closedLoop := hl
  inside := by
    intro t
    exact hk.isClosed.frontier_subset (hb ▸ mem_range_self t)
  positive := by
    intro z hz hnot
    have hout : ∀ t, γ t ∉ interior K := by
      intro t
      have ht : γ t ∈ frontier K := hb ▸ mem_range_self t
      exact ht.2
    exact interior_index cv hc hl hout hcin test.winding z (by
      by_contra hn
      rw [hb] at hnot
      exact hnot ⟨subset_closure hz, hn⟩)

end ModeBounds
