module

public import Rotscc.Argument

/-! No labelling of individual roots is used. -/

public section
namespace Rotscc

open Complex Filter Metric Set Topology

theorem persist_zero {F : ℝ → ℂ → ℂ} {a : ℝ} {c : ℂ}
    (hreg : ∀ᶠ p in 𝓝 (a, c), ContinuousAt (Function.uncurry F) p ∧
      AnalyticAt ℂ (F p.1) p.2)
    (hz : F a c = 0) (hproper : ¬ ∀ᶠ z in 𝓝 c, F a z = 0)
    {P : ℝ → ℂ → Prop} (hP : ∀ᶠ p in 𝓝 (a, c), P p.1 p.2) :
    ∀ᶠ b in 𝓝 a, ∃ z, F b z = 0 ∧ P b z := by
  have ha : AnalyticAt ℂ (F a) c := hreg.self_of_nhds.2
  obtain ⟨n, g, hg, hg0, he⟩ := ha.exists_eventuallyEq_pow_smul_ne_zero_iff.mpr hproper
  have hn : 0 < n := by
    refine Nat.pos_of_ne_zero (fun h => ?_)
    exact hg0 (by simpa [hz, h] using he.self_of_nhds.symm)
  have he' : ∀ᶠ z in 𝓝 c, F a z = (z - c) ^ n * g z := he
  have he2 := (hg.eventually_analyticAt.and (hg.continuousAt.eventually_ne hg0)).and (eventually_eventually_nhds.mpr he')
  have hp := hreg.and hP
  rw [Filter.Eventually, nhds_prod_eq, mem_prod_iff] at hp
  obtain ⟨u, hu, v, hv, hsub⟩ := hp
  obtain ⟨r, hr, hball⟩ := Metric.nhds_basis_closedBall.mem_iff.mp (inter_mem hv he2)
  have hA : AnalyticOnNhd ℂ g (closedBall c r) := fun z hz' => (hball hz').2.1.1
  have hB : ∀ z ∈ closedBall c r, g z ≠ 0 := fun z hz' => (hball hz').2.1.2
  have hC : ∀ z ∈ sphere c r, ∀ᶠ w in 𝓝 z, F a w = (w - c) ^ n * g w :=
    fun z hz' => (hball (sphere_subset_closedBall hz')).2.2
  have hi := local_argument_principle hr hn hA hB hC
  have hi0 : (∮ z in C(c, r), deriv (F a) z / F a z) ≠ 0 := by
    rw [hi]
    exact mul_ne_zero (Nat.cast_ne_zero.mpr hn.ne') (mul_ne_zero
      (mul_ne_zero two_ne_zero (ofReal_ne_zero.mpr Real.pi_ne_zero)) I_ne_zero)
  have hnon : ∀ z ∈ sphere c r, F a z ≠ 0 := by
    intro z hz'
    rw [(hC z hz').self_of_nhds]
    exact mul_ne_zero (pow_ne_zero _ (sub_ne_zero.mpr (ne_of_mem_sphere hz' hr.ne')))
      (hB z (sphere_subset_closedBall hz'))
  have hcont : ∀ z ∈ sphere c r, ContinuousAt (Function.uncurry F) (a, z) :=
    fun z hz' => (hsub (show (a, z) ∈ u ×ˢ v from
      ⟨mem_of_mem_nhds hu, (hball (sphere_subset_closedBall hz')).1⟩)).1.1
  have han : ∀ᶠ b in 𝓝 a, AnalyticOnNhd ℂ (F b) (closedBall c r) := by
    filter_upwards [hu] with b hb z hz'
    exact (hsub (show (b, z) ∈ u ×ˢ v from ⟨hb, (hball hz').1⟩)).1.2
  filter_upwards [persistence_on_disk hr hcont han hnon hi0, hu] with b hb hb'
  obtain ⟨z, hz', hzero⟩ := hb
  exact ⟨z, hzero, (hsub (show (b, z) ∈ u ×ˢ v from ⟨hb', (hball hz').1⟩)).2⟩

end Rotscc
