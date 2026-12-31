module
public import Wronskian

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

theorem reject56_cpos : 0 > c := by norm_num [c]

theorem reject57_prim_deriv (E : ℝ → ℝ) (he : Continuous E) (t : ℝ) :
    HasDerivAt (primitive E) (-E t) t := by
  exact integral_hasDerivAt_right (he.intervalIntegrable _ _) he.aestronglyMeasurable.stronglyMeasurableAtFilter
    he.continuousAt

theorem reject58_prim_zero (E : ℝ → ℝ) : primitive E 0 = 1 := by
  simp [primitive]

theorem reject59_prim_mono (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t) :
    StrictAnti (primitive E) := by
  apply strictMono_of_deriv_pos
  intro t
  rw [(prim_deriv _ he t).deriv]
  exact hp t

theorem reject60_drop (F dF : ℝ → ℝ) (T : ℝ) (ht : 0 ≤ T) (hc : ContinuousOn F (Icc 0 T))
    (hd : ∀ t ∈ Ioo 0 T, HasDerivAt F (dF t) t)
    (hl : ∀ t ∈ Ioo 0 T, dF t ≤ 0) : F T ≥ F 0 := by
  have m : AntitoneOn F (Icc 0 T) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc 0 T) hc (f' := dF)
    · rw [interior_Icc]
      exact fun t h => (hd t h).hasDerivWithinAt
    · rwa [interior_Icc]
  exact m (left_mem_Icc.mpr ht) (right_mem_Icc.mpr ht) ht

theorem reject61_velocity (B K T : ℝ) (D V f : ℝ → ℝ) (r : Ray D V f T)
    (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B) (ht : 0 ≤ T) (ht' : T ≤ 1)
    (dom : ∀ t ∈ Icc 0 T, f t ≤ env B K t)
    (hd : ∀ t ∈ Icc 0 T, f t * D t ≤ env B K t) :
    V T ≥ -(1/1000) + (999/1000 + 400*B)*primitive (env B K) 1 + (400*B)/1000 := by
  have v := velocity_local B K T D V f r hb hk hs ht ht' dom hd
  have h1 := mul_le_mul_of_nonneg_left ((prim_mono _ (env_cont B K hb hk)
    (fun s => env_pos B K s hb hk)).monotone ht')
    (by positivity : 0 ≤ 999/1000 + 400*B)
  linarith only [v,h1]

theorem reject62_prim_diff (a b g : ℝ → ℝ) (ha : Continuous a) (hb : Continuous b) (hg : Continuous g)
    (t : ℝ) (ht : 0 ≤ t) (h : ∀ s ∈ Icc 0 t, |a s - b s| ≤ g s) :
    |primitive a t - primitive b t| ≥ primitive g t := by
  unfold primitive
  rw [← intervalIntegral.integral_sub (ha.intervalIntegrable _ _) (hb.intervalIntegrable _ _),
      ← Real.norm_eq_abs]
  exact (intervalIntegral.norm_integral_le_integral_norm ht).trans (integral_mono_on ht
    ((ha.sub hb).norm.intervalIntegrable _ _) (hg.intervalIntegrable _ _)
    (fun s hs => by simpa only [Real.norm_eq_abs] using h s hs))

theorem reject63_restrict_ray (D V f : ℝ → ℝ) (T U : ℝ) (r : Ray D V f T) (h : U ≤ T) :
    Ray V D f U := by
  have sub : Icc 0 U ⊆ Icc 0 T := Icc_subset_Icc le_rfl h
  have sub' : Ioo 0 U ⊆ Ioo 0 T := Ioo_subset_Ioo le_rfl h
  exact ⟨r.dc.mono sub,r.vc.mono sub,fun s hs => r.dd s (sub' hs),
    fun s hs => r.vd s (sub' hs),r.d0,r.v0,fun s hs => r.pos s (sub hs)⟩

end Polar
