import Mathlib
noncomputable section
namespace Extension
set_option autoImplicit false
open Set Filter Topology
open scoped ContDiff

theorem normalization (t : ℝ → ℝ) (C : ℝ)
    (bound : ∀ u, |t u-u| ≤ C)
    (sections : ∀ u : ℝ, ∃ f : ℝ → ℝ, ContDiffAt ℝ ∞ f u ∧
      0 < deriv f u ∧ t =ᶠ[𝓝 u] f) :
    ContDiff ℝ ∞ t ∧ (∀ x, 0 < deriv t x) ∧ ∃ e : ℝ ≃ₜ ℝ, ∀ u, e u = t u := by
  have sm : ContDiff ℝ ∞ t := by
    apply contDiff_iff_contDiffAt.mpr
    intro x
    obtain ⟨f,s,_,g⟩ := sections x
    exact s.congr_of_eventuallyEq g
  have pos (x : ℝ) : 0 < deriv t x := by
    obtain ⟨f,_,h,g⟩ := sections x
    rwa [g.deriv_eq]
  have sur : Function.Surjective t := by
    intro y
    apply intermediate_value_univ (y-C) (y+C) sm.continuous
    constructor
    · linarith [(abs_le.mp (bound (y-C))).2]
    · linarith [(abs_le.mp (bound (y+C))).1]
  have mono := strictMono_of_deriv_pos pos
  exact ⟨sm,pos,(mono.orderIsoOfSurjective t sur).toHomeomorph,fun _ => rfl⟩

theorem limit_right {E : Type} [MetricSpace E] [CompleteSpace E]
    (x : ℝ → E) (a b C : ℝ) (ord : a < b) (bound : 0 < C)
    (speed : ∀ t ∈ Ioc a b, ∀ u ∈ Ioc a b, dist (x t) (x u) ≤ C*|t-u|) :
    ∃ z, Tendsto x (𝓝[>] a) (𝓝 z) := by
  apply CompleteSpace.complete
  rw [Metric.cauchy_iff]
  refine ⟨by infer_instance,?_⟩
  intro ε he
  let δ := ε/C
  have hd : 0 < δ := by unfold δ; positivity
  let S := Ioc a b ∩ Ioo a (a+δ)
  have mem : S ∈ 𝓝[>] a :=
    inter_mem (Ioc_mem_nhdsGT ord) (Ioo_mem_nhdsGT (by linarith))
  refine ⟨x '' S,image_mem_map mem,?_⟩
  rintro _ ⟨t,ht,rfl⟩ _ ⟨u,hu,rfl⟩
  apply (speed _ ht.1 _ hu.1).trans_lt
  rw [mul_comm,← lt_div_iff₀ bound]
  exact abs_lt.mpr ⟨by linarith [ht.2.1,hu.2.2],by linarith [hu.2.1,ht.2.2]⟩

theorem causal_endpoint {E : Type} [MetricSpace E] [CompleteSpace E]
    (x : ℝ → E) (r : ℝ → ℝ) (a b C K ε : ℝ)
    (ord : a < b) (time : 0 ≤ a) (cr : 0 < C) (ck : 0 < K)
    (width : 0 < ε) (slow : ε*C < 1) (inside : b < ε*(r b-2))
    (ang : ∀ t ∈ Ioc a b, ∀ u ∈ Ioc a b, dist (x t) (x u) ≤ K*|t-u|)
    (rad : ∀ t ∈ Ioc a b, ∀ u ∈ Ioc a b, |r t-r u| ≤ C*|t-u|) :
    ∃ R z, Tendsto (fun t => (r t,x t)) (𝓝[>] a) (𝓝 (R,z)) ∧
      2 < R ∧ a < ε*(R-2) := by
  obtain ⟨z,hz⟩ := limit_right x a b K ord ck ang
  obtain ⟨R,hR⟩ := limit_right r a b C ord cr (by simpa only [Real.dist_eq] using rad)
  have id' : Tendsto (fun t : ℝ => t) (𝓝[>] a) (𝓝 a) := tendsto_id.mono_left nhdsWithin_le_nhds
  have lim : r b-R ≤ C*(b-a) := by
    refine le_of_tendsto_of_tendsto (tendsto_const_nhds.sub hR)
      (tendsto_const_nhds.mul (tendsto_const_nhds.sub id')) ?_
    filter_upwards [Ioc_mem_nhdsGT ord] with t ht
    have d := rad b ⟨ord,le_rfl⟩ t ht
    rw [abs_of_nonneg (sub_nonneg.mpr ht.2)] at d
    exact (le_abs_self _).trans d
  have h : a < ε*(R-2) := by
    nlinarith [mul_lt_mul_of_pos_right slow (sub_pos.mpr ord),
      mul_le_mul_of_nonneg_left lim width.le]
  exact ⟨R,z,hR.prodMk_nhds hz,by nlinarith,h⟩

end Extension
