module

public import Mathlib.Analysis.Calculus.Deriv.Pow
public import Mathlib.Analysis.Complex.CauchyIntegral
public import Mathlib.Analysis.Analytic.IsolatedZeros
public import Mathlib.Tactic.FieldSimp

/-!
A local argument principle for a multiple zero, followed by persistence
under joint continuity of the family. For the perturbed integrals we freeze
the numerator at the derivative of the original determinant.
-/

open Complex Filter Metric Set Topology

public section
namespace Rotscc

theorem log_derivative_factor {f g : ℂ → ℂ} {c z : ℂ} {n : ℕ}
    (hn : 0 < n) (hz : z ≠ c) (hg : AnalyticAt ℂ g z) (hg0 : g z ≠ 0)
    (he : ∀ᶠ w in 𝓝 z, f w = (w - c) ^ n * g w) :
    deriv f z / f z = (n : ℂ) * (z - c)⁻¹ + deriv g z / g z := by
  have he' : f =ᶠ[𝓝 z] (fun w => w - c) ^ n * g := he
  have hsub := (hasDerivAt_id' z).sub_const c
  rw [he.self_of_nhds, he'.deriv_eq, deriv_mul (hsub.differentiableAt.pow n)
    hg.differentiableAt, deriv_pow hsub.differentiableAt n, hsub.deriv]
  have hp := sub_ne_zero.mpr hz
  obtain ⟨k, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hn.ne'
  simp only [Pi.pow_apply, Nat.succ_sub_one, pow_succ]
  field_simp

theorem local_argument_principle {f g : ℂ → ℂ} {c : ℂ} {r : ℝ} {n : ℕ}
    (hr : 0 < r) (hn : 0 < n) (hg : AnalyticOnNhd ℂ g (closedBall c r))
    (hg0 : ∀ z ∈ closedBall c r, g z ≠ 0)
    (he : ∀ z ∈ sphere c r, ∀ᶠ w in 𝓝 z, f w = (w - c) ^ n * g w) :
    (∮ z in C(c, r), deriv f z / f z) = (n : ℂ) * (2 * Real.pi * I) := by
  have hg' : DifferentiableOn ℂ (fun z => deriv g z / g z) (closedBall c r) :=
    hg.deriv.differentiableOn.div hg.differentiableOn hg0
  have hi : CircleIntegrable (fun z => (n : ℂ) * (z - c)⁻¹) c r := by
    refine ContinuousOn.circleIntegrable hr.le (continuousOn_const.mul ?_)
    exact (continuousOn_id.sub continuousOn_const).inv₀
      (fun z hz => sub_ne_zero.mpr (ne_of_mem_sphere hz hr.ne'))
  have hj := (hg'.continuousOn.mono sphere_subset_closedBall).circleIntegrable hr.le
  calc
    _ = ∮ z in C(c, r), (n : ℂ) * (z - c)⁻¹ + deriv g z / g z := by
      refine circleIntegral.integral_congr hr.le (fun z hz => ?_)
      exact log_derivative_factor hn (ne_of_mem_sphere hz hr.ne')
        (hg z (sphere_subset_closedBall hz)) (hg0 z (sphere_subset_closedBall hz)) (he z hz)
    _ = _ := by
      rw [circleIntegral.integral_add hi hj,
        (hg'.diffContOnCl_ball (Subset.refl _)).circleIntegral_eq_zero hr.le,
        add_zero, circleIntegral.integral_const_mul,
        circleIntegral.integral_sub_center_inv _ hr.ne']

section
variable {A : Type*} [TopologicalSpace A]

theorem compact_tube {s : Set ℂ} (hs : IsCompact s) {a : A} {p : A × ℂ → Prop}
    (h : ∀ z ∈ s, ∀ᶠ x in 𝓝 (a, z), p x) :
    ∀ᶠ b in 𝓝 a, ∀ z ∈ s, p (b, z) := by
  have hsub : ({a} : Set A) ×ˢ s ⊆ interior {x | p x} := by
    rintro ⟨b, z⟩ ⟨hb, hz⟩
    change b = a at hb
    subst b
    exact mem_interior_iff_mem_nhds.mpr (h z hz)
  obtain ⟨u, v, hu, _, h1, h2, h3⟩ :=
    generalized_tube_lemma isCompact_singleton hs isOpen_interior hsub
  filter_upwards [hu.mem_nhds (h1 (mem_singleton a))] with b hb z hz
  exact interior_subset (h3 (show (b, z) ∈ u ×ˢ v from ⟨hb, h2 hz⟩))

theorem uniform_on_circle {H : A → ℂ → ℂ} {a : A} {c : ℂ} {r : ℝ}
    (hc : ∀ z ∈ sphere c r, ContinuousAt (Function.uncurry H) (a, z)) :
    TendstoUniformlyOn H (H a) (𝓝 a) (sphere c r) := by
  rw [Metric.tendstoUniformlyOn_iff]
  intro ε hε
  refine compact_tube (p := fun x => dist (H a x.2) (H x.1 x.2) < ε)
    (isCompact_sphere _ _) ?_
  intro z hz
  have hmap : ContinuousAt (fun x : A × ℂ => (a, x.2)) (a, z) := by fun_prop
  have h1 : ContinuousAt (fun x : A × ℂ => H a x.2) (a, z) :=
    ContinuousAt.comp (g := Function.uncurry H) (f := fun x : A × ℂ => (a, x.2)) (hc z hz) hmap
  exact ((h1.dist (hc z hz))).eventually (gt_mem_nhds (by simpa using hε))

end

theorem persistence_on_disk {F : ℝ → ℂ → ℂ} {a : ℝ} {c : ℂ} {r : ℝ}
    (hr : 0 < r)
    (hc : ∀ z ∈ sphere c r, ContinuousAt (Function.uncurry F) (a, z))
    (ha : ∀ᶠ b in 𝓝 a, AnalyticOnNhd ℂ (F b) (closedBall c r))
    (hn : ∀ z ∈ sphere c r, F a z ≠ 0)
    (hi : (∮ z in C(c, r), deriv (F a) z / F a z) ≠ 0) :
    ∀ᶠ b in 𝓝 a, ∃ z ∈ closedBall c r, F b z = 0 := by
  let H := fun b z => deriv (F a) z / F b z
  have hD := ha.self_of_nhds.deriv
  have hU : TendstoUniformlyOn H (H a) (𝓝 a) (sphere c r) := by
    refine uniform_on_circle (fun z hz => ?_)
    have hd := hD z (sphere_subset_closedBall hz)
    have hh : ContinuousAt (fun x : ℝ × ℂ => deriv (F a) x.2) (a, z) :=
      ContinuousAt.comp (g := deriv (F a)) (x := (a, z)) (f := Prod.snd) hd.continuousAt continuousAt_snd
    exact hh.div (hc z hz) (hn z hz)
  have he := compact_tube (a := a) (p := fun x => F x.1 x.2 ≠ 0)
    (isCompact_sphere c r) (fun z hz => (hc z hz).eventually_ne (hn z hz))
  have hcon : ∀ᶠ b in 𝓝 a, ContinuousOn (H b) (sphere c r) := by
    filter_upwards [he, ha] with b hb ha'
    exact (hD.continuousOn.mono sphere_subset_closedBall).div
      (ha'.continuousOn.mono sphere_subset_closedBall) hb
  have ht := hU.tendsto_circleIntegral_of_continuousOn hr.le hcon
  filter_upwards [ht.eventually_ne hi, ha] with b hb ha'
  by_contra! h
  have hd : DifferentiableOn ℂ (H b) (closedBall c r) :=
    hD.differentiableOn.div ha'.differentiableOn h
  exact hb ((hd.diffContOnCl_ball (Subset.refl _)).circleIntegral_eq_zero hr.le)

end Rotscc
