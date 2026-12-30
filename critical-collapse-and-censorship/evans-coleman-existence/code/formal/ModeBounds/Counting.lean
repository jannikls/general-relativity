module
public import ModeBounds.Disks
public import Mathlib.LinearAlgebra.Matrix.ToLinearEquiv

/-!
The known scalar zeros exhaust a winding exactly when their cardinality
matches the winding. This gives simplicity even at the gauge frequencies.
-/
@[expose] public section
namespace ModeBounds

open Function Set Complex MeromorphicOn Filter Topology
open scoped unitInterval

theorem divisor_one {f : ℂ → ℂ} {K : Set ℂ} {s : ℂ} (ha : AnalyticOnNhd ℂ f K)
    (hs : s ∈ K) (h : divisor f K s = 1) : deriv f s ≠ 0 := by
  rw [ha.meromorphicOn.divisor_apply hs] at h
  have he : meromorphicOrderAt f s = ↑(1:ℤ) := by
    cases e : meromorphicOrderAt f s with
    | top => simp [e] at h
    | coe d => simp [e] at h; rw [h]
  have he' := meromorphicOrderAt_deriv_eq_sub_one (n := 1) (by norm_num) he
  apply (ha s hs).deriv.meromorphicNFAt.meromorphicOrderAt_eq_zero_iff.mp
  simpa using he'

theorem Contour.exhaust (C : Contour) {f : ℂ → ℂ} (S : Finset ℂ)
    (ha : AnalyticOnNhd ℂ f C.K) (hw : Winds (f ∘ C.path) S.card)
    (known : ∀ s ∈ S, s ∈ C.K ∧ f s = 0) :
    ∀ z ∈ C.K, f z = 0 → z ∈ S ∧ deriv f z ≠ 0 := by
  obtain ⟨U, mem, pos, cnt⟩ := C.argument_principle ha hw
  have hs : S ⊆ U := fun s h ↦ (mem s).mpr (known s h)
  have hlo : ∀ s ∈ U, (1:ℤ) ≤ divisor f C.K s := fun s h ↦ pos s h
  have hcard : U.card ≤ S.card := by
    have hu := Finset.sum_le_sum hlo
    rw [cnt, Finset.sum_const, nsmul_eq_mul, mul_one] at hu
    exact Int.ofNat_le.mp hu
  have eq := Finset.eq_of_subset_of_card_le hs hcard
  subst U
  have he : (∑ _s ∈ S, (1:ℤ)) = ∑ s ∈ S, divisor f C.K s := by simp [cnt]
  intro z hz hzero
  have hz' := (mem z).mpr ⟨hz, hzero⟩
  exact ⟨hz', divisor_one ha hz ((Finset.sum_eq_sum_iff_of_le hlo).mp he z hz').symm⟩

structure Count where
  region : Contour
  f : ℂ → ℂ
  analytic : AnalyticOnNhd ℂ f region.K
  P : I → ℂ
  known : Finset ℂ
  forced : ∀ s ∈ known, s ∈ region.K ∧ f s = 0
  disks : Disks P known.card
  approx : ∀ t, ‖f (region.path t) - P t‖ ≤ disks.ε

theorem Count.exhaust (B : Count) :
    ∀ z ∈ B.region.K, B.f z = 0 → z ∈ B.known ∧ deriv B.f z ≠ 0 := by
  have hc : Continuous (B.f ∘ B.region.path) :=
    B.analytic.continuousOn.comp_continuous B.region.cont B.region.inside
  have he : (B.f ∘ B.region.path) 1 = (B.f ∘ B.region.path) 0 :=
    congrArg B.f B.region.closedLoop
  exact B.region.exhaust B.known B.analytic (B.disks.transfer hc he B.approx) B.forced

theorem Count.no_zero (B : Count) (h : B.known = ∅) :
    ∀ s ∈ B.region.K, B.f s ≠ 0 := by
  intro s hs he
  have hm := (B.exhaust s hs he).1
  simp [h] at hm

theorem bracket {a b : ℝ} {f : ℂ → ℂ} (hab : a ≤ b)
    (hc : ContinuousOn (fun s : ℝ ↦ (f s).re) (Icc a b))
    (hr : ∀ s ∈ Icc a b, (f s).im = 0)
    (ha : (f a).re ≤ 0) (hb : 0 ≤ (f b).re) :
    ∃ r ∈ Icc a b, f r = 0 := by
  obtain ⟨r, hrange, hzero⟩ := intermediate_value_Icc hab hc (show (0:ℝ) ∈ _ from ⟨ha, hb⟩)
  exact ⟨r, hrange, Complex.ext hzero (hr r hrange)⟩

theorem singular_match {m : ℕ} (M : Matrix (Fin m) (Fin m) ℂ)
    {v : Fin m → ℂ} (hv : v ≠ 0) (hM : M.mulVec v = 0) : M.det = 0 :=
  Matrix.exists_mulVec_eq_zero_iff.mp ⟨v, hv, hM⟩

/-- At the time-shift frequency a generalized match, after eliminating
regular columns, must satisfy this differentiated scalar equation. -/
def Generalized (f : ℂ → ℂ) (s : ℂ) : Prop :=
  ∃ u v : ℂ, u ≠ 0 ∧ deriv f s * u + f s * v = 0

theorem no_generalized {f : ℂ → ℂ} {s : ℂ} (hz : f s = 0) (hs : deriv f s ≠ 0) :
    ¬ Generalized f s := by
  rintro ⟨u, v, hu, he⟩
  rw [hz, zero_mul, add_zero] at he
  exact mul_ne_zero hs hu he

/-- K and f are the sound row, a and b are the two gauge coordinates. -/
structure DipoleGauge (f : ℂ → ℂ) (s : ℂ) where
  K : ℂ → ℂ
  a : ℂ → ℂ
  b : ℂ → ℂ
  hK : DifferentiableAt ℂ K s
  ha : DifferentiableAt ℂ a s
  hb : DifferentiableAt ℂ b s
  nonzero : a s ≠ 0 ∨ b s ≠ 0
  identity : ∀ᶠ z in 𝓝 s, K z * a z + f z * b z = 0

theorem DipoleGauge.no_physical {f : ℂ → ℂ} {s : ℂ} (G : DipoleGauge f s)
    (hf : DifferentiableAt ℂ f s) (hs : f s = 0 → G.a s = 0 ∧ deriv f s ≠ 0)
    {u v : ℂ} (h : G.K s * u + f s * v = 0) : G.a s * v - G.b s * u = 0 := by
  have he := G.identity.self_of_nhds
  by_cases hn : f s = 0
  · rw [hn, zero_mul, add_zero] at he h
    have hk : G.K s ≠ 0 := by
      intro hk
      have hd := (G.hK.hasDerivAt.fun_mul G.ha.hasDerivAt).fun_add
        (hf.hasDerivAt.fun_mul G.hb.hasDerivAt)
      have hi : (fun z ↦ G.K z * G.a z + f z * G.b z) =ᶠ[𝓝 s] fun _ ↦ 0 := G.identity
      have hd' := (hd.congr_of_eventuallyEq hi.symm).unique (hasDerivAt_const s (0:ℂ))
      have ha := (hs hn).1
      have hb := G.nonzero.resolve_left (not_not.mpr ha)
      simp [hn, hk, ha, (hs hn).2, hb] at hd'
    have ha := (mul_eq_zero.mp he).resolve_left hk
    have hu := (mul_eq_zero.mp h).resolve_left hk
    simp [ha, hu]
  · apply (mul_eq_zero.mp (show f s * (G.a s * v - G.b s * u) = 0 by
      linear_combination G.a s * h - u * he)).resolve_left hn

end ModeBounds
