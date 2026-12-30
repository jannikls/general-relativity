module
public import Mathlib.Analysis.Complex.CoveringMap
public import Mathlib.Analysis.Convex.Contractible
public import Mathlib.Analysis.Meromorphic.FactorizedRational
public import Mathlib.Topology.Homotopy.Lifting
public import Mathlib.Topology.Algebra.Module.LocallyConvex
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Topology.Perfect

/-!
Argument principle on a compact convex region. Winding is defined by a
continuous logarithm *along the parametrised path*. The only orientation
input is the winding of the geometric boundary about points it encloses.
-/
@[expose] public section
namespace ModeBounds

open Function Set Complex MeromorphicOn Filter Topology
open scoped unitInterval

noncomputable def turn : ℂ := 2 * Real.pi * Complex.I

theorem turn_ne : turn ≠ 0 := by
  unfold turn
  exact mul_ne_zero (mul_ne_zero (by norm_num) (ofReal_ne_zero.mpr Real.pi_ne_zero)) I_ne_zero

def Winds (f : I → ℂ) (n : ℤ) : Prop :=
  ∃ L : I → ℂ, Continuous L ∧ (∀ t, exp (L t) = f t) ∧ L 1 - L 0 = n * turn

theorem Winds.ne_zero {f : I → ℂ} {n : ℤ} (h : Winds f n) (t : I) : f t ≠ 0 := by
  obtain ⟨L, _, hL, _⟩ := h
  rw [← hL]
  exact exp_ne_zero _

theorem Winds.unique {f : I → ℂ} {n m : ℤ} (h : Winds f n) (h' : Winds f m) :
    n = m := by
  obtain ⟨L, hl, pl, dl⟩ := h
  obtain ⟨M, hm, pm, dm⟩ := h'
  have e : (fun t ↦ L t - M t) = fun _ ↦ L 0 - M 0 := by
    refine isCoveringMap_exp.eq_of_comp_eq (hl.sub hm) continuous_const ?_ 0 rfl
    funext t
    apply Subtype.ext
    change exp (L t - M t) = exp (L 0 - M 0)
    rw [exp_sub, exp_sub, pl, pl, pm, pm, div_self (show f t ≠ 0 by rw [← pl]; exact exp_ne_zero _), div_self]
    rw [← pl]
    exact exp_ne_zero _
  have e1 : L 1 - M 1 = L 0 - M 0 := congrFun e 1
  apply Int.cast_inj (α := ℂ) |>.mp
  apply mul_right_cancel₀ turn_ne
  rw [← dl, ← dm]
  linear_combination e1

theorem Winds.mul {f g : I → ℂ} {n m : ℤ} (hf : Winds f n) (hg : Winds g m) :
    Winds (fun t ↦ f t * g t) (n + m) := by
  obtain ⟨L, hl, pl, dl⟩ := hf
  obtain ⟨M, hm, pm, dm⟩ := hg
  refine ⟨_, hl.add hm, fun t ↦ ?_, ?_⟩
  · simp [exp_add, pl, pm]
  · simp only [Pi.add_apply, Int.cast_add, add_mul, ← dl, ← dm]
    ring

theorem Winds.zpow {f : I → ℂ} {n : ℤ} (hf : Winds f n) (d : ℤ) :
    Winds (fun t ↦ f t ^ d) (d * n) := by
  obtain ⟨L, hl, pl, dl⟩ := hf
  refine ⟨fun t ↦ d * L t, continuous_const.mul hl, fun t ↦ ?_, ?_⟩
  · rw [exp_intCast_mul, pl]
  · rw [← mul_sub, dl, Int.cast_mul, mul_assoc]

theorem Winds.prod {α : Type*} (S : Finset α) (f : α → I → ℂ) (n : α → ℤ)
    (h : ∀ a ∈ S, Winds (f a) (n a)) :
    Winds (fun t ↦ ∏ a ∈ S, f a t) (∑ a ∈ S, n a) := by
  classical
  induction S using Finset.induction_on with
  | empty => exact ⟨fun _ ↦ 0, continuous_const, by simp, by simp⟩
  | @insert a S ha ih =>
    simp only [Finset.prod_insert ha, Finset.sum_insert ha]
    exact (h a (by simp)).mul (ih fun b hb ↦ h b (by simp [hb]))

structure Contour where
  K : Set ℂ
  compact : IsCompact K
  convex : Convex ℝ K
  nontrivial : K.Nontrivial
  path : I → ℂ
  cont : Continuous path
  closedLoop : path 1 = path 0
  inside : ∀ t, path t ∈ K
  positive : ∀ z ∈ K, z ∉ range path → Winds (fun t ↦ path t - z) 1

theorem Contour.unit_winding (C : Contour) {g : ℂ → ℂ}
    (hc : ContinuousOn g C.K) (hne : ∀ u : C.K, g u ≠ 0) :
    Winds (g ∘ C.path) 0 := by
  let := C.convex.contractibleSpace ⟨C.path 0, C.inside 0⟩
  let := C.convex.locallyPathConnectedSpace
  let γ : I → C.K := fun t ↦ ⟨C.path t, C.inside t⟩
  let G : C(C.K, ℂ) := ⟨C.K.domRestrict g, continuousOn_iff_continuous_domRestrict.mp hc⟩
  obtain ⟨L, ⟨_, hL⟩, _⟩ := isCoveringMapOn_exp.existsUnique_continuousMap_lifts G
    (a₀ := γ 0) (e₀ := log (g (γ 0))) (exp_log (hne _)) hne
  refine ⟨L ∘ γ, L.continuous.comp (C.cont.subtype_mk _), fun t ↦ ?_, ?_⟩
  · exact congrFun hL (γ t)
  · have eq : γ 1 = γ 0 := Subtype.ext C.closedLoop
    simp [eq]

theorem Contour.finite_orders (C : Contour) {f : ℂ → ℂ} {n : ℤ}
    (ha : AnalyticOnNhd ℂ f C.K) (hw : Winds (f ∘ C.path) n) :
    ∀ z : C.K, meromorphicOrderAt f z ≠ ⊤ := by
  intro z
  apply ha.meromorphicOn.meromorphicOrderAt_ne_top_of_isPreconnected
    C.convex.isPreconnected (C.inside 0) z.property
  rw [((ha _ (C.inside 0)).meromorphicNFAt.meromorphicOrderAt_eq_zero_iff.mpr (hw.ne_zero 0))]
  simp

theorem Contour.factor (C : Contour) {f : ℂ → ℂ} {n : ℤ}
    (ha : AnalyticOnNhd ℂ f C.K) (hw : Winds (f ∘ C.path) n) :
    ∃ g : ℂ → ℂ, Winds (g ∘ C.path) 0 ∧
      ∀ z ∈ C.K, f z = factorizedRational (divisor f C.K) z * g z := by
  obtain ⟨g, hg, hn, he⟩ := ha.meromorphicOn.extract_zeros_poles (C.finite_orders ha hw)
    ((divisor f C.K).finiteSupport C.compact)
  refine ⟨g, C.unit_winding hg.continuousOn hn, ?_⟩
  intro z hz
  have hp := C.convex.isPreconnected.preperfect_of_nontrivial C.nontrivial
  have hdr : AnalyticAt ℂ (factorizedRational (divisor f C.K)) z :=
    FactorizedRational.analyticAt (ha.divisor_nonneg z)
  have hprod : AnalyticAt ℂ (factorizedRational (divisor f C.K) • g) z :=
    hdr.smul (hg z hz)
  have h := (ha.meromorphicOn z hz).eventuallyEq_nhdsNE_of_eventuallyEq_codiscreteWithin_preperfect
    hprod.meromorphicAt hz hp he
  exact tendsto_nhds_unique_of_eventuallyEq
    ((ha z hz).continuousAt.continuousWithinAt (s := {z}ᶜ))
    (hprod.continuousAt.continuousWithinAt (s := {z}ᶜ)) h

theorem Contour.argument_principle (C : Contour) {f : ℂ → ℂ} {n : ℤ}
    (ha : AnalyticOnNhd ℂ f C.K) (hw : Winds (f ∘ C.path) n) :
    ∃ S : Finset ℂ, (∀ z, z ∈ S ↔ z ∈ C.K ∧ f z = 0) ∧
      (∀ z ∈ S, 0 < divisor f C.K z) ∧ (∑ z ∈ S, divisor f C.K z) = n := by
  classical
  let D := divisor f C.K
  let S := (D.finiteSupport C.compact).toFinset
  have memD : ∀ z, z ∈ S ↔ z ∈ support D := fun _ ↦ Set.Finite.mem_toFinset _
  have mem : ∀ z, z ∈ S ↔ z ∈ C.K ∧ f z = 0 := by
    intro z
    rw [memD, ← ha.meromorphicNFOn.zero_set_eq_divisor_support (C.finite_orders ha hw)]
    rfl
  refine ⟨S, mem, fun z hz ↦ lt_of_le_of_ne (ha.divisor_nonneg z) (Ne.symm ((memD z).mp hz)), ?_⟩
  obtain ⟨g, hg, he⟩ := C.factor ha hw
  have prod : Winds (fun t ↦ ∏ z ∈ S, (C.path t - z) ^ D z) (∑ z ∈ S, D z) := by
    apply Winds.prod S (fun z t ↦ (C.path t - z) ^ D z) D
    intro z hz
    obtain ⟨hK, hzero⟩ := (mem z).mp hz
    have hc : z ∉ range C.path := by
      rintro ⟨t, rfl⟩
      exact hw.ne_zero t hzero
    simpa using (C.positive z hK hc).zpow (D z)
  have eq : f ∘ C.path = fun t ↦ (∏ z ∈ S, (C.path t - z) ^ D z) * (g ∘ C.path) t := by
    funext t
    simp only [comp_apply, he _ (C.inside t), factorizedRational]
    rw [finprod_eq_prod_of_mulSupport_subset (s := S), Finset.prod_apply]
    · simp [D]
    · rw [FactorizedRational.mulSupport]
      exact fun z hz ↦ (memD z).mpr hz
  rw [eq] at hw
  simpa using (prod.mul hg).unique hw

end ModeBounds
