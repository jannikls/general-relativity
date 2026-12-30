module
public import Mathlib.Analysis.Calculus.Deriv.Add
public import Mathlib.Topology.MetricSpace.Contracting
public import Mathlib.Analysis.Calculus.Deriv.Mul
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Positivity

@[expose] public section
open Metric Function
open scoped NNReal
namespace EC

theorem radii {X : Type*} [MetricSpace X] [CompleteSpace X]
    (T : X → X) (p : X) (r Y Z₀ Z₁ : ℝ)
    (hr : 0 < r) (hy : dist (T p) p ≤ Y)
    (hne : 0 ≤ Z₀ + Z₁*r)
    (hl : ∀ x ∈ closedBall p r, ∀ y ∈ closedBall p r,
       dist (T x) (T y) ≤ (Z₀ + Z₁*r)*dist x y)
    (hp : Y + (Z₀ + Z₁*r)*r < r) :
    ∃! x, x ∈ closedBall p r ∧ T x = x := by
  let S := closedBall p r
  let k : ℝ≥0 := ⟨Z₀ + Z₁*r, hne⟩
  have hk : k < 1 := by
    change Z₀ + Z₁*r < 1
    nlinarith [dist_nonneg (x := T p) (y := p)]
  have h0 : p ∈ S := mem_closedBall_self hr.le
  have hm : Set.MapsTo T S S := by
    intro x hx
    apply mem_closedBall.mpr
    calc
      dist (T x) p ≤ dist (T x) (T p) + dist (T p) p := dist_triangle _ _ _
      _ ≤ (Z₀ + Z₁*r) * r + Y := add_le_add
        ((hl x hx p h0).trans (mul_le_mul_of_nonneg_left (mem_closedBall.mp hx) hne)) hy
      _ ≤ r := by linarith
  let f : S → S := hm.restrict T S S
  have hc : ContractingWith k f := by
    refine ⟨hk, LipschitzWith.of_dist_le_mul ?_⟩
    intro x y
    exact hl x x.property y y.property
  let : Nonempty S := ⟨⟨p,h0⟩⟩
  let : CompleteSpace S := isClosed_closedBall.completeSpace_coe
  let u := ContractingWith.fixedPoint f hc
  refine ⟨u.val, ⟨u.property, congrArg Subtype.val hc.fixedPoint_isFixedPt⟩, ?_⟩
  intro x hx
  have h : IsFixedPt f ⟨x,hx.1⟩ := Subtype.ext hx.2
  exact congrArg Subtype.val (hc.fixedPoint_unique h)

-- A length-two chain has scalar leading amplitude c and correction b.
theorem noChain {d c b : ℂ} (hd : d ≠ 0) (hc : c ≠ 0) :
    d*c + 0*b ≠ 0 := by
  simpa using mul_ne_zero hd hc

theorem simpleMatching {F G : ℂ → ℂ} {s d e : ℂ}
    (hF : HasDerivAt F d s) (hG : HasDerivAt G e s)
    (hzero : F s = 0) (hd : d ≠ 0) (hunit : G s ≠ 0) :
    (F * G) s = 0 ∧ deriv (F * G) s ≠ 0 ∧
    ∀ c b : ℂ, c ≠ 0 → deriv (F * G) s * c + (F * G) s * b ≠ 0 := by
  have h : deriv (F * G) s = d * G s := by
    simpa [hzero] using (hF.mul hG).deriv
  have hz : (F * G) s = 0 := by simp [hzero]
  have hn : deriv (F * G) s ≠ 0 := h.symm ▸ mul_ne_zero hd hunit
  refine ⟨hz, hn, ?_⟩
  intro c b hc
  rw [hz]
  exact noChain hn hc

-- A holomorphic left multiplier, e.g. the adjugate of the matching matrix.
theorem pencilSimple {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
    {A B : ℂ → V →L[ℂ] V} {A' B' : V →L[ℂ] V} {F : ℂ → ℂ}
    {s d : ℂ} (ha : HasDerivAt A A' s) (hb : HasDerivAt B B' s)
    (hf : HasDerivAt F d s)
    (identity : ∀ z x, B z (A z x) = F z • x)
    (hz : F s = 0) (hd : d ≠ 0)
    {x : V} (hx : x ≠ 0) (hk : A s x = 0) (y : V) :
    A' x + A s y ≠ 0 := by
  have hc : HasDerivAt (fun _ : ℂ => x) 0 s := hasDerivAt_const _ _
  have h := hb.clm_apply (ha.clm_apply hc)
  have he : (fun z => B z (A z x)) = (fun z => F z • x) :=
    funext (fun z => identity z x)
  rw [he] at h
  have heq := h.unique (hf.smul hc)
  have hv : B s (A' x) = d • x := by simpa [hk] using heq
  intro chain
  have h0 := congrArg (B s) chain
  exact (smul_ne_zero hd hx) (by simpa [map_add, hv, identity, hz] using h0)

-- The root of a scalar Newton map is simple from a strict local contraction.
theorem slopeNonzero {F : ℂ → ℂ} {s d a : ℂ} {k : ℝ}
    (hf : HasDerivAt F d s) (hk : k < 1)
    (hs : ‖1 - a*d‖ ≤ k) : deriv F s ≠ 0 := by
  rw [hf.deriv]
  intro h
  rw [h, mul_zero, sub_zero, norm_one] at hs
  exact (not_le_of_gt hk) hs

-- A normalized scalar test on the unit disk, with room for an interior root.
theorem growingRoot (F : ℂ → ℂ) (a : ℂ) (ha : a ≠ 0)
    (diff : ∀ z ∈ closedBall (0 : ℂ) 1, DifferentiableAt ℂ F z)
    (defect : ‖a * F 0‖ ≤ 1/10)
    (lip : ∀ x ∈ closedBall (0 : ℂ) 1, ∀ y ∈ closedBall (0 : ℂ) 1,
      dist (x-a*F x) (y-a*F y) ≤ (1/10) * dist x y) :
    ∃ z ∈ closedBall (0 : ℂ) 1, F z = 0 ∧ deriv F z ≠ 0 ∧
      ∀ w ∈ closedBall (0 : ℂ) 1, F w = 0 → w = z := by
  let T := fun x => x-a*F x
  have he : ∀ x, T x = x ↔ F x = 0 := by
    intro x
    simp [T, ha]
  have h0 : dist (T 0) 0 ≤ 1/10 := by simpa [T] using defect
  have ht := radii T 0 1 (1/10) (1/10) 0 (by norm_num) h0 (by norm_num)
    (by simpa [T] using lip) (by norm_num)
  obtain ⟨z,⟨hz,hfix⟩,hu⟩ := ht
  have hmem : closedBall (0 : ℂ) 1 ∈ nhds z := by
    apply closedBall_mem_nhds_of_mem
    calc
      dist z 0 = dist (T z) 0 := by rw [hfix]
      _ ≤ dist (T z) (T 0) + dist (T 0) 0 := dist_triangle _ _ _
      _ < 1 := by
        have h1 : dist (T z) (T 0) ≤ 1/10 * dist z 0 :=
          lip z hz 0 (mem_closedBall_self (by norm_num))
        linarith [mem_closedBall.mp hz]
  have hder : HasDerivAt T (1-a*deriv F z) z :=
    HasDerivAt.sub (hasDerivAt_id' z) ((diff z hz).hasDerivAt.const_mul a)
  have hlip : LipschitzOnWith (⟨1/10, by norm_num⟩ : ℝ≥0) T (closedBall 0 1) :=
    LipschitzOnWith.of_dist_le_mul lip
  have hs : ‖1-a*deriv F z‖ ≤ 1/10 := hder.le_of_lipschitzOn hmem hlip
  refine ⟨z,hz,(he z).mp hfix, ?_, ?_⟩
  · intro h
    simp [h] at hs
    linarith
  · intro w hw h
    exact hu w ⟨hw,(he w).mpr h⟩

-- A single regular centre column and an injective two-column sonic shot.
-- The functional f extracts the centre amplitude of the matching data.
theorem oneCentre {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
    (A : V →L[ℂ] V) (f : V →L[ℂ] ℂ)
    (sonic : ∀ v, A v = 0 → f v = 0 → v = 0)
    {x : V} (hx : x ≠ 0) (hk : A x = 0) :
    ∀ v, A v = 0 → ∃! c : ℂ, c • x = v := by
  intro v hv
  have hn : f x ≠ 0 := fun h => hx (sonic x hk h)
  let c := f v / f x
  have hc : c * f x = f v := div_mul_cancel₀ _ hn
  have he : c • x = v := by
    apply sub_eq_zero.mp
    apply sonic
    · simp [hk, hv]
    · simp [hc]
  refine ⟨c, he, ?_⟩
  intro b hb
  apply mul_right_cancel₀ hn
  rw [hc, ← hb]
  simp

-- The two contours are already quotiented by the potential shift here.
-- Both inequalities in the unbounded region are explicit inputs.
theorem halfPlane (mode : ℂ → Prop) (s : ℂ)
    (hs : 0 < s.re) (hm : mode s)
    (box : ∀ z, mode z → 0 ≤ z.re → z.re ≤ 5 → |z.im| ≤ 6 → z = s)
    (strip : ∀ z, mode z → 0 ≤ z.re → z.re ≤ 21/20 → |z.im| ≤ 39/5 → False)
    (energy : ∀ z, mode z → 1 < z.re → z.im = 0 ∧ z.re < 5)
    (tail : ∀ z, mode z → 0 ≤ z.re → |z.im| < 39/5) :
    ∃! z, 0 ≤ z.re ∧ mode z := by
  refine ⟨s, ⟨hs.le, hm⟩, ?_⟩
  rintro z ⟨hr, hz⟩
  by_cases h : 1 < z.re
  · obtain ⟨hi, hu⟩ := energy z hz h
    exact box z hz hr hu.le (by rw [hi, abs_zero]; norm_num)
  · exact False.elim (strip z hz hr (by linarith) (tail z hz hr).le)

end EC
#print axioms EC.radii
#print axioms EC.noChain
#print axioms EC.simpleMatching
#print axioms EC.pencilSimple
#print axioms EC.slopeNonzero
#print axioms EC.growingRoot
#print axioms EC.oneCentre
#print axioms EC.halfPlane
