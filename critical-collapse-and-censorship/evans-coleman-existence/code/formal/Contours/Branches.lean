module
public import Contours.Active

/-! Composition of the explicit current, the transport derivative,
the two kinds of interval sign test and the interface conditions. -/
@[expose] public section
namespace Contours
open ModeBounds Reduction Charts Matrix Set

/-- The two branches use the same coefficient arrays, epsilon and
spectral parameters, but can have different analytic extensions at sound. -/
structure Side (r : Run) (inner : Bool) (ε a b : ℝ) where
  F : ℝ → ℝ
  V : ℝ → State
  dV : ℝ → State
  H : ℝ → Form
  dH : ℝ → Form
  W : ℝ → Form
  dW : ℝ → Form
  A : ℝ → Form
  l : ℝ → ℝ
  B : ℝ → Four → ℝ
  U : ℝ → Four → Four → ℝ
  cont : ContinuousOn F (Icc a b)
  inside : ∀ x ∈ Ioo a b, 0 < x ∧ 0 < l x
  initial : ∀ x ∈ Ioo a b, H x = r.initial inner x (U x)
  dInitial : ∀ x ∈ Ioo a b, ∀ i j, HasDerivAt (fun t ↦ H t i j) (dH x i j) x
  current : ∀ x ∈ Ioo a b, W x =
    r.matrix x ε (B x) (bulkForm (H x) (dH x) (A x) x (l x)) (H x)
  dCurrent : ∀ x ∈ Ioo a b, ∀ i j, HasDerivAt (fun t ↦ W t i j) (dW x i j) x
  dState : ∀ x ∈ Ioo a b, ∀ i, HasDerivAt (fun t ↦ V t i) (dV x i) x
  flow : ∀ x ∈ Ioo a b, (x*l x) • dV x = A x *ᵥ V x
  flux : ∀ x ∈ Ioo a b, F x = x*qform (W x) (V x)
  sign : ∀ x ∈ Ioo a b, ∃ d : ℝ, ∃ i : Four, d ≠ 0 ∧
    PivotTest ((sonicScale d i)ᴴ * bulkForm (W x) (dW x) (A x) x (l x) * sonicScale d i)

variable {r : Run} {inner : Bool} {ε a b : ℝ}

theorem Side.derivative (S : Side r inner ε a b) {x : ℝ} (hx : x ∈ Ioo a b) :
    HasDerivAt S.F (qform (bulkForm (S.W x) (S.dW x) (S.A x) x (S.l x)) (S.V x) / S.l x) x := by
  obtain ⟨hp,hl⟩ := S.inside x hx
  refine (flux_derivative hp hl (S.dCurrent x hx) (S.dState x hx)
    (S.flow x hx)).congr_of_eventuallyEq ?_
  exact Filter.eventually_of_mem (isOpen_Ioo.mem_nhds hx) S.flux

noncomputable def Side.branch (S : Side r inner ε a b) : Branch a b where
  F := S.F
  V := S.V
  Bhat := fun x ↦ bulkForm (S.W x) (S.dW x) (S.A x) x (S.l x)
  speed := S.l
  cont := S.cont
  pos := fun x hx ↦ (S.inside x hx).2
  derivative := fun _ hx ↦ S.derivative hx
  witness := by
    intro x hx
    obtain ⟨d,i,hd,h⟩ := S.sign x hx
    exact ⟨d,i,hd,h.minors⟩

structure Matched (r : Run) (l : ℕ) (η : ℝ) where
  c : ℝ
  hc : c ∈ Ioo (0:ℝ) 1
  sound : Real.sqrt 3*c = 1
  α : ℝ
  nonneg : 0 ≤ α
  relation : α^2 * (l:ℝ) * (l+1) = 1
  left : Side r true (α*η) 0 c
  right : Side r false (α*η) c 1
  center : left.F 0 = 0
  light : LightData r (right.V 1) η (α*η) α (right.F 1)
  jump : ∃ (w : ℂ) (k : ℝ), Nonempty (SonicTaylor w) ∧ right.F c - left.F c = k*‖w‖^2
  active : (∃ x ∈ Ioo 0 c, left.V x ≠ 0) ∨ ∃ x ∈ Ioo c 1, right.V x ≠ 0

theorem Matched.multiplier {l : ℕ} {η : ℝ} (m : Matched r l η) (h : r.Normalized) : Multiplier l η :=
  ⟨m.c,m.hc,m.left.branch,m.right.branch,m.α,m.nonneg,m.relation,m.center,m.light.endpoint h,m.jump,m.active⟩

def Run.Sweep (r : Run) (P : ℕ → ℂ → Prop) : Prop :=
  ∀ l, r.slab.first ≤ l → l ≤ r.slab.last →
  ∀ s, HalfPlane s → s.re ≤ 8.9 → 0 < s.im →
    (r.slab.lo:ℝ)/r.slab.den ≤ L l / s.im → L l / s.im ≤ (r.slab.hi:ℝ)/r.slab.den →
    P l s → Nonempty (Matched r l (L l/s.im))

theorem Run.Sweep.certified {P : ℕ → ℂ → Prop} (h : r.Sweep P) (legal : r.legal = true) : r.Certified P := by
  intro l hl hu s hs hr hi ha hb hp
  obtain ⟨m⟩ := h l hl hu s hs hr hi ha hb hp
  exact m.multiplier (Run.normalized_of_legal legal)

end Contours
