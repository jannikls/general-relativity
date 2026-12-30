module
public import Contours.Residual
public import Contours.Divisor

/-! Each returned contour records its own doubled disk, interpolation
length, coefficient majorant exponent and final approximation method.
The determinant and the local Taylor inequalities remain inputs. -/
@[expose] public section
namespace Contours

open ModeBounds Reduction
open scoped unitInterval

structure Return where
  row : AnchorRow
  lo : ℕ
  hi : ℕ
  m : ℕ
  T : ℕ
  pieces : ℕ
  nodal : Bool
  passed : Bool

def Return.band (v : Return) : Band := ⟨v.lo,v.hi,v.row.R⟩

def Return.ok (l : ℕ) (v : Return) : Bool :=
  v.band.valid && decide (v.row.l = l ∧ v.row.Y = v.lo+v.hi ∧ v.T+2 < v.m ∧
    (v.passed = true ↔ 0 < v.pieces))

def sameBand (a b : Band) : Bool :=
  decide (a.lo = b.lo ∧ a.hi = b.hi ∧ a.r = b.r)

theorem sameBand_iff (a b : Band) : sameBand a b = true ↔ a = b := by
  cases a
  cases b
  simp [sameBand]

/-- Indexing by the checked archive entry prevents substituting an
estimate on a different disk or at a different transform length. -/
structure Tape (B : ℕ → ℂ → Prop) (l : ℕ) (g : Return) where
  C : Contour
  f : ℂ → ℂ
  Q : I → ℂ
  analytic : AnalyticOnNhd ℂ f C.K
  S : SeriesTrace (f ∘ C.path) Q
  count : S.m = g.m
  top : S.M = (2:ℝ)^g.T
  center : S.c = 4.5 + Complex.I * g.band.y
  radius : ‖S.ρ‖ = g.band.R/2
  path : ∀ t, C.path t = S.c + S.ρ*S.z t
  repair : g.nodal = true → ∀ i < S.m, S.w i = synth S.m S.d (S.ω^i)
  v : ℕ → I
  c : ℕ → ℂ
  e : ℕ → ℝ
  start : v 0 = 0
  finish : v g.pieces = 1
  order : ∀ i < g.pieces, v i ≤ v (i+1)
  qcont : Continuous Q
  qloop : Q 1 = Q 0
  fcont : Continuous (f ∘ C.path)
  floop : (f ∘ C.path) 1 = (f ∘ C.path) 0
  tests : ∀ i < g.pieces, Leaf S (v i) (v (i+1)) (c i) (e i)
  lower : -1 < angle Q v g.pieces
  upper : angle Q v g.pieces < 1
  physical : ∀ s, HalfPlane s → s.re ≤ 8.9 → (g.band.lo:ℝ) ≤ 1000*s.im →
    1000*s.im ≤ g.band.hi → s ∈ C.K ∧ (B l s → f s = 0)

variable {B : ℕ → ℂ → Prop} {l : ℕ} {g : Return}

theorem Tape.alias (t : Tape B l g) (h : g.nodal = true) :
    t.S.fixed = (2:ℝ)^((g.T:ℤ)+2-(g.m:ℤ)) := by
  rw [residual_fixed t.S (t.repair h) t.top,t.count]

theorem Tape.covered (t : Tape B l g) : TileCovered B l g.band := by
  refine local_covered t.C t.analytic (P := t.Q) ?_ t.physical
  exact fromLeaves (n := 0) t.S g.pieces t.v t.c t.e t.start t.finish t.order
    t.qcont t.qloop t.fcont t.floop t.tests (by simpa using t.lower) (by simpa using t.upper)

end Contours
