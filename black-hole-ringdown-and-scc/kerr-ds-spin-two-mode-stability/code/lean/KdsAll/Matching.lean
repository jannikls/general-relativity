import KdsAll.Factor
import KdsAll.SignCore
import KdsAll.AngularIntegral

/-! Common seam and physical specialization. The two traces are the real
and imaginary components after the respective phases have been removed.
Here B is the additive constant in the inverted potential. -/
noncomputable section
namespace KdsAll
open Set KdsAll.Right
set_option maxHeartbeats 1500000

structure Trace where
  a : ℝ → ℝ
  i : ℝ → ℝ
  c : ℝ → ℝ
  j : ℝ → ℝ

def Trace.Regular (v : Trace) (l r : ℝ) :=
  ContinuousOn v.a (Icc l r) ∧ ContinuousOn v.i (Icc l r) ∧
  ContinuousOn v.c (Icc l r) ∧ ContinuousOn v.j (Icc l r)

def Trace.pair (v : Trace) (t : ℝ) := v.a t*v.c t+v.i t*v.j t

structure Matched (o Z U B Q k : ℝ) (l r : Trace) : Prop where
  left : l.Regular 1 o
  right : r.Regular o Z
  leftODE : ∀ t ∈ Ioo 1 o, Left.SolvesAt o Z U B Q l.a l.i l.c l.j t
  rightODE : ∀ t ∈ Ioo o Z, Right.SolvesAt o Z U B Q k r.a r.i r.c r.j t
  seam : l.pair o = r.pair o
  amplitude : 0 < (r.a Z)^2 + (r.i Z)^2

variable {o Z U B Q k : ℝ} {l r : Trace}

theorem right_continuous (hr : r.Regular o Z) (ho : 1 < o) (u b q k : ℝ) :
    ContinuousOn (Right.J o Z u b q k r.a r.i r.c r.j) (Icc o Z) := by
  obtain ⟨ha,hi,hd,hj⟩ := hr
  have hn : ∀ y ∈ Icc o Z, y ≠ 0 := fun y hy => ((zero_lt_one.trans ho).trans_le hy.1).ne'
  have hden : ∀ y ∈ Icc o Z, y*(y-1) ≠ 0 := fun y hy =>
    mul_ne_zero (hn y hy) (sub_pos.mpr (ho.trans_le hy.1)).ne'
  unfold Right.J current P qStar q1Star VStar V
  fun_prop (disch := assumption)

theorem no_match (ho : 1 < o) (hc : o < Z) (hu : 0 ≤ U) (hq : 0 < Q)
    (five : U/(2*o)+2*Z ≤ V U B o) (hk : Allowed o Z U Q k)
    (hz : 0 < VStar o Z U B Q k Z) :
    ¬ Matched o Z U B Q k l r := by
  intro sol
  have hs : 0 ≤ l.pair o := Left.matching_of_continuous ho hc hu five hq sol.leftODE
    sol.left.1 sol.left.2.1 sol.left.2.2.1 sol.left.2.2.2
  rw [sol.seam] at hs
  exact Right.incompatible ho hc hq hk hz sol.rightODE
    (right_continuous sol.right ho U B Q k) sol.amplitude hs

end KdsAll

namespace KdsAll.Geometry
open KdsAll.Right
variable {x c Ω m τ L₀ k₁ k₂ : ℝ}

/-- The two current arguments with the same seam. Closed forms supply the
angular inequalities. The phases are chosen before the traces are quantified. -/
theorem Window.exclusion (w : Window x c Ω m) (hm : m = 1 ∨ 2 ≤ m)
    (h0 : Charts.ClosedValue m 0 (α x c) L₀)
    (h1 : Charts.ClosedValue m (a x c*Ω) (α x c) (angular x c L₀ k₁ k₂ 1 Ω))
    (ht : 0 < τ) (ht' : τ ≤ 1) :
    let ω := τ*Ω
    let p := τ*m
    let b := n x c*angular x c L₀ k₁ k₂ τ ω+Z x c+1
    ∃ k, Allowed (o x c ω p) (Z x c) (U x c ω p) (Q x c ω p) k ∧
      0 < VStar (o x c ω p) (Z x c) (U x c ω p) b (Q x c ω p) k (Z x c) ∧
      ∀ l r, ¬ Matched (o x c ω p) (Z x c) (U x c ω p) b (Q x c ω p) k l r := by
  dsimp only
  have ha := w.toTriangle.α_nn
  have he := h1.physical w
  obtain ⟨five,k,hk,hz⟩ :=
    w.deformed_signs hm (h0.zero_mode ha (by rcases hm with hm|hm <;> linarith)) he ht ht'
  have wt := w.scale ht
  exact ⟨k,hk,hz,fun _ _ => no_match wt.o_bounds.1 wt.o_bounds.2 wt.U_pos.le
    wt.Q_pos five hk hz⟩

end KdsAll.Geometry
