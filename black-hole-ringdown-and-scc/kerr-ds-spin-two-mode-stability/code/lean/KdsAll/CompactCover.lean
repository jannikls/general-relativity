import KdsAll.Trees
import KdsAll.Geometry

namespace KdsAll.Cover
open GRLean KdsAll.Geometry

/-- Connect the three generated PosTree witnesses to the actual octrees.
The power variable is the volume factor per refinement, 1/8 for octants. -/
theorem depth_polynomials {r : ℝ} (hl : 1/8 ≤ r) (hr : r ≤ 1) :
    0 < polyEval (profile chart0) r ∧ 0 < polyEval (profile chart1) r ∧
    0 < polyEval (profile chart2) r := by
  have hm : Replay.Depth.J0.domain.Mem r := by
    norm_num [QInterval.Mem, Replay.Depth.J0.domain]
    exact ⟨hl,hr⟩
  rw [inventory0.1, inventory1.1, inventory2.1]
  refine ⟨?_,?_,?_⟩
  · simpa [Replay.Depth.J0.den, polyEval] using (Replay.Depth.J0.sound r hm).2
  · simpa [Replay.Depth.J1.den, polyEval] using (Replay.Depth.J1.sound r hm).2
  · simpa [Replay.Depth.J2.den, polyEval] using (Replay.Depth.J2.sound r hm).2

def unit : QInterval := ⟨0,1,by decide +kernel⟩

theorem unit_mem {z : ℝ} : unit.Mem z ↔ 0 ≤ z ∧ z ≤ 1 := by
  norm_num [QInterval.Mem, unit]

def valid (t : Oct) (F : Bool → ℝ → ℝ → ℝ → Prop) : Prop :=
  every (fun label a b c => ∀ x y z : ℝ,
      a.Mem x → b.Mem y → c.Mem z → F label x y z) t unit unit unit

/-- For each physical point, one of the recorded leaves suffices, with
no exclusions of ties for the largest coordinate. The predicate may
distinguish the straight and bent tests. -/
theorem atlas {F : Bool → ℝ → ℝ → ℝ → Prop}
    (c0 : valid chart0 (fun l h s t => F l h (h*s) (h*t)))
    (c1 : valid chart1 (fun l h e t => F l (h*e) h (h*t)))
    (c2 : valid chart2 (fun l h e s => F l (h*e) (h*s) h))
    {e s t : ℝ} (he : 0 < e) (he' : e ≤ 1) (hs : 0 ≤ s) (hs' : s ≤ 1)
    (ht : 0 ≤ t) (ht' : t ≤ 1) : F false e s t ∨ F true e s t := by
  let H := max e (max s t)
  have heH : e ≤ H := le_max_left _ _
  have hsH : s ≤ H := (le_max_left _ _).trans (le_max_right _ _)
  have htH : t ≤ H := (le_max_right _ _).trans (le_max_right _ _)
  have hp := he.trans_le heH
  have hH := unit_mem.mpr ⟨hp.le, max_le he' (max_le hs' ht')⟩
  have norm {u : ℝ} (h : 0 ≤ u) (hh : u ≤ H) : unit.Mem (u/H) :=
    unit_mem.mpr ⟨div_nonneg h hp.le,(div_le_one hp).mpr hh⟩
  rcases max_choice e (max s t) with h|h
  · have eq : H = e := h
    have q := cover (F:=fun l a b c => F l a (a*b) (a*c)) chart0 c0 hH (norm hs hsH) (norm ht htH)
    rwa [mul_div_cancel₀ _ hp.ne',mul_div_cancel₀ _ hp.ne',eq] at q
  rcases max_choice s t with h'|h'
  · have eq : H = s := h.trans h'
    have q := cover (F:=fun l a b c => F l (a*b) a (a*c)) chart1 c1 hH (norm he.le heH) (norm ht htH)
    rwa [mul_div_cancel₀ _ hp.ne',mul_div_cancel₀ _ hp.ne',eq] at q
  · have eq : H = t := h.trans h'
    have q := cover (F:=fun l a b c => F l (a*b) (a*c) a) chart2 c2 hH (norm he.le heH) (norm hs hsH)
    rwa [mul_div_cancel₀ _ hp.ne',mul_div_cancel₀ _ hp.ne',eq] at q

theorem physical_atlas {x c ω m : ℝ} (w : Window x c ω m)
    {F : Bool → ℝ → ℝ → ℝ → Prop}
    (c0 : valid chart0 (fun l h s t => F l h (h*s) (h*t)))
    (c1 : valid chart1 (fun l h e t => F l (h*e) h (h*t)))
    (c2 : valid chart2 (fun l h e s => F l (h*e) (h*s) h)) :
    let t := (o x c ω m-1)/δ x c
    F false (1-x) (1/c) t ∨ F true (1-x) (1/c) t := by
  have g := w.toTriangle
  have hd := g.δ_pos
  apply atlas c0 c1 c2 (sub_pos.mpr g.x1) (by linarith [g.x0])
    (div_nonneg zero_le_one g.c0.le) ((div_le_one g.c0).mpr g.c1.le)
    (div_nonneg (sub_nonneg.mpr w.o_bounds.1.le) hd.le)
  rw [div_le_one hd]
  have hw := w.o_bounds.2
  unfold Z at hw
  linarith

end KdsAll.Cover
