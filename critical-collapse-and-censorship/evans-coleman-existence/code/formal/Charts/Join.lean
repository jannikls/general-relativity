module
public import Charts.Base

/-! Composition of an ordered list of closed current intervals. At any
fixed degree the certified threshold is updated only when the interval
overlaps the currently certified reciprocal cutoff and extends it. -/
@[expose] public section
namespace Charts

open Reduction

structure Range where
  first : ℕ
  last : ℕ
  lo : ℕ
  hi : ℕ
  den : ℕ

def Range.Accepted (v : Range) (P : ℕ → ℂ → Prop) : Prop :=
  ∀ l, v.first ≤ l → l ≤ v.last → Slab P l ((v.lo:ℝ)/v.den) ((v.hi:ℝ)/v.den)

def update (l : ℕ) (z : ℕ × ℕ) (v : Range) : ℕ × ℕ :=
  if v.first ≤ l ∧ l ≤ v.last ∧ 0 < v.den ∧ 0 < z.1 ∧
     v.lo*z.1 ≤ z.2*v.den ∧ z.2*v.den < v.hi*z.1 then (v.den,v.hi) else z

theorem update_valid {P : ℕ → ℂ → Prop} {l : ℕ} {z : ℕ × ℕ} {v : Range}
    (old : RationalCurrent P l z.1 z.2) (new : v.Accepted P) :
    RationalCurrent P l (update l z v).1 (update l z v).2 := by
  unfold update
  split
  next h =>
    obtain ⟨hl,hu,hd,hz,ho,_⟩ := h
    apply Slab.join old (new l hl hu)
    rw [div_le_div_iff₀ (by exact_mod_cast hd) (by exact_mod_cast hz)]
    exact_mod_cast ho
  exact old

def compose (l : ℕ) (z : ℕ × ℕ) (vs : List Range) := vs.foldl (update l) z

theorem compose_valid {P : ℕ → ℂ → Prop} {l : ℕ} {z : ℕ × ℕ}
    (old : RationalCurrent P l z.1 z.2) {vs : List Range} (cert : ∀ v ∈ vs, v.Accepted P) :
    RationalCurrent P l (compose l z vs).1 (compose l z vs).2 := by
  induction vs generalizing z with
  | nil => exact old
  | cons v vs ih =>
    exact ih (update_valid old (cert v List.mem_cons_self))
      (fun t ht ↦ cert t (List.mem_cons_of_mem _ ht))

abbrev sameRatio (a b : ℕ × ℕ) : Prop := 0 < a.1 ∧ 0 < a.2 ∧ 0 < b.1 ∧ a.2*b.1 = b.2*a.1

theorem reduce_ratio {a b : ℕ × ℕ} {P : ℕ → ℂ → Prop} {l : ℕ}
    (h : sameRatio a b) (R : RationalCurrent P l b.1 b.2) :
    RationalCurrent P l a.1 a.2 := by
  have he : (a.2:ℝ)/a.1 = (b.2:ℝ)/b.1 := by
    rw [div_eq_div_iff (by exact_mod_cast h.1.ne') (by exact_mod_cast h.2.2.1.ne')]
    exact_mod_cast h.2.2.2
  unfold RationalCurrent
  rw [he]
  exact R

end Charts
