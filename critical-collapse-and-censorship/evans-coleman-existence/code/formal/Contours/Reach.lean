module
public import Contours.Wide

/-! Reachable height from a specified starting point. For complete
parents above holes this starts at the parent's own lower edge. -/
@[expose] public section
namespace Contours

open Reduction

def reach : ℕ → List Band → ℕ
  | a, [] => a
  | a, b :: bs => reach (if b.lo ≤ a then max a b.hi else a) bs

def Outside (t : ℝ) (bs : List Band) : Prop :=
  ∀ b ∈ bs, t < b.lo ∨ (b.hi:ℝ) < t

theorem reach_strict {t : ℝ} {a : ℕ} {bs : List Band}
    (ho : Outside t bs) (ha : (a:ℝ) < t) : (reach a bs:ℝ) < t := by
  induction bs generalizing a with
  | nil => exact ha
  | cons b bs ih =>
    rw [reach]
    apply ih (fun v hv ↦ ho v (List.mem_cons_of_mem _ hv))
    split
    next h =>
      have he : (b.lo:ℝ) ≤ a := by exact_mod_cast h
      rw [Nat.cast_max]
      exact max_lt ha ((ho b List.mem_cons_self).resolve_left (he.trans ha.le).not_gt)
    exact ha

theorem reach_edge {a : ℕ} {bs : List Band} (ho : Outside a bs) :
    reach a bs = a := by
  induction bs with
  | nil => rfl
  | cons b bs ih =>
    rw [reach]
    have he : (if b.lo ≤ a then max a b.hi else a) = a := by
      split
      next h =>
        have hlo : (b.lo:ℝ) ≤ a := by exact_mod_cast h
        have hhi := ((ho b List.mem_cons_self).resolve_left hlo.not_gt).le
        exact max_eq_left (by exact_mod_cast hhi)
      rfl
    rw [he]
    exact ih (fun v hv ↦ ho v (List.mem_cons_of_mem _ hv))

def progress (l : ℕ) (b : Band) (bs : List Band) : ℕ := reach (max (Charts.anchor l) b.lo) bs

theorem progress_escape {l : ℕ} {b : Band} {bs : List Band} {t : ℝ}
    (ho : Outside t bs) (ha : (Charts.anchor l:ℝ) < t) (hl : (b.lo:ℝ) ≤ t) :
    (progress l b bs:ℝ) < t ∨ (progress l b bs = b.lo ∧ (b.lo:ℝ) = t) := by
  unfold progress
  rcases hl.lt_or_eq with h|h
  · exact Or.inl (reach_strict ho (by rw [Nat.cast_max]; exact max_lt ha h))
  subst t
  have he : Charts.anchor l ≤ b.lo := by exact_mod_cast ha.le
  rw [max_eq_right he]
  exact Or.inr ⟨reach_edge ho,rfl⟩

end Contours
