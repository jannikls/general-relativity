import Mathlib
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity

open Set
namespace Ultra
structure Row where
  l : ℕ
  r : ℕ
  f : ℕ
  inner : ℕ
  outer : ℕ
  tail : ℕ
  net : ℕ
  pole : ℕ
  debit : ℕ
  axial : ℕ
  band : ℕ

noncomputable def spin (n : ℕ) : ℝ := n / 1000
noncomputable def units (n : ℕ) : ℝ := n / 1000000

def ok (g p b : ℕ) (u : Row) : Prop :=
  u.f = u.net + u.inner + u.outer + u.tail ∧ g ≤ u.net ∧
  u.pole = u.axial + u.debit ∧ p ≤ u.axial ∧ b ≤ u.band
instance (g p b : ℕ) (u : Row) : Decidable (ok g p b u) := by
  unfold ok
  infer_instance

def tiles (g p b : ℕ) (l r : ℕ) : List Row → Bool
  | [] => decide (l = r)
  | u :: us => decide (l = u.l ∧ u.r = l+1 ∧ ok g p b u) && tiles g p b u.r r us

theorem chain {g p b r : ℕ} (us : List Row) (l : ℕ)
    (ht : tiles g p b l r us = true) (hl : l < r)
    (a : ℝ) (ha : a ∈ Icc (spin l) (spin r)) :
    ∃ u ∈ us, ok g p b u ∧ a ∈ Icc (spin u.l) (spin u.r) := by
  induction us generalizing l with
  | nil =>
    simp [tiles] at ht
    exact (ne_of_lt hl ht).elim
  | cons u us ih =>
    simp only [tiles, Bool.and_eq_true, decide_eq_true_eq] at ht
    obtain ⟨⟨he,hstep,hgood⟩,ht⟩ := ht
    by_cases h : a ≤ spin u.r
    · exact ⟨u,List.mem_cons_self,hgood,he ▸ ha.1,h⟩
    · have hlt : u.r < r := by
        have h1 := lt_of_lt_of_le (lt_of_not_ge h) ha.2
        unfold spin at h1
        by_contra hn
        have h2 : (r:ℝ) ≤ u.r := by exact_mod_cast le_of_not_gt hn
        linarith
      obtain ⟨v,hv,hgood',hx⟩ := ih u.r ht hlt ⟨le_of_not_ge h,ha.2⟩
      exact ⟨v,List.mem_cons_of_mem u hv,hgood',hx⟩

def Estimate (C : ℝ → ℝ → ℝ) (u : Row) (a θ : ℝ) : Prop :=
  ∃ gain center outside rest : ℝ, units u.f ≤ gain ∧
    center ≤ units u.inner ∧ outside ≤ units u.outer ∧ rest ≤ units u.tail ∧
    gain - center - outside - rest ≤ C a θ

def Inputs (C : ℝ → ℝ → ℝ) (us : List Row) : Prop :=
  ∀ u ∈ us, ∀ a ∈ Icc (spin u.l) (spin u.r),
    ∀ θ ∈ Icc (0:ℝ) (1/4), Estimate C u a θ

def PoleInputs (C : ℝ → ℝ → ℝ) (us : List Row) : Prop :=
  ∀ u ∈ us, ∀ a ∈ Icc (spin u.l) (spin u.r),
    ∃ gain loss : ℝ, units u.pole ≤ gain ∧ loss ≤ units u.debit ∧ gain - loss ≤ C a 0

theorem assembly {g p b : ℕ} {u : Row} {C : ℝ → ℝ → ℝ} {a θ : ℝ}
    (hu : ok g p b u) (e : Estimate C u a θ) :
    units g ≤ units u.net ∧ units u.net ≤ C a θ := by
  obtain ⟨h,hg,_⟩ := hu
  obtain ⟨G,X,Y,Z,hG,hX,hY,hZ,hC⟩ := e
  have hn : (g:ℝ) ≤ u.net := by exact_mod_cast hg
  rw [h] at hG
  unfold units at *
  push_cast at hG
  constructor <;> linarith

theorem atPole {g p b : ℕ} {u : Row} {C : ℝ → ℝ → ℝ} {a : ℝ}
    (hu : ok g p b u)
    (e : ∃ G D : ℝ, units u.pole ≤ G ∧ D ≤ units u.debit ∧ G - D ≤ C a 0) :
    units p ≤ C a 0 := by
  obtain ⟨_,_,h,hp,_⟩ := hu
  obtain ⟨G,D,hG,hD,hC⟩ := e
  have hn : (p:ℝ) ≤ u.axial := by exact_mod_cast hp
  rw [h] at hG
  unfold units at *
  push_cast at hG
  linarith
#print axioms chain
#print axioms assembly
#print axioms atPole
end Ultra
