module
public import Coverage.High
public import Coverage.Plan
public import Coverage.Supplement

/-! Final coverage and its physical implication. In particular the
one-way location result does not assume existence of a monopole. -/
@[expose] public section
namespace Coverage
open ModeBounds Reduction

theorem terminal_chain :
    ((book 1).filter (fun v ↦ 6107 ≤ v.row.id)).map (fun v ↦ (v.row.id,v.lo,v.hi)) =
      [(6107,640000,659480), (6108,659480,678960), (6109,678960,698440),
       (6110,698440,717920), (6111,717920,723000)] ∧
    ceiling 0 = 723000 ∧ ceiling 1 = 723000 ∧ modulusCap = 723 := by
  decide

theorem no_regions (l : ℕ) (s : ℂ) : ¬ Region stored l s := by
  rintro ⟨k,hk,_,_,_,_,g,hg,_⟩
  have empty : stored k l = [] := by
    have h : k = 0 ∨ k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 ∨ k = 6 ∨ k = 7 := by omega
    rcases h with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl <;> rfl
  rw [empty] at hg
  exact List.not_mem_nil hg

theorem residual_empty (l : ℕ) (s : ℂ) : ¬ Residual l s := by
  rintro ⟨_,_,_,_,_,_,b,hb,_⟩
  rw [all_parents_closed.2] at hb
  exact List.not_mem_nil hb

variable {P A : ℕ → ℂ → Prop} {r : ℂ}

/-- First exclude all other spectral locations, even without a witness at r. -/
theorem location_only (D : Prior P r) (axial : AxialReduction A)
    (R : Angular P) (T : CertifiedTests P) (l : ℕ) (s : ℂ) (hs : HalfPlane s) :
    (P l s → l = 0 ∧ s = r) ∧ ¬ A l s := by
  refine ⟨?_,axial_exclusion axial l s hs⟩
  intro hp
  rcases lt_or_ge l 2 with hl|hl
  · have reach : ceiling l = 1000*modulusCap := by
      obtain ⟨_,hm,hd,hc⟩ := terminal_chain
      rcases (by omega : l = 0 ∨ l = 1) with rfl|rfl <;> omega
    apply T.finite.throughout D (by omega : l < 194) s hs _ hp
    rw [reach,Nat.cast_mul,Nat.cast_ofNat]
    exact mul_le_mul_of_nonneg_left
      ((Complex.abs_im_le_norm s).trans (R.modulus D hs hp).le) (by norm_num)
  exact False.elim ((certified_from_two D axial R T l hl s hs).1 hp)

/-- All degrees and the closed half-plane. Only the reverse polar implication
uses existence. The analytic reductions and contour tapes are explicit inputs. -/
theorem all_ell_closure (existsMode : P 0 r) (D : Prior P r)
    (axial : AxialReduction A) (R : Angular P) (T : CertifiedTests P) :
    ∀ l s, HalfPlane s → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  intro l s hs
  obtain ⟨loc,odd⟩ := location_only D axial R T l s hs
  refine ⟨⟨loc,?_⟩,odd⟩
  rintro ⟨rfl,rfl⟩
  exact existsMode

end Coverage
