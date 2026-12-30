import Gap
import Partner
import Quartic
open YM
noncomputable section
namespace Referee
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

def flat (E : Type) [NormedAddCommGroup E] [InnerProductSpace ℝ E] (e : ℝ) :
    Certificate E ℝ where
  energy u := e * ‖u‖^2
  proj := 0
  V := ⊥
  fin := by infer_instance
  residual _ := 0

theorem pairFlat (P : (ℝ × ℝ) →ₗ[ℝ] E) (hi : Function.Injective P) (e : ℝ) :
    HasPair (flat E e) e := by
  exact ⟨P,hi,fun _ => le_rfl⟩

theorem flatIff (P : (ℝ × ℝ) →ₗ[ℝ] E) (hi : Function.Injective P) (e L δ : ℝ) :
    Valid (flat E e) L δ True True ↔ L+δ ≤ e := by
  constructor
  · intro h
    let x := P (1,0)
    have hx : x ≠ 0 := by
      intro he
      have ht := hi (he.trans (map_zero P).symm)
      simp at ht
    have hm : x ∈ LinearMap.ker (flat E e).proj := by simp [flat]
    have hb := h.1 trivial x hm
    simp only [shifted,flat] at hb
    apply le_of_mul_le_mul_right _ (show (0:ℝ) < ‖x‖^2 by positivity)
    linarith
  · intro h
    refine ⟨?_,?_,?_,?_⟩
    · intro _ u _
      simp only [shifted,flat]
      nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg ‖u‖)]
    · intro u _ v hv
      have : v = 0 := by simpa [flat] using hv
      subst v
      simp [flat,shifted]
    · intro _ v hv hn
      exact False.elim (hn (by simpa [flat] using hv))
    · simp [flat]

theorem strictFloorInsufficient (P : (ℝ × ℝ) →ₗ[ℝ] E) (hi : Function.Injective P)
    (L δ : ℝ) (hd : 0 < δ) :
    ∃ (C : Certificate E ℝ) (e : ℝ), HasPair C e ∧ L < e ∧ ¬ Valid C L δ True True := by
  refine ⟨flat E (L+δ/2), L+δ/2, pairFlat P hi _, by linarith, ?_⟩
  rw [flatIff P hi]
  linarith

set_option maxRecDepth 8000 in
theorem tableExact : ∀ i : Fin 61, 2 ≤ i.val →
    row shiftRow i.val + row gainRow i.val =
    (if i.val = 2 then 1139 else if i.val ≤ 28 then 1100 else if i.val ≤ 39 then 1112 else 1121) := by
  decide +kernel
-- Avoid feeding the second-even bound in as an odd hypothesis at two.
theorem twoSlots {R : Type} [AddCommGroup R] [Module ℝ R] [FiniteDimensional ℝ R]
    (C : Certificate E R) (even up : ℝ)
    (ceiling : up ≤ 9/8*(2:ℕ) - (row gainRow 2 : ℝ)/1000)
    (pair : HasPair C even)
    (valid : Valid C (9/8*(2:ℕ) + (row shiftRow 2 : ℝ)/1000)
      ((row roomRow 2 : ℝ)/1000) True True) :
    (1139:ℝ)/1000 ≤ even - up := by
  let L : ℝ := 9/8*(2:ℕ) + (row shiftRow 2 : ℝ)/1000
  have data : FiniteInput C 2 even (max even L) up :=
    ⟨ceiling,le_max_right _ _,pair,valid⟩
  have bound := finiteGap C 2 (by decide) (by decide) even (max even L) up data
  simpa only [↓reduceIte, min_eq_left (le_max_left even L)] using bound
end Referee
#print axioms Referee.twoSlots
#print axioms Referee.pairFlat
#print axioms Referee.flatIff
#print axioms Referee.strictFloorInsufficient
#print axioms Referee.tableExact
