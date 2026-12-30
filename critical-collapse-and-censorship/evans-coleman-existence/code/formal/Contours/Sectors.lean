module
public import Contours.Restricted

/-! Orthogonal field classes and frequency penalties with different
constants on the individual classes. The support implication needed
for each projected physical map is an input. -/
@[expose] public section
namespace Contours
open ModeBounds Reduction Matrix

variable {ι β J : Type*} [Fintype ι] [DecidableEq β]

def projectClass (tag : ι → β) (b : β) (x : ι → ℂ) (i : ι) :=
  if tag i = b then x i else (0:ℂ)

theorem class_orthogonal (tag : ι → β) {b c : β} (h : b ≠ c) (x y : ι → ℂ) :
    star (projectClass tag b x) ⬝ᵥ projectClass tag c y = 0 := by
  apply Finset.sum_eq_zero
  intro i _
  by_cases he : tag i = b
  · simp [projectClass,he,h]
  simp [projectClass,he]

theorem class_squares [Fintype β] (tag : ι → β) (x : ι → ℂ) :
    (∑ b, ∑ i, ‖projectClass tag b x i‖^2) = ∑ i, ‖x i‖^2 := by
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.sum_eq_single (tag i)]
  · simp [projectClass]
  · intro j _ hj
    simp [projectClass,Ne.symm hj]
  · simp

theorem class_transport (tag : ι → β) (out : J → β) (b : β) (A : Matrix J ι ℂ)
    (h : ∀ j i, A j i ≠ 0 → out j = tag i) (x : ι → ℂ) :
    A *ᵥ projectClass tag b x = projectClass out b (A *ᵥ x) := by
  funext j
  simp only [projectClass,mulVec,dotProduct]
  by_cases hj : out j = b
  · rw [ite_eq_left hj]
    apply Finset.sum_congr rfl
    intro i _
    by_cases hz : A j i = 0
    · simp [hz]
    rw [ite_eq_left ((h j i hz).symm.trans hj)]
  rw [ite_eq_right hj]
  apply Finset.sum_eq_zero
  intro i _
  by_cases hz : A j i = 0
  · simp [hz]
  rw [ite_eq_right (fun he ↦ hj ((h j i hz).trans he)),mul_zero]

/-- At each sphere the dimension, derivative estimates and norm
conversion factors may depend on the class. V denotes the norm of
the velocity-minus-shift combination in that class. -/
structure Sector (k : ℕ) (s : ℂ) (H : ℝ) where
  n : ℕ
  E : Fin k → Matrix (Fin n) (Fin n) ℂ
  v : Fin n → ℂ
  F : ℝ
  e : ℝ
  R : ℝ
  d : ℝ
  P : ℝ
  S : ℝ
  V : ℝ
  Ξ : ℝ
  Y : ℝ
  t : ℝ
  he : 0 ≤ e
  hf : 0 ≤ F
  hv : (∑ i, ‖v i‖^2) = F^2
  hE : ∀ j, (E j).IsHermitian
  h : ∀ j, (∑ i, ‖(E j *ᵥ v) i‖^2) ≤ (e*F)^2
  hy : let A : Matrix (Fin n) (Fin n) ℂ := s.re • (1 : Matrix (Fin n) (Fin n) ℂ) + ∑ j, E j
       Y^2 = ∑ i, ‖(A *ᵥ v) i + Complex.I*s.im*v i‖^2
  hF : F ≤ d*P
  hP : 0 ≤ P
  hR : 0 ≤ R
  hV : V ≤ Y + R*F + S*P
  hV' : 0 ≤ V
  hΞ : d*(Real.sqrt (H^2+(8.9+k*e)^2)+R)+S ≤ Ξ
  ht : 0 ≤ t

variable {k : ℕ} {s : ℂ} {H : ℝ}

noncomputable def Sector.penalty (a : Sector k s H) :=
  a.t * (a.V^2 - a.Ξ^2 * a.P^2)

theorem Sector.nonpos (a : Sector k s H) (hs : HalfPlane s) (hr : s.re < 8.9)
    (hb : |s.im| ≤ H) : a.penalty ≤ 0 := by
  obtain ⟨ha,hu⟩ := shifted_strain a.E a.v a.he a.hf a.hv a.hE a.h hs hr
  exact combined_credit ha a.v a.hf hb a.hv hu a.hy a.hF a.hP a.hR a.hV a.hV' a.hΞ a.ht

theorem sector_penalties [Fintype J] (a : J → Sector k s H) (hs : HalfPlane s)
    (hr : s.re < 8.9) (hb : |s.im| ≤ H)
    {κ Z G P : ℝ} (hk : 0 ≤ κ) (hz : 0 ≤ Z) (hg : Z ≤ G*P) :
    κ*(Z^2-G^2*P^2) + (∑ b, (a b).penalty) ≤ 0 :=
  add_nonpos (restricted_credit hk hz hg)
    (Finset.sum_nonpos (fun b _ ↦ (a b).nonpos hs hr hb))

end Contours
