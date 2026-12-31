import Mathlib
open Set
namespace KerrCover
set_option maxHeartbeats 2000000
set_option maxRecDepth 8192

/-- An ordered list can advance through shared endpoints or overlaps. -/
def Chain (L R : ι → ℝ) (b : ℝ) : ℝ → List ι → Prop
  | x, [] => b ≤ x
  | x, i :: tail => L i ≤ x ∧ x ≤ R i ∧ Chain L R b (R i) tail

theorem cover {L R : ι → ℝ} {a b : ℝ} {s : List ι} (h : Chain L R b a s)
    (hs : s ≠ []) (x : ℝ) (hx : x ∈ Icc a b) :
    ∃ i ∈ s, x ∈ Icc (L i) (R i) := by
  induction s generalizing a with
  | nil => contradiction
  | cons i tail ih =>
    rw [Chain] at h
    rcases le_or_gt x (R i) with h₁ | h₁
    · exact ⟨i, by simp, le_trans h.1 hx.1, h₁⟩
    · have h₂ : tail ≠ [] := by
        intro he
        have h₃ := h.2.2
        rw [he, Chain] at h₃
        exact (not_le.mpr h₁) (le_trans hx.2 h₃)
      obtain ⟨j,hj,hxj⟩ := ih h.2.2 h₂ ⟨le_of_lt h₁,hx.2⟩
      exact ⟨j, List.mem_cons_of_mem _ hj,hxj⟩

theorem uniform {L R c : ι → ℝ} {a b g : ℝ} {s : List ι}
    (chain : Chain L R b a s) (hs : s ≠ []) (pos : 0 < g)
    (bounds : ∀ i ∈ s, g ≤ c i) (C : ℝ → ℝ → ℝ)
    (localBound : ∀ i ∈ s, ∀ x ∈ Icc (L i) (R i),
      ∀ θ ∈ Icc 0 (Real.pi/2), c i ≤ C x θ) :
    ∀ x ∈ Icc a b, ∀ θ ∈ Icc 0 (Real.pi/2), 0 < g ∧ g ≤ C x θ := by
  intro x hx θ ht
  obtain ⟨i,hi,xi⟩ := cover chain hs x hx
  exact ⟨pos, (bounds i hi).trans (localBound i hi x xi θ ht)⟩

noncomputable def spin (n : ℕ) : ℝ := 2000*n / (1000000+(n:ℝ)^2)

theorem spin_order {i j : ℕ} (h : 1000 ≤ i) (h' : i ≤ j) :
    spin j ≤ spin i := by
  have a : (1000:ℝ) ≤ i := by exact_mod_cast h
  have b : (i:ℝ) ≤ j := by exact_mod_cast h'
  have p : (1000000:ℝ) ≤ (i:ℝ)*j := by nlinarith
  unfold spin
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg (sub_nonneg.mpr b) (sub_nonneg.mpr p)]

structure Row where
  l : ℕ
  r : ℕ
  floor : ℕ
  direct : ℕ
  high : ℕ
  rest : ℕ
  tail : ℕ
  net : ℕ

noncomputable def L (i : Row) := spin i.r
noncomputable def R (i : Row) := spin i.l
noncomputable def c (i : Row) : ℝ := i.net / 1000000
def valid (i : Row) (g : ℕ) : Prop :=
  g ≤ i.net ∧ i.net + i.direct + i.high + i.rest + i.tail ≤ i.floor
instance (i : Row) (g : ℕ) : Decidable (valid i g) := by unfold valid; infer_instance

def check (g : ℕ) : ℕ → List Row → Bool
  | n, [] => decide (n = 1040)
  | n, i :: t => decide (1000 ≤ i.l ∧ i.l ≤ n ∧ n ≤ i.r ∧ valid i g) && check g i.l t

theorem checked {g n : ℕ} {s : List Row} (h : check g n s = true) :
    Chain L R (spin 1040) (spin n) s ∧ ∀ i ∈ s, valid i g := by
  induction s generalizing n with
  | nil =>
    simp [check] at h
    subst n
    simp [Chain]
  | cons i s ih =>
    rw [check, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨a,b,d,f⟩,q⟩ := h
    obtain ⟨u,v⟩ := ih q
    refine ⟨?_,?_⟩
    · rw [Chain]
      exact ⟨spin_order (le_trans a b) d, spin_order a b,u⟩
    · intro j hj
      rcases List.mem_cons.mp hj with rfl | hj
      · exact f
      · exact v j hj

/-- These are the external estimates for the integrated sum at one angle. -/
def Estimate (i : Row) (value : ℝ) : Prop :=
  ∃ F D H P T : ℝ, (i.floor:ℝ) ≤ F ∧ D ≤ i.direct ∧ H ≤ i.high ∧
    P ≤ i.rest ∧ T ≤ i.tail ∧ F-D-H-P-T ≤ 1000000*value

theorem assembly {i : Row} {g : ℕ} {v : ℝ} (h : valid i g) (e : Estimate i v) :
    g / (1000000:ℝ) ≤ c i ∧ c i ≤ v := by
  rcases e with ⟨F,D,H,P,T,hF,hD,hH,hP,hT,hv⟩
  have cost : (i.net:ℝ)+i.direct+i.high+i.rest+i.tail ≤ i.floor := by
    exact_mod_cast h.2
  have hn : (g:ℝ) ≤ i.net := by exact_mod_cast h.1
  unfold c
  constructor <;> linarith

end KerrCover
#print axioms KerrCover.cover
#print axioms KerrCover.uniform
#print axioms KerrCover.spin_order
#print axioms KerrCover.checked
#print axioms KerrCover.assembly

namespace KerrCover
theorem finite_family {ι : Type} (s : Finset ι) (I : ι → Set ℝ)
    (c : ι → ℝ) (C : ℝ → ℝ → ℝ) (a b g : ℝ)
    (hg : 0 < g) (h : ∀ x ∈ Icc a b, ∃ i ∈ s, x ∈ I i)
    (hc : ∀ i ∈ s, g ≤ c i)
    (hl : ∀ i ∈ s, ∀ x ∈ I i, ∀ θ ∈ Icc 0 (Real.pi/2), c i ≤ C x θ) :
    ∀ x ∈ Icc a b, ∀ θ ∈ Icc 0 (Real.pi/2), 0 < g ∧ g ≤ C x θ := by
  intro x hx θ ht
  obtain ⟨j,hj,hxj⟩ := h x hx
  exact ⟨hg, (hc j hj).trans (hl j hj x hxj θ ht)⟩

/-- Here u and v stand for exp(-X) and exp(Y), respectively. -/
theorem rescale (u v T : ℝ) :
    u*v*(u*v + u/v - T) = (u*v)^2 + u^2 - u*v*T ∨ v = 0 := by
  by_cases hv : v = 0
  · exact Or.inr hv
  · left; field_simp

theorem gain (I t y u : ℝ) :
    (I + t/2)*u - y/2 = u*(I + t/2 - y/2) - (1-u)*y/2 := by ring

theorem loss {Γ D h e : ℝ} (hΓ : 0 ≤ Γ) (hΓ' : Γ ≤ 1) (he : 0 ≤ e)
    (bound : -e ≤ D) (thermal : -h ≤ Γ * D) :
    -min h e ≤ Γ * D := by
  rcases le_total h e with a | a
  · rwa [min_eq_left a]
  · rw [min_eq_right a]
    nlinarith
end KerrCover
#print axioms KerrCover.finite_family
#print axioms KerrCover.rescale
#print axioms KerrCover.gain
#print axioms KerrCover.loss
