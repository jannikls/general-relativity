module
public import ModeBounds.Multiplier
public import Mathlib.Algebra.BigOperators.Field
public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Data.Fintype.Pi

/-!
Sharp bound on the averaged divergence adjoint. A real component of B
has n ordered derivative slots; A has n+1 slots and a vector index.
No symmetry of B or permutation invariance of A is assumed.
-/
@[expose] public section
namespace ModeBounds

abbrev Word (n : ℕ) := Fin n → Fin 3

abbrev Slot (n : ℕ) := Word (n+1) × Fin 3

noncomputable def ins {n : ℕ} (B : Word n → ℝ) (i : Fin (n+1)) (a : Slot n) : ℝ :=
  if a.1 i = a.2 then B (a.1 ∘ i.succAbove) else 0

noncomputable def mask {n : ℕ} (B : Word n → ℝ) (i j : Fin (n+1)) (a : Word (n+1)) : ℝ :=
  if a i = a j then B (a ∘ i.succAbove)^2 else 0

theorem mask_sum {n : ℕ} (B : Word n → ℝ) (i j : Fin (n+1)) :
    ∑ a, mask B i j a = (if i = j then 3 else 1) * (∑ b, B b ^ 2) := by
  rw [← Equiv.sum_comp (Fin.insertNthEquiv (fun _ ↦ Fin 3) i), Fintype.sum_prod_type_right]
  by_cases h : i = j
  · subst j
    simp [mask, Fin.insertNth_comp_succAbove, ← Finset.mul_sum]
  obtain ⟨r, hr⟩ := Fin.exists_succAbove_eq (Ne.symm h)
  rw [ite_eq_right h, one_mul, ← hr]
  simp [mask, Fin.insertNth_comp_succAbove, Fin.insertNth_apply_same,
    Fin.insertNth_apply_succAbove]

theorem trace_cross {n : ℕ} (B : Word n → ℝ) (i j : Fin (n+1)) :
    ∑ a, ins B i a * ins B j a ≤ (if i = j then 3 else 1) * ∑ b, B b ^ 2 := by
  have he : ∀ a : Word (n+1),
      ∑ p, ins B i (a,p) * ins B j (a,p) =
      if a i = a j then B (a ∘ i.succAbove) * B (a ∘ j.succAbove) else 0 := by
    intro a
    simp [ins, ite_mul, mul_ite, eq_comm]
  rw [Fintype.sum_prod_type]
  have h : ∀ a : Word (n+1), 2 * (∑ p, ins B i (a,p) * ins B j (a,p)) ≤
      mask B i j a + mask B j i a := by
    intro a
    rw [he]
    by_cases h : a i = a j
    · simp only [mask, h, ↓reduceIte]
      nlinarith [sq_nonneg (B (a ∘ i.succAbove) - B (a ∘ j.succAbove))]
    · simp [mask, h, Ne.symm h]
  have hs := Finset.sum_le_sum (s := Finset.univ) (fun a _ ↦ h a)
  rw [← Finset.mul_sum, Finset.sum_add_distrib, mask_sum, mask_sum,
    show (if j = i then (3:ℝ) else 1) = (if i = j then 3 else 1) by simp [eq_comm]] at hs
  linarith

noncomputable def adj {n : ℕ} (B : Word n → ℝ) (a : Slot n) : ℝ :=
  (∑ i, ins B i a) / (n+1:ℝ)

theorem trace_adjoint {n : ℕ} (B : Word n → ℝ) :
    ∑ a, adj B a ^ 2 ≤ (1 + 2/(n+1:ℝ)) * ∑ b, B b ^ 2 := by
  have hsum : ∀ i : Fin (n+1), (∑ j, if i = j then (3:ℝ) else 1) = n+1+2 := by
    intro i
    have e : ∀ j, (if i = j then (3:ℝ) else 1) = 1 + (if i = j then 2 else 0) := by
      intro j
      split <;> norm_num
    simp_rw [e, Finset.sum_add_distrib]
    simp
  have swap : (∑ a, (∑ i, ins B i a)^2) =
      ∑ i, ∑ j, ∑ a, ins B i a * ins B j a := by
    simp_rw [pow_two, Finset.sum_mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    exact Finset.sum_comm
  simp only [adj, div_pow, ← Finset.sum_div]
  rw [swap, div_le_iff₀ (by positivity)]
  calc
    _ ≤ ∑ i : Fin (n+1), ∑ j, (if i = j then 3 else 1) * ∑ b, B b ^ 2 :=
      Finset.sum_le_sum fun i _ ↦ Finset.sum_le_sum fun j _ ↦ trace_cross B i j
    _ = _ := by
      simp_rw [← Finset.sum_mul, hsum]
      simp only [Finset.sum_const, nsmul_eq_mul, Finset.card_univ, Fintype.card_fin,
        Nat.cast_add, Nat.cast_one]
      field_simp

theorem trace_pairing {n : ℕ} (A : Slot n → ℝ) (B : Word n → ℝ) :
    (∑ a, A a * adj B a)^2 ≤ (∑ a, A a ^ 2) * ((1+2/(n+1:ℝ)) * ∑ b, B b ^ 2) :=
  (Finset.sum_mul_sq_le_sq_mul_sq _ A (adj B)).trans
    (mul_le_mul_of_nonneg_left (trace_adjoint B) (Finset.sum_nonneg fun _ _ ↦ sq_nonneg _))

noncomputable def avgTrace {n : ℕ} (A : Slot n → ℝ) (b : Word n) : ℝ :=
  (∑ i : Fin (n+1), ∑ p : Fin 3, A (i.insertNth p b,p)) / (n+1:ℝ)

theorem adjoint_identity {n : ℕ} (A : Slot n → ℝ) (B : Word n → ℝ) :
    ∑ a, A a * adj B a = ∑ b, avgTrace A b * B b := by
  simp only [adj, avgTrace, ← mul_div_assoc, div_mul_eq_mul_div, ← Finset.sum_div,
    Finset.mul_sum, Finset.sum_mul]
  congr 1
  rw [Finset.sum_comm, Finset.sum_comm (γ := Word n)]
  apply Finset.sum_congr rfl
  intro i _
  rw [Fintype.sum_prod_type, ← Equiv.sum_comp (Fin.insertNthEquiv (fun _ ↦ Fin 3) i),
    Fintype.sum_prod_type_right]
  simp [ins, Fin.insertNth_comp_succAbove, mul_ite]

theorem averaged_divergence {n : ℕ} (A : Slot n → ℝ) :
    ∑ b, (avgTrace A b)^2 ≤ (1+2/(n+1:ℝ)) * ∑ a, A a ^ 2 := by
  have he := trace_pairing A (avgTrace A)
  rw [adjoint_identity] at he
  simp only [← sq] at he
  have hn : 0 ≤ ∑ b, (avgTrace A b)^2 := Finset.sum_nonneg fun _ _ ↦ sq_nonneg _
  rcases hn.eq_or_lt with h|h
  · rw [← h]
    exact mul_nonneg (by positivity) (Finset.sum_nonneg fun _ _ ↦ sq_nonneg _)
  · apply (mul_le_mul_iff_left₀ h).mp
    rw [← pow_two, mul_comm (1 + _), mul_assoc]
    exact he

noncomputable def slotTrace {n : ℕ} (A : Slot n → ℝ) (i : Fin (n+1)) (b : Word n) : ℝ :=
  ∑ p : Fin 3, A (i.insertNth p b,p)

theorem cauchy_count {ι : Type*} [Fintype ι] (f : ι → ℝ) :
    (∑ i, f i)^2 ≤ (Fintype.card ι : ℝ) * ∑ i, (f i)^2 := by
  simpa using Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun _ ↦ (1:ℝ)) f

theorem swap_cost {n : ℕ} (A : Slot n → ℝ) (e : ℝ)
    (hs : ∀ i : Fin (n+1),
      ∑ b : Word n, ∑ p : Fin 3, (A ((0:Fin (n+1)).insertNth p b,p) -
        A (i.insertNth p b,p))^2 ≤ e^2) :
    ∑ b, (slotTrace A 0 b - avgTrace A b)^2 ≤ 3*e^2 := by
  have h1 : ∀ i, ∑ b, (slotTrace A 0 b - slotTrace A i b)^2 ≤ 3*e^2 := by
    intro i
    apply le_trans _ (mul_le_mul_of_nonneg_left (hs i) (by norm_num : (0:ℝ) ≤ 3))
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro b _
    rw [slotTrace, slotTrace, ← Finset.sum_sub_distrib]
    simpa only [Fintype.card_fin, Nat.cast_ofNat] using cauchy_count (fun p : Fin 3 ↦
      A ((0:Fin (n+1)).insertNth p b,p) - A (i.insertNth p b,p))
  have h2 : ∀ b, slotTrace A 0 b - avgTrace A b =
      (∑ i, (slotTrace A 0 b - slotTrace A i b)) / (n+1:ℝ) := by
    intro b
    rw [Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul, Finset.card_univ,
      Fintype.card_fin, Nat.cast_add, Nat.cast_one, avgTrace, sub_div, mul_div_cancel_left₀]
    · rfl
    · positivity
  simp only [h2, div_pow, ← Finset.sum_div]
  rw [div_le_iff₀ (by positivity)]
  calc
    _ ≤ ∑ b, (n+1:ℝ) * ∑ i, (slotTrace A 0 b - slotTrace A i b)^2 := by
      exact Finset.sum_le_sum fun b _ ↦ by
        simpa using cauchy_count (fun i ↦ slotTrace A 0 b - slotTrace A i b)
    _ = (n+1:ℝ) * ∑ i, ∑ b, (slotTrace A 0 b - slotTrace A i b)^2 := by
      rw [← Finset.mul_sum, Finset.sum_comm]
    _ ≤ (n+1:ℝ) * ∑ _i : Fin (n+1), 3*e^2 :=
      mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun i _ ↦ h1 i) (by positivity)
    _ = _ := by simp; ring

end ModeBounds
