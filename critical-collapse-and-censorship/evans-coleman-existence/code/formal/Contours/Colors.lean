module
public import Contours.Jucys
public import Mathlib.Analysis.Matrix.PosDef

/-! The Jucys-Murphy lower bound for tensor words over three colors.
Slot none is distinguished. Raising one color commutes with the sum
of swaps. On the finite support of an eigenvector every nonzero
raising step strictly lowers the maximal sum of the color labels. -/
@[expose] public section
namespace Contours

open Finset Matrix

abbrev Word3 (ι : Type*) := Option ι → Fin 3

variable {ι : Type*} [DecidableEq ι]

def swapWord (i : ι) (w : Word3 ι) : Word3 ι := w ∘ Equiv.swap none (some i)

theorem swapWord_inv (i : ι) : Function.Involutive (swapWord i) := by
  intro w
  funext j
  simp [swapWord]

def paint (w : Word3 ι) (j : Option ι) (c : Fin 3) : Word3 ι :=
  fun i ↦ if i = j then c else w i

theorem paint_swap (i : ι) (w : Word3 ι) (j : Option ι) (c : Fin 3) :
    paint (swapWord i w) j c =
      swapWord i (paint w (Equiv.swap none (some i) j) c) := by
  funext r
  simp [paint,swapWord]

noncomputable def actSite (a b : Fin 3) (x : Word3 ι → ℝ)
    (w : Word3 ι) (j : Option ι) : ℝ :=
  if w j = a then x (paint w j b) else 0

noncomputable def raiseWord (s : Finset ι) (a b : Fin 3)
    (x : Word3 ι → ℝ) (w : Word3 ι) : ℝ :=
  actSite a b x w none + ∑ j ∈ s, actSite a b x w (some j)

noncomputable def sumSwaps (s : Finset ι) (x : Word3 ι → ℝ) (w : Word3 ι) : ℝ :=
  ∑ i ∈ s, x (swapWord i w)

theorem act_turn (a b : Fin 3) (x : Word3 ι → ℝ) (w : Word3 ι)
    (i : ι) (j : Option ι) :
    actSite a b x (swapWord i w) j =
      actSite a b (fun v ↦ x (swapWord i v)) w (Equiv.swap none (some i) j) := by
  simp only [actSite,paint_swap]
  rfl

theorem raise_turn (s : Finset ι) (a b : Fin 3) (x : Word3 ι → ℝ)
    (w : Word3 ι) (i : ι) (hi : i ∈ s) :
    raiseWord s a b x (swapWord i w) =
      raiseWord s a b (fun v ↦ x (swapWord i v)) w := by
  have he : (∑ j ∈ s.erase i, actSite a b x (swapWord i w) (some j)) =
      ∑ j ∈ s.erase i, actSite a b (fun v ↦ x (swapWord i v)) w (some j) := by
    apply Finset.sum_congr rfl
    intro j hj
    have hn := (mem_erase.mp hj).1
    rw [act_turn,Equiv.swap_apply_of_ne_of_ne (by simp) (by simp [hn])]
  unfold raiseWord
  rw [← sum_erase_add _ _ hi, ← sum_erase_add s (fun j ↦
    actSite a b (fun v ↦ x (swapWord i v)) w (some j)) hi, he]
  rw [act_turn,act_turn,Equiv.swap_apply_left,Equiv.swap_apply_right]
  ring

theorem raise_linear (s : Finset ι) (a b : Fin 3) (x : Word3 ι → ℝ) (t : ℝ) :
    raiseWord s a b (t • x) = t • raiseWord s a b x := by
  funext w
  simp [raiseWord,actSite,mul_add,mul_sum]

theorem raise_commute (s : Finset ι) (a b : Fin 3) (x : Word3 ι → ℝ) :
    sumSwaps s (raiseWord s a b x) = raiseWord s a b (sumSwaps s x) := by
  funext w
  have he (j : Option ι) : actSite a b (sumSwaps s x) w j =
      ∑ i ∈ s, actSite a b (fun v ↦ x (swapWord i v)) w j := by
    by_cases h : w j = a <;> simp [actSite, h, sumSwaps]
  calc
    _ = ∑ i ∈ s, raiseWord s a b (fun v ↦ x (swapWord i v)) w :=
      Finset.sum_congr rfl fun i hi ↦ raise_turn s a b x w i hi
    _ = _ := by
      simp only [raiseWord, Finset.sum_add_distrib, he]
      rw [Finset.sum_comm]

variable [Fintype ι]

def score (w : Word3 ι) : ℕ := ∑ i, (w i).val

theorem paint_higher (w : Word3 ι) (j : Option ι) (b : Fin 3) (h : w j < b) :
    score w < score (paint w j b) := by
  unfold score
  apply Finset.sum_lt_sum
  · intro i _
    by_cases hi : i = j
    · subst i
      simpa [paint] using (show (w j).val ≤ b.val from h.le)
    simp [paint,hi]
  exact ⟨j,mem_univ _,by simpa [paint] using (show (w j).val < b.val from h)⟩

theorem reduce_score {s : Finset ι} {a b : Fin 3} (hab : a < b)
    {x : Word3 ι → ℝ} {n : ℕ} (h : ∀ w, n+1 ≤ score w → x w = 0)
    (w : Word3 ι) (hw : n ≤ score w) : raiseWord s a b x w = 0 := by
  have he (j : Option ι) : actSite a b x w j = 0 := by
    unfold actSite
    split
    next ht =>
      exact h _ (Nat.succ_le_of_lt (hw.trans_lt (paint_higher w j b (ht ▸ hab))))
    rfl
  simp [raiseWord,he]

theorem killed_eigen {s : Finset ι} {t : ℝ} {x : Word3 ι → ℝ} (hx : x ≠ 0)
    (h : sumSwaps s x = t • x) (n : ℕ) (hn : ∀ w, n ≤ score w → x w = 0) :
    ∃ z : Word3 ι → ℝ, z ≠ 0 ∧ sumSwaps s z = t • z ∧
      ∀ a b : Fin 3, a < b → raiseWord s a b z = 0 := by
  induction n generalizing x with
  | zero => exact False.elim (hx (funext fun w ↦ hn w (Nat.zero_le _)))
  | succ n ih =>
    by_cases h0 : ∀ a b : Fin 3, a < b → raiseWord s a b x = 0
    · exact ⟨x,hx,h,h0⟩
    push Not at h0
    obtain ⟨a,b,hab,he⟩ := h0
    exact ih he (by rw [raise_commute,h,raise_linear]) (reduce_score hab hn)

omit [Fintype ι] in
theorem paint_double (w : Word3 ι) (b : Fin 3) :
    paint (paint w none b) none (w none) = w := by
  funext j
  cases j <;> simp [paint]

omit [Fintype ι] in
theorem paint_turn (w : Word3 ι) (b : Fin 3) (i : ι) (hi : w (some i) = b) :
    paint (paint w none b) (some i) (w none) = swapWord i w := by
  funext j
  cases j with
  | none => simp [paint,swapWord,hi]
  | some j =>
    by_cases h : j = i
    · subst j
      simp [paint,swapWord]
    simp [paint,swapWord,h,Equiv.swap_apply_of_ne_of_ne
      (show some j ≠ (none : Option ι) by simp) (show some j ≠ some i by simp [h])]

noncomputable def contribution (s : Finset ι) (x : Word3 ι → ℝ)
    (w : Word3 ι) (b : Fin 3) : ℝ :=
  ∑ i ∈ s, if w (some i) = b then x (swapWord i w) else 0

omit [Fintype ι] in
theorem lower_color {s : Finset ι} {x : Word3 ι → ℝ}
    (h : ∀ a b : Fin 3, a < b → raiseWord s a b x = 0)
    (w : Word3 ι) (b : Fin 3) (hb : b < w none) :
    contribution s x w b = -x w := by
  have he := congrFun (h b _ hb) (paint w none b)
  have hc : actSite b (w none) x (paint w none b) none = x w := by
    unfold actSite
    rw [paint_double]
    simp [paint]
  have hs : (∑ i ∈ s, actSite b (w none) x (paint w none b) (some i)) =
      contribution s x w b := by
    apply Finset.sum_congr rfl
    intro i _
    unfold actSite
    rw [show paint w none b (some i) = w (some i) by simp [paint]]
    split
    next hi => rw [paint_turn w b i hi]
    rfl
  change raiseWord s b (w none) x (paint w none b) = 0 at he
  rw [raiseWord,hc,hs] at he
  linarith

omit [Fintype ι] in
theorem turn_same (w : Word3 ι) (i : ι) (hi : w (some i) = w none) :
    swapWord i w = w := by
  rw [← paint_turn _ _ _ hi]
  have h : paint w none (w none) = w := by funext j; cases j <;> simp [paint]
  rw [h]
  funext j
  by_cases he : j = some i
  · subst j
    simp [paint,hi]
  simp [paint,he]

omit [Fintype ι] in
theorem same_color (s : Finset ι) (x : Word3 ι → ℝ) (w : Word3 ι) :
    contribution s x w (w none) =
      ((s.filter (fun i ↦ w (some i) = w none)).card:ℝ) * x w := by
  unfold contribution
  rw [← Finset.sum_filter]
  trans ∑ _ ∈ s.filter (fun i ↦ w (some i) = w none), x w
  · apply Finset.sum_congr rfl
    intro i hi
    rw [turn_same _ _ (Finset.mem_filter.mp hi).2]
  simp

omit [Fintype ι] in
theorem higher_color (s : Finset ι) {x : Word3 ι → ℝ} (w : Word3 ι)
    (hmax : ∀ z, x z ≠ 0 → z none ≤ w none)
    (b : Fin 3) (hb : w none < b) : contribution s x w b = 0 := by
  unfold contribution
  apply Finset.sum_eq_zero
  intro i _
  split
  next hi =>
    by_contra hn
    have := hmax (swapWord i w) hn
    simp [swapWord,hi] at this
    exact hb.not_ge this
  rfl

omit [Fintype ι] in
theorem eigen_at_max {s : Finset ι} {t : ℝ} {x : Word3 ι → ℝ}
    (h : sumSwaps s x = t • x)
    (hraised : ∀ a b : Fin 3, a < b → raiseWord s a b x = 0)
    (w : Word3 ι) (hw : x w ≠ 0) (hmax : ∀ z, x z ≠ 0 → z none ≤ w none) :
    -2 ≤ t := by
  let k := w none
  let count := (s.filter (fun i ↦ w (some i) = k)).card
  let lows := Finset.univ.filter (fun b ↦ b < k)
  have he (b : Fin 3) : contribution s x w b =
      (if b = k then (count:ℝ)*x w else 0) + (if b < k then -x w else 0) := by
    rcases lt_trichotomy b k with hb|hb|hb
    · rw [lower_color hraised w b hb, ite_eq_right hb.ne, ite_eq_left hb, zero_add]
    · subst b
      simpa only [k,count,ite_true,lt_self_iff_false,ite_false,add_zero] using same_color s x w
    rw [higher_color s w hmax b hb, ite_eq_right hb.ne', ite_eq_right hb.not_gt,add_zero]
  have hsum : t * x w = ∑ b : Fin 3, contribution s x w b := by
    change (t • x) w = _
    rw [← h]
    unfold contribution
    rw [Finset.sum_comm]
    simp [sumSwaps]
  have ht : t = (count:ℝ) - lows.card := by
    apply mul_right_cancel₀ hw
    rw [hsum]
    simp only [he,Finset.sum_add_distrib,Finset.sum_ite_eq']
    rw [← Finset.sum_filter]
    simp [lows,sub_eq_add_neg,add_mul]
  have hl : ∀ c : Fin 3, (Finset.univ.filter (fun b ↦ b < c)).card ≤ 2 := by decide
  have hc : (lows.card:ℝ) ≤ 2 := by exact_mod_cast hl k
  rw [ht]
  linarith [Nat.cast_nonneg (α := ℝ) count]

theorem eigen_lower {s : Finset ι} {t : ℝ} {x : Word3 ι → ℝ}
    (hx : x ≠ 0) (h : sumSwaps s x = t • x) : -2 ≤ t := by
  classical
  have bound : ∀ w : Word3 ι, score w < Fintype.card (Option ι)*2+1 := by
    intro w
    apply Nat.lt_succ_of_le
    unfold score
    calc
      _ ≤ ∑ _ : Option ι, 2 := Finset.sum_le_sum (fun i _ ↦ by have := (w i).isLt; omega)
      _ = _ := by simp
  obtain ⟨z,hz,hz',h0⟩ := killed_eigen hx h _ (fun w h ↦ False.elim ((bound w).not_ge h))
  have hs : (Finset.univ.filter fun w ↦ z w ≠ 0).Nonempty := by
    obtain ⟨v,hv⟩ := Function.ne_iff.mp hz
    exact ⟨v,Finset.mem_filter.mpr ⟨mem_univ _,hv⟩⟩
  obtain ⟨w, hw, hmax⟩ := Finset.exists_max_image _ (fun w : Word3 ι ↦ w none) hs
  exact eigen_at_max hz' h0 w (Finset.mem_filter.mp hw).2
    (fun v hv ↦ hmax v (Finset.mem_filter.mpr ⟨mem_univ _,hv⟩))

noncomputable def swapMatrix (s : Finset ι) : Matrix (Word3 ι) (Word3 ι) ℝ :=
  fun w v ↦ ∑ i ∈ s, if swapWord i w = v then 1 else 0

theorem swap_hermitian (s : Finset ι) : (swapMatrix s).IsHermitian := by
  apply Matrix.ext
  intro w v
  rw [conjTranspose_apply,star_trivial]
  unfold swapMatrix
  apply Finset.sum_congr rfl
  intro i _
  have he : swapWord i v = w ↔ swapWord i w = v :=
    (swapWord_inv i).eq_iff.trans eq_comm
  simp only [he]

theorem swap_action (s : Finset ι) (x : Word3 ι → ℝ) :
    swapMatrix s *ᵥ x = sumSwaps s x := by
  funext w
  simp only [mulVec, dotProduct, swapMatrix, Finset.sum_mul]
  rw [Finset.sum_comm]
  simp [sumSwaps]

theorem three_color_lower (ι : Type*) [DecidableEq ι] [Fintype ι] :
    SwapLower (swapWord (ι := ι)) := by
  classical
  intro x s
  let B : Matrix (Word3 ι) (Word3 ι) ℝ := swapMatrix s + (2:ℝ) • 1
  have hh : B.IsHermitian := (swap_hermitian s).add
    (Matrix.isHermitian_one.smul (star_trivial _))
  have he (v : Word3 ι → ℝ) : B *ᵥ v = sumSwaps s v + (2:ℝ) • v := by
    unfold B
    rw [add_mulVec, swap_action,smul_mulVec,one_mulVec]
  have hp : B.PosSemidef := by
    apply hh.posSemidef_iff_eigenvalues_nonneg.mpr
    intro i
    let v : Word3 ι → ℝ := ⇑(hh.eigenvectorBasis i)
    have hv : v ≠ 0 := (WithLp.ofLp_eq_zero 2).ne.2
      (hh.eigenvectorBasis.orthonormal.ne_zero i)
    have hm : sumSwaps s v = (hh.eigenvalues i-2) • v := by
      rw [sub_smul, eq_sub_iff_add_eq, ← he]
      exact hh.mulVec_eigenvectorBasis i
    change 0 ≤ hh.eigenvalues i
    linarith [eigen_lower hv hm]
  have hn := hp.dotProduct_mulVec_nonneg x
  rw [he,dotProduct_add,dotProduct_smul] at hn
  simp only [star_trivial,smul_eq_mul] at hn
  have hsum : x ⬝ᵥ sumSwaps s x = ∑ i ∈ s, ∑ r, x r * x (swapWord i r) := by
    simp only [dotProduct,sumSwaps,Finset.mul_sum]
    rw [Finset.sum_comm]
  rw [hsum] at hn
  have hx : x ⬝ᵥ x = quad x := by simp [dotProduct,quad,sq]
  rw [hx] at hn
  linarith

theorem swap_loss (R : ι → Word3 ι → ℝ)
    (hr : ∀ i w, R i (swapWord i w) = -R i w)
    (c : ι → ℝ) {M : ℝ} (hm : 0 ≤ M) (hc : ∀ i, 0 ≤ c i ∧ c i ≤ M)
    (hn : ∀ i, quad (R i) ≤ (c i)^2) :
    Real.sqrt (quad (fun w ↦ ∑ i, R i w)) ≤ 0.708*((∑ i, c i)+M) := by
  exact projection_round (Finset.sum_nonneg fun i _ ↦ (hc i).1) hm
    (projected_total swapWord swapWord_inv (three_color_lower ι) R hr c hm hc hn)

variable {β : Type*} [Fintype β]

def fiberSwap (i : ι) (p : β × Word3 ι) := (p.1, swapWord i p.2)

theorem fiber_lower (ι β : Type*) [DecidableEq ι] [Fintype ι] [Fintype β] :
    SwapLower (fiberSwap (ι := ι) (β := β)) := by
  intro x s
  unfold quad
  simp only [Fintype.sum_prod_type, fiberSwap, Finset.mul_sum]
  rw [Finset.sum_comm (s := s)]
  apply Finset.sum_le_sum
  intro b _
  simpa only [quad,Finset.mul_sum] using three_color_lower ι (fun w ↦ x (b,w)) s

/-- An arbitrary finite spectator index can include unpermuted
tensor components as well as real and imaginary parts. -/
theorem tensor_swap_loss (R : ι → β × Word3 ι → ℝ)
    (hr : ∀ i w, R i (fiberSwap i w) = -R i w)
    (c : ι → ℝ) {M : ℝ} (hm : 0 ≤ M) (hc : ∀ i, 0 ≤ c i ∧ c i ≤ M)
    (hn : ∀ i, quad (R i) ≤ (c i)^2) :
    Real.sqrt (quad (fun w ↦ ∑ i, R i w)) ≤ 0.708*((∑ i, c i)+M) := by
  have ht (i : ι) : Function.Involutive (fiberSwap (β := β) i) := by
    rintro ⟨b,w⟩
    exact Prod.ext rfl (swapWord_inv i w)
  exact projection_round (Finset.sum_nonneg fun i _ ↦ (hc i).1) hm
    (projected_total fiberSwap ht (fiber_lower ι β) R hr c hm hc hn)

end Contours
