import PoleHigh
open Set
namespace Polar
noncomputable section
set_option maxHeartbeats 3000000
structure Row where
  l : ℕ
  r : ℕ
  gain : ℕ
  gPlus : ℕ
  gMinus : ℕ
  pPlus : ℕ
  pMinus : ℕ
  wPlus : ℕ
  wMinus : ℕ

def Row.g (i : Row) := i.gPlus+i.gMinus
def Row.p (i : Row) := i.pPlus+i.pMinus
def Row.w (i : Row) := i.wPlus+i.wMinus
def L (i : Row) : ℝ := i.l / 7400
def R (i : Row) : ℝ := i.r / 7400
def On (i : Row) (x : ℝ) := x ∈ Icc (L i) (R i)
def chain (last : ℕ) : ℕ → List Row → Bool
  | start, [] => decide (start = last)
  | start, i::is => decide (i.l = start ∧ i.l < i.r) && chain last i.r is

theorem cover {s : List Row} {l r : ℕ} (tile : chain r l s = true)
    (ne : s ≠ []) (x : ℝ) (hx : x ∈ Icc ((l:ℝ)/7400) ((r:ℝ)/7400)) :
    ∃ i ∈ s, On i x := by
  induction s generalizing l with
  | nil => contradiction
  | cons i is ih =>
    simp only [chain,Bool.and_eq_true,decide_eq_true_eq] at tile
    obtain ⟨⟨e,_⟩,rest⟩ := tile
    subst l
    rcases le_or_gt x (R i) with h|h
    · exact ⟨i,by simp,hx.1,h⟩
    · have more : is ≠ [] := by
        intro q
        subst is
        simp only [chain,decide_eq_true_eq] at rest
        unfold R at h
        rw [rest] at h
        exact (not_le_of_gt h) hx.2
      obtain ⟨j,hj,hxj⟩ := ih rest more ⟨h.le,hx.2⟩
      exact ⟨j,List.mem_cons_of_mem _ hj,hxj⟩

def test (f k : ℕ) (i : Row) : Bool :=
  decide (f+i.g+i.p+k*i.w ≤ i.gain)

def price (b : ℕ) (i : Row) : Bool :=
  decide (i.w * 7400^5 ≤ b*i.l^3*(7400^2+i.l^2))
def fast (i : Row) := decide (i.r ≤ 3256) || price 80000000 i

def Evidence (G P W : Field) (s : List Row) : Prop :=
  ∀ i ∈ s, ∀ a : ℝ, 0 < a → On i a →
    ∃ y u v p q w z : ℝ,
      (i.gain:ℝ) ≤ y ∧ u ≤ i.gPlus ∧ v ≤ i.gMinus ∧
      p ≤ i.pPlus ∧ q ≤ i.pMinus ∧ w ≤ i.wPlus ∧ z ≤ i.wMinus ∧
      y-u-v ≤ 10^9*scale a*G a 0 ∧ -(p+q) ≤ 10^9*scale a*P a 0 ∧
      -(w+z) ≤ 10^9*scale a*W a 0

def Supplemental (W : Field) (s : List Row) : Prop :=
  ∀ i ∈ s, ∀ a : ℝ, On i a → ∃ w z : ℝ, w ≤ i.wPlus ∧ z ≤ i.wMinus ∧
    -(w+z) ≤ 10^9*scale a*W a 0

variable {i : Row} {s : List Row} {G P W : Field} {a n : ℝ} {k f b : ℕ}
theorem sumG (h : Evidence G P W s) (hm : i ∈ s) (ha : 0 < a) (hx : On i a) :
    (i.gain:ℝ)-i.g ≤ 10^9*scale a*G a 0 := by
  obtain ⟨_,_,_,_,_,_,_,e,u,v,_,_,_,_,g,_,_⟩ := h i hm a ha hx
  unfold Row.g
  push_cast
  linarith
theorem sumP (h : Evidence G P W s) (hm : i ∈ s) (ha : 0 < a) (hx : On i a) :
    -(i.p:ℝ) ≤ 10^9*scale a*P a 0 := by
  obtain ⟨_,_,_,_,_,_,_,_,_,_,p,q,_,_,_,w,_⟩ := h i hm a ha hx
  unfold Row.p
  push_cast
  linarith
theorem sumW (h : Evidence G P W s) (hm : i ∈ s) (ha : 0 < a) (hx : On i a) :
    -(i.w:ℝ) ≤ 10^9*scale a*W a 0 := by
  obtain ⟨_,_,_,_,_,_,_,_,_,_,_,_,p,q,_,_,w⟩ := h i hm a ha hx
  unfold Row.w
  push_cast
  linarith
theorem supplementW (h : Supplemental W s) (hm : i ∈ s) (hx : On i a) :
    -(i.w:ℝ) ≤ 10^9*scale a*W a 0 := by
  obtain ⟨_,_,p,q,w⟩ := h i hm a hx
  unfold Row.w
  push_cast
  linarith

theorem readTest (t : test f k i = true) :
    (f:ℝ)+i.g+i.p+(k:ℝ)*i.w ≤ i.gain := by
  unfold test at t
  exact_mod_cast of_decide_eq_true t

theorem lower (h : Evidence G P W s) (hm : i ∈ s) (ha : 0 < a) (hx : On i a)
    (t : test f k i = true) (hn : n ∈ Icc (0:ℝ) k) :
    (f:ℝ)/10^9 ≤ scale a*mix G P W n a 0 := by
  have v := weightedTerm (sumW h hm ha hx) (Nat.cast_nonneg _) hn.1 hn.2
  unfold mix
  linarith only [v,sumG h hm ha hx,sumP h hm ha hx,readTest t]

theorem test_weaken {k' f' : ℕ} (t : test f k i = true) (hn : k' ≤ k) (hf : f' ≤ f) :
    test f' k' i = true := by
  simp only [test,decide_eq_true_eq] at *
  exact le_trans (Nat.add_le_add (Nat.add_le_add_right (Nat.add_le_add_right hf _) _)
    (Nat.mul_le_mul_right _ hn)) t

theorem scale_poly {x : ℝ} (h : 0 ≤ x) : x^3*(1+x^2) ≤ scale x := by
  apply mul_le_mul_of_nonneg_left _ (pow_nonneg h 3)
  simpa using Real.rpow_le_rpow_of_exponent_le (show (1:ℝ) ≤ 1+x^2 by nlinarith)
    (show (1:ℝ) ≤ 3/2 by norm_num)

theorem readPrice (t : price b i = true) : (i.w:ℝ) ≤ b*((L i)^3*(1+(L i)^2)) := by
  unfold price at t
  have h : (i.w:ℝ)*7400^5 ≤ b*(i.l:ℝ)^3*(7400^2+(i.l:ℝ)^2) := by
    exact_mod_cast of_decide_eq_true t
  unfold L
  linarith only [h]

theorem scale_price (hx : On i a) (t : price b i = true) : (i.w:ℝ) ≤ b*scale a := by
  have h : 0 ≤ L i := by unfold L; positivity
  exact (readPrice t).trans (mul_le_mul_of_nonneg_left
    ((scale_poly h).trans (scale_mono h hx.1)) (Nat.cast_nonneg _))

theorem unprice (ha : 0 < a) (hx : On i a) (t : price b i = true)
    (v : -(i.w:ℝ) ≤ 10^9*scale a*W a 0) : -(b:ℝ)/10^9 ≤ W a 0 := by
  apply le_of_mul_le_mul_left _ (scale_pos ha)
  linarith only [scale_price hx t,v]

theorem fastPrice (t : fast i = true) (hx : On i a) (ha : 2675/6037 ≤ a) :
    price 80000000 i = true := by
  simp only [fast,Bool.or_eq_true,decide_eq_true_eq] at t
  rcases t with h|h
  · have u : (i.r:ℝ) ≤ 3256 := by exact_mod_cast h
    have v := hx.2
    unfold R at v
    linarith
  · exact h

theorem priceFirst (h : a ∈ Icc top Photon.start) :
    a ∈ Icc (((2368:ℕ):ℝ)/7400) (((3848:ℕ):ℝ)/7400) := by
  unfold top Photon.start at h
  constructor <;> linarith [h.1,h.2]
theorem priceNext (h : a ∈ Icc (2675/6037:ℝ) (13/25)) :
    a ∈ Icc (((2368:ℕ):ℝ)/7400) (((3848:ℕ):ℝ)/7400) := by
  constructor <;> linarith [h.1,h.2]

theorem extractReserve (h : Supplemental W s) (c : chain 3848 2368 s = true)
    (ne : s ≠ []) (p : s.all (price 148000000) = true) (q : s.all fast = true) :
    Reserve W := by
  constructor
  · intro x hx
    obtain ⟨r,hr,v⟩ := cover c ne x (priceFirst hx)
    have t := List.all_eq_true.mp p r hr
    exact le_trans (by norm_num) (unprice (top_pos.trans_le hx.1) v t (supplementW h hr v))
  · intro x hx
    obtain ⟨r,hr,v⟩ := cover c ne x (priceNext hx)
    have t := fastPrice (List.all_eq_true.mp q r hr) v hx.1
    have pos : 0 < x := lt_of_lt_of_le (by norm_num) hx.1
    exact le_trans (by norm_num) (unprice pos v t (supplementW h hr v))
end
end Polar
