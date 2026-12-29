import Rows
import Joint.Data
namespace Cert
open QG MeasureTheory
set_option linter.concreteInstances false
set_option maxHeartbeats 2600000
def valid (n : ℕ) : ℕ → M → Bool
| _, [] => true
| d, a::c => decide (d ≤ n) && decide (2*a.length ≤ d+1) && valid n (d+1) c

noncomputable section
def combi (T : ℤ) (n : ℕ) (d : ℕ) (c : M) (a : Atom) :=
  a.x ^ d * me a.x (cas a.J-T) (matrix T n a.B d c)
def part (T : ℤ) (n : ℕ) (d i : ℕ) (p : P) (a : Atom) :=
  a.x ^ d * ev (cas a.J-T) (block T n a.B d i p)
def value (T : ℤ) (A B : M) (a : Atom) :=
  me a.x ((cas a.J-T)*a.x) (if a.B then B else A)

variable [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {n : ℕ}
structure Reduced (μ : Measure Atom) (q : ℝ) (n : ℕ) : Prop where
  support : ∀ᵐ a ∂μ, Admiss a
  cubic : Mean μ exchange q
  rows : ∀ i j, i < j → 2 ≤ i+j → i+j ≤ n → Mean μ (row (diff i j)) 0

theorem blockZero (H : Reduced μ q n) (T : ℤ) (d i : ℕ) (p : P) (hd : 2 ≤ d)
    (hu : d ≤ n) (hv : 2*(i+p.length) ≤ d+1) : Mean μ (part T n d i p) 0 := by
  induction p generalizing i with
  | nil =>
    rw [show part T n d i [] = fun _ => 0 by funext v; simp [part,block,ev]]
    exact ⟨integrable_zero _ _ _, integral_zero _ _⟩
  | cons a p ih =>
    rw [List.length_cons] at hv
    have hh := (H.rows i (d-i) (by omega) (by omega) (by omega)).scale
        ((a:ℝ)*(n.factorial:ℝ)^2)
    have hz := hh.add (ih (i+1) (by omega))
    have eq : part T n d i (a::p) = fun v => ((a:ℝ)*(n.factorial:ℝ)^2) *
        row (diff i (d-i)) v + part T n d (i+1) p v := by
      funext v
      have e := edr T n v.B i (d-i) (cas v.J) v.x (by omega) (by omega)
      rw [show i+(d-i) = d by omega] at e
      simp only [part,block,ep,et,row]
      linear_combination a * e
    rw [eq]
    simpa only [mul_zero,add_zero] using hz

theorem matZero (H : Reduced μ q n) (T : ℤ) (d : ℕ) (c : M) (hd : 2 ≤ d)
    (hv : valid n d c = true) : Mean μ (combi T n d c) 0 := by
  induction c generalizing d with
  | nil =>
    rw [show combi T n d [] = fun _ => 0 by funext v; simp [combi,matrix,me]]
    exact ⟨integrable_zero _ _ _, integral_zero _ _⟩
  | cons a c ih =>
    simp only [valid,Bool.and_eq_true,decide_eq_true_eq] at hv
    have hz := (blockZero H T d 0 a hd hv.1.1 (by simpa using hv.1.2)).add
      (ih (d+1) (by omega) hv.2)
    have eq : combi T n d (a::c) = fun v => part T n d 0 a v + combi T n (d+1) c v := by
      funext v
      simp only [combi,part,matrix,me,pow_succ]
      ring
    rw [eq]
    simpa only [add_zero] using hz

omit [MeasurableSpace Atom] in
theorem exid (B : Bool) (L x : ℝ) : diff 0 1 B L x = - K B L x := by
  cases B <;> norm_num [K,diff,ordered,jac,Finset.sum_range_succ,
    Finset.prod_range_succ,Nat.factorial,Nat.choose]
  ring

def factor (n : ℕ) (D : ℤ) : ℝ := D * (n.factorial:ℝ)^2

theorem linked (H : Reduced μ q n) (hn : 1 ≤ n) (T D : ℤ) (c A B : M)
    (ha : good T n false ([D]::c) A = true) (hb : good T n true ([D]::c) B = true)
    (hv : valid n 2 c = true) :
    Mean μ (value T A B) (-factor n D*q) := by
  have he : value T A B = fun a => -factor n D * exchange a + combi T n 2 c a := by
    funext a
    have h : good T n a.B ([D]::c) (if a.B then B else A) = true := by
      cases a.B <;> assumption
    have e := eeq h a.x (cas a.J-T)
    have ee := edr T n a.B 0 1 (cas a.J) a.x (by omega) hn
    rw [exid] at ee
    rw [eexpand] at e
    unfold value
    rw [e]
    simp only [me,matrix,block,ev,ep,et,combi,exchange,factor,Nat.sub_zero] 
    linear_combination D * ee
  rw [he]
  simpa only [add_zero] using (H.cubic.scale (-factor n D)).add (matZero H T 2 c le_rfl hv)

def cost (e f : ℤ) (a : Atom) : ℝ :=
  if a.B then (if a.J = 4 then 1 else (f:ℝ)) else (e:ℝ)

structure Evidence (J n : ℕ) (e f b D : ℤ) (c A B : M) : Prop where
  hn : 1 ≤ n
  hd : 0 < D
  validRows : valid n 2 c = true
  matchA : good (spin J) n false ([D]::c) A = true
  matchB : good (spin J) n true ([D]::c) B = true
  fourOK : four B (spin J) b = true
  lowA : ∀ j, j%2 = 0 → j < J → At (price (e*b) A) (spin J) j
  lowB : ∀ j, 5 ≤ j → j < J → At (price (f*b) B) (spin J) j
  highA : OK (price (e*b) A)
  highB : OK (price (f*b) B)

variable {J : ℕ} {e f b D : ℤ} {c A B : M}
omit [MeasurableSpace Atom] in
theorem action (E : Evidence J n e f b D c A B) (a : Atom) (ha : Admiss a) :
    0 ≤ b * cost e f a + value (spin J) A B a ∧
    (a.B = true → a.J = 4 → a.x < 1 → 0 < b * cost e f a + value (spin J) A B a) := by
  obtain ⟨hj,hx,hu⟩ := ha
  cases hB : a.B with
  | false =>
    simp only [hB,Bool.false_eq_true,↓reduceIte] at hj
    have H := if h : a.J < J then E.lowA _ hj h else atTail _ J E.highA _ (by omega)
    simpa [cost,value,hB,eprice,mul_comm (b:ℝ)] using H _ hx hu
  | true =>
    simp only [hB,↓reduceIte] at hj
    by_cases hj4 : a.J = 4
    · have h0 := sound _ _ E.fourOK hx.le hu
      norm_num [ep,ev,ediag] at h0
      simp only [cost,hB,hj4,↓reduceIte,mul_one,value,true_implies]
      constructor
      · norm_num [cas]
        linarith
      · exact atFour _ _ _ E.fourOK _ hx
    · have H := if h : a.J < J then E.lowB _ (by omega) h else atTail _ J E.highB _ (by omega)
      simpa [cost,value,hB,hj4,eprice,mul_comm (b:ℝ)] using H _ hx hu

theorem support (E : Evidence J n e f b D c A B) (H : Reduced μ q n) {m : ℝ}
    (hm : Mean μ (cost e f) m) :
    q ≤ b / factor n D * m ∧
    (0 < q → (∀ᵐ a ∂μ, a.B = true → a.J = 4 → a.x < 1) → q < b / factor n D * m) := by
  have hc := (hm.scale b).add (linked H E.hn _ _ _ _ _ E.matchA E.matchB E.validRows)
  have he := hc.nonneg (by filter_upwards [H.support] with a ha using (action E a ha).1)
  have hf : 0 < factor n D := by have := E.hd; unfold factor; positivity
  rw [div_mul_eq_mul_div,le_div_iff₀ hf,lt_div_iff₀ hf]
  constructor
  · linarith
  intro hq hn
  by_contra! h
  have hz : (b:ℝ)*m + -factor n D*q = 0 := by linarith
  rw [hz] at hc
  have neg := hc.scale (-1)
  rw [mul_zero] at neg
  have hv := neg.vanish (by
    filter_upwards [H.support] with a ha
    exact mul_nonpos_of_nonpos_of_nonneg (by norm_num) (action E a ha).1)
  have hh : ∀ᵐ a ∂μ, exchange a ≤ 0 := by
    filter_upwards [H.support,hn,hv] with a ha hn hv
    have hx := ha.2.1
    unfold exchange K
    split
    next ht =>
      have hj := ha.1
      simp only [ht,↓reduceIte] at hj
      have j5 : 5 ≤ a.J := by
        by_contra! hlt
        have h4 : a.J = 4 := by omega
        have v := (action E a ha).2 ht h4 (hn ht h4)
        linarith
      have hj' : (5:ℝ) ≤ a.J := by exact_mod_cast j5
      exact mul_nonpos_of_nonneg_of_nonpos hx.le (by unfold cas; nlinarith)
    next => exact mul_nonpos_of_nonpos_of_nonneg (by linarith) (by unfold cas; positivity)
  have hq' := (H.cubic.scale (-1)).nonneg (by
    filter_upwards [hh] with a ha
    simpa using ha)
  linarith
end
end Cert
