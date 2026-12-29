module

public import GRLean.Interval

@[expose] public section

namespace GRLean.Compiler
open QInterval

/-- Each leaf proves a positive lower bound on the actual quotient. -/
def ratioCheck (p d : List ℚ) (I : QInterval) : CertTree → Bool
  | .leaf m q => decide (0 < q ∧ 0 < (enclosure m I d).lo ∧
      q * (enclosure m I d).hi ≤ (enclosure m I p).lo)
  | .split a b => ratioCheck p d I.left a && ratioCheck p d I.right b

theorem ratio_sound {p d : List ℚ} {I : QInterval} {tree : CertTree}
    (ok : ratioCheck p d I tree = true) :
    ∀ x : ℝ, I.Mem x → 0 < polyEval d x ∧ 0 < polyEval p x / polyEval d x := by
  induction tree generalizing I with
  | leaf m q =>
    simp only [ratioCheck, decide_eq_true_eq] at ok
    intro x hx
    have dmem := enclosure_sound m hx d
    have hd : 0 < polyEval d x := (Rat.cast_pos.mpr ok.2.1).trans_le dmem.1
    have hq : (0 : ℝ) < q := Rat.cast_pos.mpr ok.1
    have hp : (q : ℝ) * (enclosure m I d).hi ≤ (enclosure m I p).lo := by
      exact_mod_cast ok.2.2
    exact ⟨hd, hq.trans_le ((le_div_iff₀ hd).mpr
      ((mul_le_mul_of_nonneg_left dmem.2 hq.le).trans (hp.trans (enclosure_sound m hx p).1)))⟩
  | split a b ha hb =>
    simp only [ratioCheck, Bool.and_eq_true] at ok
    intro x hx
    exact (bisect_sound hx).elim (ha ok.1 x) (hb ok.2 x)

structure Panel where
  w : QInterval
  domain : QInterval
  linear : ℚ
  quadratic : ℚ
  tree : CertTree

def Panel.check (p : Panel) : Bool :=
  decide (0 ≤ p.domain.lo) && checkPosTree [1,p.linear,p.quadratic] p.domain p.tree

/-- A positive scaling and three one-sided bounds are enough. Coefficients
can vary with additional parameters throughout the exported panel. -/
def Panel.Positive (p : Panel) : Prop :=
  ∀ t x y z s : ℝ, p.domain.Mem t → 0 < s → s ≤ x →
    s * p.linear ≤ y → s * p.quadratic ≤ z → 0 < x + t * (y + t * z)

theorem panels_sound {ps : List Panel} (ok : ps.all Panel.check = true) :
    ∀ p ∈ ps, p.Positive := by
  intro p hp t x y z s ht hs hx hy hz
  have h := List.all_eq_true.mp ok p hp
  simp only [Panel.check, Bool.and_eq_true, decide_eq_true_eq] at h
  have ht0 : 0 ≤ t := (Rat.cast_nonneg.mpr h.1).trans ht.1
  have hl := checkPosTree_sound h.2 t ht
  simp only [polyEval, Rat.cast_one, mul_zero, add_zero] at hl
  calc
    0 < s * (1 + t * ((p.linear : ℝ) + t * p.quadratic)) := mul_pos hs hl
    _ = s + t * (s * p.linear + t * (s * p.quadratic)) := by ring
    _ ≤ _ := add_le_add hx (mul_le_mul_of_nonneg_left
      (add_le_add hy (mul_le_mul_of_nonneg_left hz ht0)) ht0)

structure Tail where
  start : ℚ
  c : ℚ
  k : ℚ
  f : ℚ
  g : ℚ

def Tail.check (h : Tail) := decide (h.start < 1 ∧ 0 < h.c ∧ 0 < h.k ∧
  0 < h.f ∧ 0 < h.f + 12*h.g)

def Tail.Positive (h : Tail) : Prop :=
  ∀ c k f g t : ℝ, h.c ≤ c → h.k ≤ k → h.f ≤ f → h.g ≤ g →
    0 ≤ t → t ≤ 12 → 0 < c ∧ 0 < k ∧ 0 < f + t*g

theorem tail_sound {h : Tail} (ok : h.check = true) : h.Positive := by
  simp only [Tail.check, decide_eq_true_eq] at ok
  obtain ⟨_, a,b,l,r⟩ := ok
  intro c k f g t hc hk hf hg ht hu
  refine ⟨(Rat.cast_pos.mpr a).trans_le hc, (Rat.cast_pos.mpr b).trans_le hk, ?_⟩
  have hl : 0 < f := (Rat.cast_pos.mpr l).trans_le hf
  have hr : 0 < (h.f : ℝ) + 12*h.g := by exact_mod_cast r
  rcases le_total 0 g with e | e
  · exact add_pos_of_pos_of_nonneg hl (mul_nonneg ht e)
  · linarith [mul_le_mul_of_nonpos_right hu e]

def joinCheck (l r : ℚ) (D : QInterval) : List Panel → Bool
  | [] => decide (l = r)
  | p :: ps => decide (p.w.lo = l ∧ p.domain.lo = D.lo ∧ p.domain.hi = D.hi) &&
      joinCheck p.w.hi r D ps

theorem join_sound {l r : ℚ} {D : QInterval} {ps : List Panel}
    (ok : joinCheck l r D ps = true) (w : ℝ) (hl : l ≤ w) (hr : w < r) :
    ∃ p ∈ ps, p.w.Mem w ∧ p.domain.lo = D.lo ∧ p.domain.hi = D.hi := by
  induction ps generalizing l with
  | nil =>
    simp only [joinCheck, decide_eq_true_eq] at ok
    exact False.elim (hr.not_ge (ok ▸ hl))
  | cons p ps ih =>
    simp only [joinCheck, Bool.and_eq_true, decide_eq_true_eq] at ok
    rcases le_total w (p.w.hi : ℝ) with h | h
    · exact ⟨p, List.mem_cons_self, ⟨ok.1.1.symm ▸ hl, h⟩, ok.1.2⟩
    obtain ⟨z,hz,hz'⟩ := ih ok.2 h
    exact ⟨z, List.mem_cons_of_mem _ hz, hz'⟩

structure Run where
  domain : QInterval
  panels : List Panel
  tail : Tail

def Run.check (r : Run) := r.panels.all Panel.check && r.tail.check &&
  joinCheck 0 r.tail.start r.domain r.panels

def Run.Valid (r : Run) : Prop :=
  (∀ p ∈ r.panels, p.Positive) ∧ r.tail.Positive ∧
  ∀ w ∈ Set.Icc (0:ℝ) 1, (r.tail.start : ℝ) ≤ w ∨
    ∃ p ∈ r.panels, p.w.Mem w ∧ p.domain.lo = r.domain.lo ∧ p.domain.hi = r.domain.hi

theorem runs_sound {rs : List Run} (ok : rs.all Run.check = true) : ∀ r ∈ rs, r.Valid := by
  intro r hr
  have h := List.all_eq_true.mp ok r hr
  simp only [Run.check, Bool.and_eq_true] at h
  refine ⟨panels_sound h.1.1, tail_sound h.1.2, fun w hw => ?_⟩
  exact or_iff_not_imp_left.mpr fun hn => join_sound h.2 w (by simpa using hw.1) (lt_of_not_ge hn)

/-- Tensor-product Bernstein nets. The compiler also emits a ring proof
identifying the expanded net with the source power polynomial. -/
noncomputable def blend (t : ℝ) (c : ℕ → ℝ) : ℕ → ℕ → ℝ
  | 0, i => c i
  | n+1, i => (1-t) * blend t c n i + t * blend t c n (i+1)

theorem blend_nonneg (t : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1) (c : ℕ → ℝ)
    (hc : ∀ i, 0 ≤ c i) (n i : ℕ) : 0 ≤ blend t c n i := by
  induction n generalizing i with
  | zero => exact hc i
  | succ n ih =>
    exact add_nonneg (mul_nonneg (sub_nonneg.mpr ht') (ih i)) (mul_nonneg ht (ih (i+1)))

def netCheck (c : List (List ℚ)) := c.all fun row => row.all fun q => decide (0 ≤ q)

noncomputable def tensor (c : List (List ℚ)) (m n : ℕ) (a z : ℝ) :=
  blend a (fun i => blend z (fun j => (((c[i]?.getD [])[j]?.getD 0 : ℚ) : ℝ)) n 0) m 0

theorem tensor_sound {c : List (List ℚ)} (ok : netCheck c = true)
    (m n : ℕ) {a z : ℝ} (ha : 0 ≤ a) (ha' : a ≤ 1) (hz : 0 ≤ z) (hz' : z ≤ 1) :
    0 ≤ tensor c m n a z := by
  apply blend_nonneg a ha ha'
  intro i
  apply blend_nonneg z hz hz'
  intro j
  apply Rat.cast_nonneg.mpr
  cases h : c[i]? with
  | none => simp
  | some row =>
    change 0 ≤ row[j]?.getD 0
    cases e : row[j]? with
    | none => exact le_rfl
    | some q =>
      have hr := List.all_eq_true.mp ok row (List.mem_of_getElem? h)
      exact of_decide_eq_true (List.all_eq_true.mp hr q (List.mem_of_getElem? e))

end GRLean.Compiler
