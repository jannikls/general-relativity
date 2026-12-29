module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.NormNum

@[expose] public section

/-! Exact closed intervals. All membership conclusions are about real numbers.
The order proof is erased from computations. No rounding operation is needed. -/
namespace GRLean

structure QInterval where
  lo : ℚ
  hi : ℚ
  ordered : lo ≤ hi

namespace QInterval

def dyadic (m : ℤ) (e : ℕ) : ℚ := m / (2 : ℚ)^e

def Mem (I : QInterval) (x : ℝ) : Prop := I.lo ≤ x ∧ x ≤ I.hi

def point (q : ℚ) : QInterval := ⟨q, q, le_rfl⟩

def add (I J : QInterval) : QInterval :=
  ⟨I.lo + J.lo, I.hi + J.hi, add_le_add I.ordered J.ordered⟩

def neg (I : QInterval) : QInterval := ⟨-I.hi, -I.lo, neg_le_neg I.ordered⟩

def sub (I J : QInterval) := I.add J.neg

def hull (I J : QInterval) : QInterval :=
  ⟨min I.lo J.lo, max I.hi J.hi, (min_le_left _ _).trans (I.ordered.trans (le_max_left _ _))⟩

def scale (q : ℚ) (I : QInterval) : QInterval :=
  (point (q * I.lo)).hull (point (q * I.hi))

def mul (I J : QInterval) : QInterval := (scale I.lo J).hull (scale I.hi J)

def sq (I : QInterval) : QInterval :=
  ⟨max 0 (I.mul I).lo, (I.mul I).hi, max_le
    ((show 0 ≤ I.lo * I.lo from mul_self_nonneg _).trans
      ((le_max_left _ _).trans (le_max_left _ _))) (I.mul I).ordered⟩

def Away (I : QInterval) : Prop := 0 < I.lo ∨ I.hi < 0

theorem away_iff (I : QInterval) : I.Away ↔ ¬I.Mem 0 := by
  simp only [Away, Mem, not_and_or, not_le, Rat.cast_pos, Rat.cast_lt_zero]

def inv (I : QInterval) (h : I.Away) : QInterval :=
  ⟨I.hi⁻¹, I.lo⁻¹, by
    rcases h with hp | hn
    · exact (inv_le_inv₀ (hp.trans_le I.ordered) hp).2 I.ordered
    · exact (inv_le_inv_of_neg hn (I.ordered.trans_lt hn)).2 I.ordered⟩

def pow (I : QInterval) : ℕ → QInterval
  | 0 => point 1
  | n+1 => (pow I n).mul I

variable {I J : QInterval} {x y : ℝ}

theorem point_sound (q : ℚ) : (point q).Mem q := ⟨le_rfl, le_rfl⟩

theorem add_sound (hx : I.Mem x) (hy : J.Mem y) : (I.add J).Mem (x + y) := by
  simp only [Mem, add, Rat.cast_add]
  exact ⟨add_le_add hx.1 hy.1, add_le_add hx.2 hy.2⟩

theorem neg_sound (hx : I.Mem x) : I.neg.Mem (-x) := by
  simp only [Mem, neg, Rat.cast_neg]
  exact ⟨neg_le_neg hx.2, neg_le_neg hx.1⟩

theorem sub_sound (hx : I.Mem x) (hy : J.Mem y) : (I.sub J).Mem (x - y) := by
  rw [sub_eq_add_neg]
  exact add_sound hx (neg_sound hy)

theorem hull_left (J : QInterval) (hx : I.Mem x) : (I.hull J).Mem x := by
  simp only [Mem, hull, Rat.cast_min, Rat.cast_max]
  exact ⟨(min_le_left _ _).trans hx.1, hx.2.trans (le_max_left _ _)⟩

theorem hull_right (I : QInterval) (hy : J.Mem y) : (I.hull J).Mem y := by
  simp only [Mem, hull, Rat.cast_min, Rat.cast_max]
  exact ⟨(min_le_right _ _).trans hy.1, hy.2.trans (le_max_right _ _)⟩

private theorem between_mul {z : ℝ} (hx : I.Mem x)
    (hl : J.Mem (I.lo * z)) (hr : J.Mem (I.hi * z)) : J.Mem (x * z) := by
  rcases le_total 0 z with h | h
  · exact ⟨hl.1.trans (mul_le_mul_of_nonneg_right hx.1 h),
      (mul_le_mul_of_nonneg_right hx.2 h).trans hr.2⟩
  · exact ⟨hr.1.trans (mul_le_mul_of_nonpos_right hx.2 h),
      (mul_le_mul_of_nonpos_right hx.1 h).trans hl.2⟩

theorem scale_sound (q : ℚ) (hy : J.Mem y) : (scale q J).Mem (q * y) := by
  rw [mul_comm]
  apply between_mul hy
  · rw [mul_comm, ← Rat.cast_mul]
    exact hull_left _ (point_sound _)
  · rw [mul_comm, ← Rat.cast_mul]
    exact hull_right _ (point_sound _)

theorem mul_sound (hx : I.Mem x) (hy : J.Mem y) : (I.mul J).Mem (x * y) :=
  between_mul hx (hull_left _ (scale_sound _ hy)) (hull_right _ (scale_sound _ hy))

theorem sq_sound (hx : I.Mem x) : I.sq.Mem (x^2) := by
  have h := mul_sound hx hx
  simp only [Mem, sq, Rat.cast_max, Rat.cast_zero, pow_two]
  exact ⟨max_le (mul_self_nonneg _) h.1, h.2⟩

theorem inv_sound (h : I.Away) (hx : I.Mem x) : (I.inv h).Mem x⁻¹ := by
  simp only [Mem, inv, Rat.cast_inv]
  rcases h with hp | hn
  · have hl : (0 : ℝ) < I.lo := by exact_mod_cast hp
    have h' := hl.trans_le hx.1
    exact ⟨(inv_le_inv₀ (h'.trans_le hx.2) h').2 hx.2, (inv_le_inv₀ h' hl).2 hx.1⟩
  · have hr : (I.hi : ℝ) < 0 := by exact_mod_cast hn
    have h' := hx.2.trans_lt hr
    exact ⟨(inv_le_inv_of_neg hr h').2 hx.2, (inv_le_inv_of_neg h' (hx.1.trans_lt h')).2 hx.1⟩

theorem pow_sound (hx : I.Mem x) (n : ℕ) : (I.pow n).Mem (x^n) := by
  induction n with
  | zero => simpa [pow] using point_sound 1
  | succ n ih => rw [pow_succ]; exact mul_sound ih hx

def mid (I : QInterval) := (I.lo + I.hi) / 2

def left (I : QInterval) : QInterval := ⟨I.lo, I.mid, by unfold mid; linarith [I.ordered]⟩
def right (I : QInterval) : QInterval := ⟨I.mid, I.hi, by unfold mid; linarith [I.ordered]⟩

theorem bisect_sound (hx : I.Mem x) : I.left.Mem x ∨ I.right.Mem x := by
  rcases le_total x (I.mid : ℝ) with h | h
  · exact .inl ⟨hx.1, h⟩
  · exact .inr ⟨h, hx.2⟩

end QInterval

open QInterval

/-- Power basis, constant coefficient first. -/
noncomputable def polyEval : List ℚ → ℝ → ℝ
  | [], _ => 0
  | a :: p, x => a + x * polyEval p x

def horner (I : QInterval) : List ℚ → QInterval
  | [] => point 0
  | a :: p => (point a).add (I.mul (horner I p))

theorem horner_sound {I : QInterval} {x : ℝ} (hx : I.Mem x) (p : List ℚ) :
    (horner I p).Mem (polyEval p x) := by
  induction p with
  | nil => simpa [horner, polyEval] using point_sound 0
  | cons a p ih => exact add_sound (point_sound a) (mul_sound hx ih)

-- Bernstein basis in de Casteljau form. Only indices 0 through n are read.
noncomputable def bernstein (c : ℕ → ℚ) (t : ℝ) : ℕ → ℕ → ℝ
  | 0, i => c i
  | n+1, i => (1-t) * bernstein c t n i + t * bernstein c t n (i+1)

def controlHull (c : ℕ → ℚ) : ℕ → ℕ → QInterval
  | 0, i => point (c i)
  | n+1, i => (controlHull c n i).hull (controlHull c n (i+1))

theorem blend_sound {I J : QInterval} {x y t : ℝ} (ht : 0 ≤ t) (ht' : t ≤ 1)
    (hx : I.Mem x) (hy : J.Mem y) : (I.hull J).Mem ((1-t)*x + t*y) := by
  have l := hull_left J hx
  have r := hull_right I hy
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left l.1 (sub_nonneg.mpr ht'),
      mul_le_mul_of_nonneg_left r.1 ht]
  · nlinarith [mul_le_mul_of_nonneg_left l.2 (sub_nonneg.mpr ht'),
      mul_le_mul_of_nonneg_left r.2 ht]

theorem bernstein_sound (c : ℕ → ℚ) {t : ℝ} (ht : 0 ≤ t) (ht' : t ≤ 1) (n i : ℕ) :
    (controlHull c n i).Mem (bernstein c t n i) := by
  induction n generalizing i with
  | zero => exact point_sound _
  | succ n ih => exact blend_sound ht ht' (ih i) (ih (i+1))

/-- The three degree-two controls used in the radial multiplier. -/
def controls (I : QInterval) (a b c : ℚ) (i : ℕ) : ℚ :=
  match i with
    | 0 => a + I.lo * (b + I.lo*c)
    | 1 => a + (I.lo+I.hi)*b/2 + I.lo*I.hi*c
    | _ => a + I.hi * (b + I.hi*c)

def quadHull (I : QInterval) (a b c : ℚ) := controlHull (controls I a b c) 2 0

theorem unit_parameter {I : QInterval} {x : ℝ} (hx : I.Mem x) :
    ∃ t : ℝ, 0 ≤ t ∧ t ≤ 1 ∧ x = (1-t)*I.lo + t*I.hi := by
    rcases lt_or_ge (I.lo : ℝ) I.hi with h | h
    · refine ⟨(x-I.lo)/(I.hi-I.lo), div_nonneg (sub_nonneg.mpr hx.1)
          (sub_nonneg.mpr h.le), (div_le_one (sub_pos.mpr h)).2 (by linarith [hx.2]), ?_⟩
      field_simp [sub_pos.mpr h]
      ring
    · exact ⟨0, le_rfl, zero_le_one, by linarith [hx.1, hx.2]⟩

theorem quadHull_sound {I : QInterval} {x : ℝ} (hx : I.Mem x) (a b c : ℚ) :
    (quadHull I a b c).Mem (polyEval [a,b,c] x) := by
  obtain ⟨t, ht, ht', he⟩ := unit_parameter hx
  rw [he]
  unfold quadHull
  convert bernstein_sound (controls I a b c) ht ht' 2 0 using 1
  simp [controls, bernstein, polyEval]
  ring

/-- Multiply the degree-n Bernstein expansion by the affine argument and
add a constant. Nat subtraction at i=0 is harmless because its weight is zero. -/
def raiseControls (I : QInterval) (a : ℚ) (n : ℕ) (c : ℕ → ℚ) (i : ℕ) :=
  a + (((n:ℚ)+1-i)*I.lo*c i + i*I.hi*c (i-1)) / ((n:ℚ)+1)

private theorem shift (c : ℕ → ℚ) (t : ℝ) (n i : ℕ) :
    bernstein (fun j => c (j-1)) t n (i+1) = bernstein c t n i := by
  induction n generalizing i with
  | zero => simp [bernstein]
  | succ n ih => rw [bernstein, ih i, ih (i+1), bernstein]

-- After k+1 blends only the two outside weights have not yet combined
-- into (1-t) lo + t hi. Both disappear at i=0, k=n.
private theorem partial_blend (I : QInterval) (a : ℚ) (c : ℕ → ℚ) (t : ℝ) (n k i : ℕ) :
    bernstein (raiseControls I a n c) t (k+1) i = a +
      ((((n:ℝ)+1-i-(k+1))*I.lo*bernstein c t (k+1) i +
        i*I.hi*bernstein (fun j => c (j-1)) t (k+1) i +
        (k+1)*((1-t)*I.lo + t*I.hi)*bernstein c t k i) / ((n:ℝ)+1)) := by
  induction k generalizing i with
  | zero =>
    simp [bernstein, raiseControls]
    ring
  | succ k ih =>
    rw [bernstein, ih i, ih (i+1), shift]
    simp only [bernstein, Nat.cast_succ, shift]
    ring

theorem raiseControls_eval (I : QInterval) (a : ℚ) (c : ℕ → ℚ) (t : ℝ) (n : ℕ) :
    bernstein (raiseControls I a n c) t (n+1) 0 =
      a + ((1-t)*I.lo + t*I.hi)*bernstein c t n 0 := by
  rw [partial_blend]
  simp only [Nat.cast_zero, sub_zero, sub_self, zero_mul, zero_add]
  field_simp

def powerControls (I : QInterval) : List ℚ → ℕ → ℚ
  | [] => fun _ => 0
  | a::p => raiseControls I a p.length (powerControls I p)

theorem powerControls_eval (I : QInterval) (t : ℝ) (p : List ℚ) :
    bernstein (powerControls I p) t p.length 0 =
      polyEval p ((1-t)*I.lo + t*I.hi) := by
  induction p with
  | nil => simp [bernstein, powerControls, polyEval]
  | cons a p ih => rw [powerControls, List.length_cons, raiseControls_eval, ih, polyEval]

def bernsteinBox (I : QInterval) (p : List ℚ) := controlHull (powerControls I p) p.length 0

theorem bernsteinBox_sound {I : QInterval} {x : ℝ} (hx : I.Mem x) (p : List ℚ) :
    (bernsteinBox I p).Mem (polyEval p x) := by
  obtain ⟨t, ht, ht', he⟩ := unit_parameter hx
  rw [he, ← powerControls_eval]
  exact bernstein_sound _ ht ht' _ _

inductive Method where
  | horner
  | bernstein

def enclosure (m : Method) (I : QInterval) (p : List ℚ) : QInterval :=
  match m, p with
  | .bernstein, [a,b,c] => quadHull I a b c
  | .bernstein, _ => bernsteinBox I p
  | .horner, _ => horner I p

theorem enclosure_sound (m : Method) {I : QInterval} {x : ℝ} (hx : I.Mem x) (p : List ℚ) :
    (enclosure m I p).Mem (polyEval p x) := by
  unfold enclosure
  split
  · exact quadHull_sound hx _ _ _
  · exact bernsteinBox_sound hx _
  · exact horner_sound hx _

inductive CertTree where
  | leaf (method : Method) (margin : ℚ)
  | split (left right : CertTree)

def checkPosTree (p : List ℚ) (I : QInterval) : CertTree → Bool
  | .leaf m q => decide (0 < q ∧ q ≤ (enclosure m I p).lo)
  | .split l r => checkPosTree p I.left l && checkPosTree p I.right r

theorem checkPosTree_sound {p : List ℚ} {I : QInterval} {tree : CertTree}
    (ok : checkPosTree p I tree = true) : ∀ x : ℝ, I.Mem x → 0 < polyEval p x := by
  induction tree generalizing I with
  | leaf m q =>
    simp only [checkPosTree, decide_eq_true_eq] at ok
    intro x hx
    have h : (0 : ℝ) < (enclosure m I p).lo := by exact_mod_cast ok.1.trans_le ok.2
    exact h.trans_le (enclosure_sound m hx p).1
  | split l r il ir =>
    simp only [checkPosTree, Bool.and_eq_true] at ok
    intro x hx
    exact (bisect_sound hx).elim (il ok.1 x) (ir ok.2 x)

end GRLean
