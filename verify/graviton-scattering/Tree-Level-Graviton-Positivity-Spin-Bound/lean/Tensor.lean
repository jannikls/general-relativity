import Bern
namespace Cert
abbrev M := List P
def scale : P → ℤ → P
| [], _ => []
| a::p, c => (a*c)::scale p (128*c)
def ray (p : P) := test 24 (sh (-1) (scale p 1)).reverse
def mp : M → M → M
| [], q => q
| p, [] => p
| a::p, b::q => plus a b :: mp p q
def ms : M → M
| [] => []
| a::p => let q := ms p; mp (a::q) q
def mh : M → M
| [] => []
| a::p => times (2^p.length) a :: mh p
def mx (p : M) := ms p.reverse
def child (p : M) (b : Bool) := if b then ms (mh p) else mh p
noncomputable section
theorem esc (x : ℝ) (p : P) (c : ℤ) :
    ev x (scale p c) = c * ev (128*x) p := by
  induction p generalizing c with
  | nil => simp [ev,scale]
  | cons a p ih => simp only [scale,ev,Int.cast_mul,Int.cast_ofNat,ih]; ring

theorem ray_sound (p : P) (h : ray p = true) (y : ℝ) (hy : 0 ≤ y) :
    0 ≤ ev y p := by
  let z := y/128+1
  have hz : 1 ≤ z := by unfold z; linarith
  have hz' : 0 < z := by linarith
  have hh := sound 24 _ h (inv_nonneg.mpr hz'.le) ((inv_le_one₀ hz').mpr hz)
  have he := back (sh (-1) (scale p 1)) hz' hh
  simpa [es,esc,z,show 128*(y/128) = y by ring] using he

def me (x y : ℝ) : M → ℝ
| [] => 0
| a::p => ev y a + x * me x y p

theorem emp (x y : ℝ) (p q : M) : me x y (mp p q) = me x y p + me x y q := by
  induction p generalizing q with
  | nil => simp [mp,me]
  | cons a p ih =>
    cases q with
    | nil => simp [mp,me]
    | cons b q => simp only [mp,me,ep,ih]; ring

theorem ems (x y : ℝ) (p : M) : me x y (ms p) = me (x+1) y p := by
  induction p with
  | nil => simp [ms,me]
  | cons a p ih => simp only [ms,emp,me,ih]; ring

theorem emh (x y : ℝ) (p : M) : me x y (mh p) = 2^p.length * me (x/2) y p / 2 := by
  induction p with
  | nil => simp [mh,me]
  | cons a p ih =>
    simp only [mh,me,et,ih,Int.cast_pow,Int.cast_ofNat,List.length_cons,pow_succ]
    ring

theorem ema (x y : ℝ) (p q : M) :
    me x y (p++q) = me x y p + x^p.length * me x y q := by
  induction p with
  | nil => simp [me]
  | cons a p ih => simp only [List.cons_append,me,ih,List.length_cons,pow_succ]; ring

theorem emr (x y : ℝ) (hx : x ≠ 0) (p : M) :
    x * me x y p.reverse = x^p.length * me x⁻¹ y p := by
  induction p with
  | nil => simp [me]
  | cons a p ih =>
    rw [List.reverse_cons, ema, mul_add, ih]
    simp only [me,mul_zero,add_zero,List.length_reverse,List.length_cons,pow_succ]
    field_simp
    ring

def OK (p : M) : Prop := ∀ x y, 0 < x → x ≤ 1 → 0 ≤ y → 0 ≤ me x y p

theorem leaf (p : M) (h : (mx p).all ray = true) : OK p := by
  intro x y hx hu hy
  have nn : ∀ q : M, q.all ray = true → 0 ≤ me (x⁻¹-1) y q := by
    intro q hq
    induction q with
    | nil => simp [me]
    | cons a q ih =>
      rw [List.all_cons,Bool.and_eq_true] at hq
      exact add_nonneg (ray_sound a hq.1 _ hy)
        (mul_nonneg (sub_nonneg.mpr ((one_le_inv₀ hx).mpr hu)) (ih hq.2))
  have vv := nn _ h
  simp only [mx,ems,sub_add_cancel] at vv
  have hh := emr x⁻¹ y (by positivity) p
  rw [inv_inv] at hh
  apply nonneg_of_mul_nonneg_right _ (pow_pos (inv_pos.mpr hx) p.length)
  rw [← hh]
  exact mul_nonneg (by positivity) vv

theorem split (p : M) (hl : OK (child p false)) (hr : OK (child p true)) : OK p := by
  intro x y hx hu hy
  have hh : 0 ≤ me (2*x) y (mh p) := by
    by_cases h : 2*x ≤ 1
    · exact hl _ _ (by positivity) h hy
    · have u := hr (2*x-1) y (by linarith) (by linarith) hy
      simpa [child,ems] using u
  rw [emh,show 2*x/2 = x by ring] at hh
  exact nonneg_of_mul_nonneg_right (by linarith only [hh] : 0 ≤ 2^p.length * me x y p)
    (by positivity)
end
end Cert
