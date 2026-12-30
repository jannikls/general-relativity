module
public import Contours.Cardinal
public import Reduction.Tiles

/-! Transport to the physical determinant with a separate charge on each
subsegment. The inherited Count API only exposes a uniform approximation.
For that API we construct a second disk test on the true values. -/
@[expose] public section
namespace Contours

open Function Set Complex ModeBounds Reduction
open scoped unitInterval

structure LocalTest (F P : I → ℂ) (n : ℤ) where
  D : Disks P n
  ε : ℕ → ℝ
  cont : Continuous F
  closedLoop : F 1 = F 0
  err : ∀ i < D.N, ∀ t ∈ Icc (D.v i) (D.v (i+1)), ‖F t - P t‖ ≤ ε i
  margin : ∀ i < D.N, ∀ t ∈ Icc (D.v i) (D.v (i+1)),
    ‖P t - D.c i‖ + ε i < ‖D.c i‖

variable {F P : I → ℂ} {n : ℤ}

theorem LocalTest.transfer (T : LocalTest F P n) : Winds F n := by
  apply T.D.winding.close T.D.cont T.cont T.D.closedLoop T.closedLoop
  intro t
  obtain ⟨i,hi,ht⟩ := T.D.covers t
  have hm := norm_sub_le (P t) (P t - T.D.c i)
  rw [sub_sub_cancel] at hm
  linarith [T.margin i hi t ht, T.err i hi t ht]

theorem LocalTest.actual (T : LocalTest F P n) (i : ℕ) (hi : i < T.D.N)
    (t : I) (ht : t ∈ Icc (T.D.v i) (T.D.v (i+1))) : ‖F t - T.D.c i‖ < ‖T.D.c i‖ := by
  apply (norm_sub_le_norm_sub_add_norm_sub _ (P t) _).trans_lt
  linarith [T.margin i hi t ht, T.err i hi t ht]

theorem LocalTest.exact_angle (T : LocalTest F P n) : angle F T.D.v T.D.N = n := by
  obtain ⟨L,hc,he,hd⟩ := T.transfer
  unfold angle
  rw [div_eq_iff (by positivity : 2 * Real.pi ≠ 0)]
  calc
    _ = ∑ i ∈ Finset.range T.D.N, ((L (T.D.v (i+1))).im - (L (T.D.v i)).im) := by
      apply Finset.sum_congr rfl
      intro i hi
      have h := Finset.mem_range.mp hi
      exact (local_increment (T.D.order i h) T.cont hc he (T.actual i h)).symm
    _ = _ := by
      rw [Finset.sum_range_sub (fun i ↦ (L (T.D.v i)).im), T.D.start, T.D.finish, ← sub_im, hd]
      simp [turn]

def LocalTest.disks (T : LocalTest F P n) : Disks F n where
  N := T.D.N
  v := T.D.v
  c := T.D.c
  ε := 0
  start := T.D.start
  finish := T.D.finish
  order := T.D.order
  cont := T.cont
  closedLoop := T.closedLoop
  err := le_rfl
  margin := by simpa only [add_zero] using T.actual
  lo := by rw [T.exact_angle]; linarith
  hi := by rw [T.exact_angle]; linarith

theorem local_covered {B : ℕ → ℂ → Prop} {l : ℕ} {b : Band}
    (C : Contour) {f : ℂ → ℂ} (ha : AnalyticOnNhd ℂ f C.K)
    (T : LocalTest (f ∘ C.path) P 0)
    (h : ∀ s, HalfPlane s → s.re ≤ 8.9 → (b.lo:ℝ) ≤ 1000*s.im →
      1000*s.im ≤ b.hi → s ∈ C.K ∧ (B l s → f s = 0)) :
    TileCovered B l b := by
  apply TileCount.covered
  let W : Count := {
    region := C
    f := f
    analytic := ha
    P := f ∘ C.path
    known := ∅
    forced := by simp
    disks := T.disks
    approx := by simp [LocalTest.disks] }
  exact ⟨W,rfl,h⟩

end Contours
