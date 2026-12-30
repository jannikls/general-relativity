module
public import Coverage.Composition
public import Charts.Controls

/-! The sign and scaling of both control factors, at the registered centre. -/
@[expose] public section
namespace Coverage

open ModeBounds Reduction
open Contours (Return Tape LocalTest fromLeaves)
open scoped unitInterval

theorem signs {P : ℕ → ℂ → Prop} {l : ℕ} (hl : l < 194)
    {v : Return} (hv : v ∈ book l) (t : Tape P l v) (off : t.S.c ∉ Set.range t.C.path) :
    let F := t.f ∘ t.C.path
    let G := fun u ↦ F u * ((t.C.path u - t.S.c) / t.S.ρ)
    Winds F 0 ∧ Winds (F ∘ unitInterval.symm) 0 ∧
    Winds G 1 ∧ Winds (G ∘ unitInterval.symm) (-1) := by
  have good := (entry_checked hl hv).1
  simp only [Return.ok,Bool.and_eq_true,Band.valid,decide_eq_true_eq] at good
  have hab : (v.band.lo:ℝ) < v.band.hi := by exact_mod_cast good.1.1
  have hp : 0 < v.band.r := by
    have hh := good.1.2.1
    by_contra! hz
    rw [Nat.eq_zero_of_le_zero hz] at hh
    nlinarith
  have hρ : t.S.ρ ≠ 0 := by
    apply norm_pos_iff.mp
    rw [t.radius,Band.R]
    positivity
  have center : t.S.c ∈ t.C.K := by
    have hre : t.S.c.re = 4.5 := by rw [t.center]; norm_num
    have him : t.S.c.im = ((v.band.lo:ℝ)+v.band.hi) / 2000 := by
      rw [t.center,Band.y]
      norm_num
    exact (t.physical _ (by norm_num [HalfPlane,hre]) (by norm_num [hre])
      (by linarith) (by linarith)).1
  have h : LocalTest (t.f ∘ t.C.path) t.Q 0 :=
    fromLeaves (n := 0) t.S v.pieces t.v t.c t.e t.start t.finish t.order
      t.qcont t.qloop t.fcont t.floop t.tests (by simpa using t.lower) (by simpa using t.upper)
  obtain ⟨plus,minus,cw⟩ := Charts.injected t.C h.transfer center off hρ
  exact ⟨h.transfer,cw,plus,minus⟩

end Coverage
