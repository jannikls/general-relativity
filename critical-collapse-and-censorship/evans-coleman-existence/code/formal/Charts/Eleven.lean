module
public import Reduction.Profile

/-! The six-contour target as a separate implication. It needs no
stronger current and no additional finite tests at other degrees. -/
@[expose] public section
namespace Charts

open ModeBounds Reduction

def eleven : List Band :=
  [⟨40485, 58485, 20126⟩, ⟨58485, 76485, 20126⟩, ⟨76485, 94485, 20126⟩,
   ⟨94485, 112485, 20126⟩, ⟨112485, 115455, 9480⟩, ⟨115455, 126381, 14157⟩]

theorem eleven_check :
    eleven.length = 6 ∧ linked 126381 40485 eleven = true ∧
    eleven.all (fun b ↦ b.valid && decide (b.r ≤ 20126 ∧ 2*b.r+40000 < b.lo+b.hi)) = true ∧
    ratioMeets 11 11 1 126381 = true ∧ ratioMeets 11 11 1 126380 = false := by
  decide

theorem eleven_disk {b : Band} (hb : b ∈ eleven) {s : ℂ}
    (hs : HalfPlane s) (hr : s.re ≤ 8.9)
    (hlo : (b.lo:ℝ) ≤ 1000*s.im) (hhi : 1000*s.im ≤ b.hi) :
    (s.re-4.5)^2 + (s.im-b.y)^2 < (b.R/2)^2 ∧ b.R ≤ 20.126 ∧ b.R + 20 < b.y := by
  have hv := List.all_eq_true.mp eleven_check.2.2.1 b hb
  simp only [Bool.and_eq_true, decide_eq_true_eq] at hv
  refine ⟨sampling_disk hv.1 (by unfold HalfPlane at hs; linarith) hr hlo hhi, ?_, ?_⟩
  · have h : (b.r:ℝ) ≤ 20126 := by exact_mod_cast hv.2.1
    unfold Band.R
    linarith
  have h : 2*(b.r:ℝ)+40000 < (b.lo:ℝ)+b.hi := by exact_mod_cast hv.2.2
  unfold Band.R Band.y
  linarith

theorem short_gap {R d : ℝ} (hR : R ≤ 20.126) (hd : 0 ≤ d) (hu : d ≤ 1.481)
    {μ z : ℂ} (hre : μ.re ≤ 0) (hp : ‖z-μ‖ ≤ d*R) {j : ℕ} (hj : 313 ≤ j) :
    283 < ‖(j:ℂ)-z‖ := by
  have hn : (313:ℝ) ≤ j := by exact_mod_cast hj
  have hb := (le_abs_self _).trans (Complex.abs_re_le_norm ((j:ℂ)-μ))
  rw [Complex.sub_re, Complex.natCast_re] at hb
  linarith [norm_sub_le_norm_sub_add_norm_sub (j:ℂ) z μ, mul_le_mul_of_nonneg_left hR hd]

theorem degree_eleven {P A : ℕ → ℂ → Prop} {r : ℂ} (D : Prior P r)
    (axial : AxialReduction A) (first : First P 11)
    (tiles : ∀ b ∈ eleven, TileCovered P 11 b) (angular : RationalCurrent P 11 11 1) :
    ∀ s, HalfPlane s → ¬ P 11 s ∧ ¬ A 11 s :=
  rational_degree D axial angular eleven_check.2.2.2.1
    (D.extend (D.through40485 (by decide) (by decide) first) eleven_check.2.1 tiles)

end Charts
