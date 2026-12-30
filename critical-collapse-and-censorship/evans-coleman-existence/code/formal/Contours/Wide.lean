module
public import Charts.Envelope
public import Charts.Base

/-! Exact centered divisor, independent of the uniform 281 corollary.
Use the disk-specific value in both matrix bounds. -/
@[expose] public section
namespace Contours

open Reduction Charts

def priority : List (ℕ × Band) :=
  [(21,⟨78150,96724,20641⟩), (26,⟨58890,78150,21260⟩),
   (39,⟨41220,59220,20126⟩), (95,⟨41220,59220,20126⟩),
   (28,⟨98180,113983,18188⟩), (29,⟨98180,109135,14180⟩),
   (31,⟨78700,97618,20951⟩), (31,⟨97618,116536,20951⟩)]

theorem priority_check :
    priority.all (fun v ↦ v.2.valid && decide (v.2.r ≤ 21260)) = true ∧
    ratioMeets 21 9 2 96723 = false ∧ ratioMeets 21 9 2 96724 = true ∧
    ratioMeets 26 4 1 116670 = true ∧ ratioMeets 28 4 1 113983 = true ∧
    ratioMeets 29 37 10 109135 = true ∧ ratioMeets 31 37 10 116536 = true := by
  decide

theorem affine_variation {c s a : ℂ} {R : ℝ} (hs : ‖s-c‖ ≤ R) (b : ℂ) :
    ‖(b-a*s) - (b-a*c)‖ ≤ ‖a‖*R := by
  rw [show (b-a*s) - (b-a*c) = -(a*(s-c)) by ring, norm_neg, norm_mul]
  exact mul_le_mul_of_nonneg_left hs (norm_nonneg _)

theorem centered_divisor {n j : ℕ} (hj : n ≤ j)
    {μ z : ℂ} (hre : μ.re ≤ 0) {d R : ℝ} (hp : ‖z-μ‖ ≤ d*R) :
    ‖(n:ℂ)-μ‖ - d*R ≤ ‖(j:ℂ)-z‖ := by
  have hn : (n:ℝ) ≤ j := by exact_mod_cast hj
  have he : ‖(n:ℂ)-μ‖ ≤ ‖(j:ℂ)-μ‖ := by
    rw [← sq_le_sq₀ (norm_nonneg _) (norm_nonneg _), Complex.sq_norm, Complex.sq_norm,
      Complex.normSq_apply, Complex.normSq_apply]
    simp only [Complex.sub_re, Complex.natCast_re, Complex.sub_im, Complex.natCast_im]
    exact add_le_add_left (mul_self_le_mul_self (by linarith) (by linarith)) _
  linarith [norm_sub_le_norm_sub_add_norm_sub (j:ℂ) z μ]

noncomputable def gap (μ : ℂ) (d R : ℝ) : ℝ := ‖((313:ℕ):ℂ)-μ‖ - d*R

theorem wide_gap {R d : ℝ} (hR : R ≤ 21.6) (hd : 0 ≤ d) (hu : d ≤ 1.481)
    {μ z : ℂ} (hre : μ.re ≤ 0) (hp : ‖z-μ‖ ≤ d*R) {j : ℕ} (hj : 313 ≤ j) :
    281 < gap μ d R ∧ gap μ d R ≤ ‖(j:ℂ)-z‖ := by
  refine ⟨?_,centered_divisor hj hre hp⟩
  have hb := (le_abs_self _).trans (Complex.abs_re_le_norm (((313:ℕ):ℂ)-μ))
  rw [Complex.sub_re, Complex.natCast_re] at hb
  unfold gap
  norm_num at hb ⊢
  linarith [mul_le_mul_of_nonneg_left hR hd]

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

theorem wide_characteristic {T : Matrix ι ι ℂ} {U : Matrix ι ι ℝ} (h : Bounds T U)
    {t : ℂ} (ht : T*T = t • T) {j : ℕ} (hj : 313 ≤ j)
    {g : ℝ} (hg : 0 < g) (htg : g ≤ ‖(j:ℂ)-t‖) :
    ∃ B, ((j:ℂ) • (1 : Matrix ι ι ℂ) - T) * B = 1 ∧
      Bounds B ((313:ℝ)⁻¹ • (1 + g⁻¹ • U)) := by
  obtain ⟨ha,hb⟩ := base_cost hj
  obtain ⟨hc,hd⟩ := divisor_cost hg htg
  exact ⟨_, ModeBounds.shifted_inverse T t j ht ha hc,
    (Bounds.one.add (h.scale hd)).scale hb⟩

theorem wide_center {T : Matrix ι ι ℂ} {U : Matrix ι ι ℝ} (h : Bounds T U)
    {u : ℝ} (hu : 0 ≤ u) {t : ℂ}
    (ht : T * (T*T + (u:ℂ) • T) = t • (T*T + (u:ℂ) • T))
    {j : ℕ} (hj : 313 ≤ j) {g : ℝ} (hg : 0 < g) (htg : g ≤ ‖(j:ℂ)-t‖) :
    ∃ B, ((j:ℂ) • (1 : Matrix ι ι ℂ) - T) * B = 1 ∧
      Bounds B ((313:ℝ)⁻¹ • (1 + (313+u)⁻¹ • (U + g⁻¹ • (U*U+u • U)))) := by
  obtain ⟨ha,hb⟩ := base_cost hj
  obtain ⟨hc,hd⟩ := divisor_cost hg htg
  have hz : (313:ℝ)+u ≤ ‖(j:ℂ)+u‖ := by
    rw [← Complex.ofReal_natCast, ← Complex.ofReal_add, Complex.norm_real,
        Real.norm_of_nonneg (by positivity)]
    exact add_le_add_left (by exact_mod_cast hj) _
  obtain ⟨he,hf⟩ := divisor_cost (by positivity) hz
  have hq := (h.mul h).add (h.scale (show ‖(u:ℂ)‖ ≤ u by
    rw [Complex.norm_real,Real.norm_of_nonneg hu]))
  exact ⟨_, Reduction.center_inverse T _ t u j rfl ht ha he hc,
    (Bounds.one.add ((h.add (hq.scale hd)).scale hf)).scale hb⟩

end Contours
