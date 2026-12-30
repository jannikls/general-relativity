module
public import Coverage.Adaptive

/-! A whole-disk coefficient tail in a weighted cone. The discarded part
of the matrix is known only through its absolute row sums. -/
@[expose] public section
namespace Coverage
open Charts

variable {ι R : Type*} [Fintype ι] [Nonempty ι] [NormedRing R]
    [NormedAlgebra ℝ R] [CompleteSpace R]
    {H Z δ : ι → ι → ℝ} {w : ι → ℝ} {M U hi lo k res : ℝ}

omit [Nonempty ι] in
theorem cone_action (hH : ∀ i j, 0 ≤ H i j)
    (hd : ∀ i j, 0 ≤ δ i j) (hu : ∀ i, ∑ j, δ i j ≤ U)
    (hh : ∀ i, w i ≤ hi) (hp : 0 ≤ hi)
    (row : ∀ i, act H (fun j ↦ act Z w j + U*hi) i ≤ k * w i) (i : ι) :
    act H (act (fun t j ↦ Z t j + δ t j) w) i ≤ k * w i := by
  apply le_trans _ (row i)
  apply Finset.sum_le_sum
  intro t _
  apply mul_le_mul_of_nonneg_left _ (hH i t)
  simp only [act, add_mul, Finset.sum_add_distrib]
  apply add_le_add_right
  apply le_trans _ (mul_le_mul_of_nonneg_right (hu t) hp)
  rw [Finset.sum_mul]
  exact Finset.sum_le_sum (fun j _ ↦ mul_le_mul_of_nonneg_left (hh j) (hd t j))

theorem cone_transfer
    (D : ∀ i j, Entry R (H i j)) (A : ι → ι → Tail R) (b : ι → Tail R)
    (ha : ∀ i j, ‖A i j‖ ≤ Z i j + δ i j) (hb : ∀ i, ‖b i‖ ≤ res)
    (hd : ∀ i j, 0 ≤ δ i j) (hu : ∀ i, ∑ j, δ i j ≤ U)
    (hm : ∀ i, ∑ j, H i j ≤ M)
    (hp : 0 < lo) (hl : ∀ i, lo ≤ w i) (hh : ∀ i, w i ≤ hi)
    (hk : 0 ≤ k) (hc : k < 1)
    (row : ∀ i, act H (fun j ↦ act Z w j + U*hi) i ≤ k * w i) :
    ∃ e, recur D A b e = e ∧ (∀ i, ‖e i‖ ≤ hi*M*res / (lo*(1-k))) ∧
      ∀ u, recur D A b u = u → u = e := by
  obtain ⟨i₀⟩ := ‹Nonempty ι›
  have hw (i : ι) : 0 < w i := hp.trans_le (hl i)
  have hH (i j : ι) : 0 ≤ H i j := (norm_nonneg _).trans ((D i j).bound 0)
  have hr := (norm_nonneg _).trans (hb i₀)
  have hM := (Finset.sum_nonneg fun j _ ↦ hH i₀ j).trans (hm i₀)
  have hrow := cone_action hH hd hu hh ((hw i₀).le.trans (hh i₀)) row
  have he : weightedMax w (act H (fun _ ↦ res)) ≤ M*res / lo := by
    apply (weightedMax_le hw).mpr
    intro i
    unfold act
    rw [← Finset.sum_mul]
    apply (mul_le_mul_of_nonneg_right (hm i) hr).trans
    rw [← mul_div_assoc, le_div_iff₀ hp,mul_comm (M*res)]
    exact mul_le_mul_of_nonneg_right (hl i) (by positivity)
  obtain ⟨e,heq,hbound,hunique⟩ :=
    series_tail D A b ha hb hw hk hc hrow
  refine ⟨e,heq,fun i ↦ (hbound i).trans ?_,hunique⟩
  apply le_trans (b := hi * (M*res / lo) / (1-k)) _ (le_of_eq (by rw [← div_div]; ring))
  apply div_le_div_of_nonneg_right _ (sub_nonneg.mpr hc.le)
  exact (mul_le_mul_of_nonneg_left he (hw i).le).trans
    (mul_le_mul_of_nonneg_right (hh i) (by positivity))

end Coverage
