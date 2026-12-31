import SoftMemory
open SoftMemory Finset
namespace Mut_frameDefect
theorem frameDefect {l t : ℝ} (hl : 2 ≤ l) (ht : 0 ≤ t) :
    0 ≤ 1 - weight l / den l t ∧
    1 - weight l / den l t ≤ (1 + 2*t)/l^2 := by
  have hp : 0 < l := by linarith
  have hd : 0 < den l t := by unfold den; positivity
  have he : den l t - weight l =
      2*l*(l+1) + (l^2+(l+1)^2)*t + t^2 := by unfold den weight; ring
  have hi' : 1 - weight l / den l t = (den l t - weight l) / den l t := by field_simp
  rw [hi']
  constructor
  · rw [he]; positivity
  · apply (div_le_div_iff₀ hd (by positivity : 0 < l^2)).mpr
    apply sub_nonneg.mp
    have hi : (2 + 2*t) * den l t - (den l t - weight l) * l^2 =
        2*l^3*t + 2*l^3 + 3*l^2*t^2 + 5*l^2*t + 2*l^2 + 4*l*t^2 +
        4*l*t + 2*t^3 + 4*t^2 + 2*t := by unfold den weight; ring
    rw [hi]; positivity
end Mut_frameDefect

namespace Mut_subgridDistance
theorem subgridDistance (i j : ℝ) :
    (i-j)^2 + (i+j)^2 = 3*(i^2+j^2) := by ring
end Mut_subgridDistance

namespace Mut_decimalDual
theorem decimalDual {A B C : ℝ} (hb : 0 < B)
    (h₁ : A < (137763314792 : ℝ)/100000000000)
    (h₂ : B < (44898100711 : ℝ)/10000000000)
    (h : C ≤ A*B) :
    C < (618531117 : ℝ)/100000000 := by
  have hm : A*B ≤ (137763314792 : ℝ)/100000000000 *
      ((44898100711 : ℝ)/10000000000) := by gcongr
  linarith
end Mut_decimalDual

namespace Mut_purification
theorem purification {S L C : ℝ} (hs : 0 < S) (hl : 0 ≤ L)
    (hc : 0 ≤ C) (h : S^3 ≤ C^3 * (S*L))
    (hu : C ≤ (618531119 : ℝ)/100000000) :
    (42258623 : ℝ)/10000000000 * S^2 ≤ L := by
  have h1 : C^3 * (S*L) ≤ ((618531119 : ℝ)/100000000)^3 * (S*L) := by gcongr
  have h2 : S^2 ≤ ((618531119 : ℝ)/100000000)^3 * L := by
    apply le_of_mul_le_mul_left _ hs
    linarith
  linarith
end Mut_purification

namespace Mut_contact
theorem contact {ι : Type} (s : Finset ι) (p gap : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hg : ∀ i ∈ s, 0 ≤ gap i)
    (avg : ∑ i ∈ s, p i * gap i = 0)
    {j : ι} (hj : j ∈ s) (hpos : 0 ≤ p j) : gap j = 0 := by
  have h := single_le_sum (f := fun i => p i * gap i)
    (fun i hi => mul_nonneg (hp i hi) (hg i hi)) hj
  rw [avg] at h
  nlinarith [hg j hj]
end Mut_contact

namespace Mut_scalarGibbs
theorem scalarGibbs {ι : Type} (s : Finset ι) (p E : ι → ℝ)
    {β Z : ℝ} (hp : ∀ i ∈ s, 0 < p i)
    (hn : ∑ i ∈ s, p i = 1) (hz : 0 < Z)
    (hZ : ∑ i ∈ s, Real.exp (-β * E i) ≤ Z) :
    ∑ i ∈ s, -(p i * Real.log (p i)) ≤
      β * (∑ i ∈ s, p i * E i) + Real.log Z - 1 := by
  have point (i : ι) (hi : i ∈ s) :
      -(p i * Real.log (p i)) ≤ β * (p i * E i) + p i * Real.log Z +
        (Real.exp (-β * E i)/Z - p i) := by
    have pos := hp i hi
    have expPos := Real.exp_pos (-β * E i)
    have h := Real.log_le_sub_one_of_pos
      (show 0 < Real.exp (-β * E i) / Z / p i by positivity)
    rw [Real.log_div (by positivity) pos.ne', Real.log_div expPos.ne' hz.ne',
        Real.log_exp] at h
    have g := mul_le_mul_of_nonneg_right h pos.le
    simp only [sub_mul, div_mul_cancel₀ _ pos.ne'] at g
    linarith
  have h := sum_le_sum point
  rw [sum_add_distrib, sum_add_distrib, ← mul_sum, ← sum_mul, hn, one_mul,
      sum_sub_distrib, ← sum_div, hn] at h
  have aux : (∑ i ∈ s, Real.exp (-β * E i))/Z ≤ 1 :=
    (div_le_iff₀ hz).mpr (by rw [one_mul]; exact hZ)
  linarith
end Mut_scalarGibbs

namespace Mut_testSeparation
theorem testSeparation {V : Type} [NormedAddCommGroup V] [NormedSpace ℝ V]
    (f : V →L[ℝ] ℝ) (v w : V) {d : ℝ}
    (hd : 0 < d) (hv : f v = 1) (hw : f w = 0)
    (hf : ‖f‖ ≤ 1 / d) : 2*d ≤ ‖v-w‖ := by
  have h := (f.le_opNorm (v-w)).trans (mul_le_mul_of_nonneg_right hf (norm_nonneg _))
  rw [map_sub, hv, hw, sub_zero, norm_one, div_mul_eq_mul_div, one_mul,
    le_div_iff₀ hd, one_mul] at h
  exact h
end Mut_testSeparation
