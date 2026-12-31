import Mathlib

/- Algebraic parts of the cap frame and cell arguments.
   Analytic entropy, the spectral integrals and interval calculations are external. -/
namespace SoftMemory
open Finset

def weight (l : ℝ) := (l - 1) * l * (l + 1) * (l + 2)
def den (l t : ℝ) := (l^2 + t) * ((l + 1)^2 + t)

theorem frameDefect {l t : ℝ} (hl : 2 ≤ l) (ht : 0 ≤ t) :
    0 ≤ 1 - weight l / den l t ∧
    1 - weight l / den l t ≤ (2 + 2*t)/l^2 := by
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

theorem affineCost {β z v D m : ℝ} (hb : 0 ≤ β) (hz : 0 ≤ z)
    (hv : 0 < v) (hd : v ≤ D) (hm : 0 ≤ m) :
    v^2 * (β * (m / v) + z) ≤ D^2 * (β * (m / D) + z) := by
  have hD : 0 < D := by linarith
  have aux (x : ℝ) (hx : 0 < x) :
      x^2 * (β * (m / x) + z) = β * m * x + z * x^2 := by field_simp
  rw [aux _ hv, aux _ hD]
  gcongr

theorem dualBound {ι : Type} (s : Finset ι) (p m c : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1)
    {b price P : ℝ} (hl : 0 ≤ price) (hb : ∑ i ∈ s, p i * m i ≤ b)
    (h : ∀ i ∈ s, c i ≤ P + price * m i) :
    ∑ i ∈ s, p i * c i ≤ P + price * b := by
  calc
    _ ≤ ∑ i ∈ s, (p i * P + price * (p i * m i)) := by
      refine sum_le_sum ?_
      intro i hi
      have hh := mul_le_mul_of_nonneg_left (h i hi) (hp i hi)
      linarith
    _ = P + price * (∑ i ∈ s, p i * m i) := by
      rw [sum_add_distrib, ← sum_mul, hn, one_mul, ← mul_sum]
    _ ≤ _ := by gcongr

theorem contact {ι : Type} (s : Finset ι) (p gap : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hg : ∀ i ∈ s, 0 ≤ gap i)
    (avg : ∑ i ∈ s, p i * gap i = 0)
    {j : ι} (hj : j ∈ s) (hpos : 0 < p j) : gap j = 0 := by
  have h := single_le_sum (f := fun i => p i * gap i)
    (fun i hi => mul_nonneg (hp i hi) (hg i hi)) hj
  rw [avg] at h
  nlinarith [hg j hj]

theorem packing {ι : Type} (s : Finset ι) (d H m gain cost : ι → ℝ)
    {p M : ℝ}
    (hc : ∀ i ∈ s, d i * m i = cost i)
    (hg : ∀ i ∈ s, d i * H i ≤ gain i)
    (hs : ∑ i ∈ s, gain i ≤ M)
    (hcost : ∑ i ∈ s, cost i ≤ p) :
    ∑ i ∈ s, d i * H i ≤ M ∧ ∑ i ∈ s, d i * m i ≤ p := by
  constructor
  · exact (sum_le_sum hg).trans hs
  · rw [sum_congr rfl hc]; exact hcost

theorem pivot {x y d a : ℝ} (hd : 0 < d) (ha : 0 < a)
    (h : 1 ≤ x * y) (hy : y ≤ 1 / (d * a)^2) (hx : 0 ≤ x) :
    (d * a)^2 ≤ x := by
  have hh := h.trans (mul_le_mul_of_nonneg_left hy hx)
  rw [← mul_div_assoc, mul_one, le_div_iff₀ (by positivity), one_mul] at hh
  exact hh

theorem layeredPacking {S M C : ℝ} (hm : 0 < M) (hc : 0 ≤ C)
    (h : 16*S^3 ≤ C^3*M^2)
    (hs : (20815318295 : ℝ)/10000000000 < S)
    (hu : M < (77561362264 : ℝ)/10000000000) :
    (133862654 : ℝ)/100000000 < C := by
  by_contra! hle
  have u : C^3*M^2 ≤ ((133862654 : ℝ)/100000000)^3 *
      ((77561362264 : ℝ)/10000000000)^2 := by gcongr
  have lo : ((20815318295 : ℝ)/10000000000)^3 ≤ S^3 := by gcongr
  linarith

theorem decimalDual {A B C : ℝ} (hb : 0 < B)
    (h₁ : A < (137763314792 : ℝ)/100000000000)
    (h₂ : B < (44898100711 : ℝ)/10000000000)
    (h : C ≤ A*B) :
    C < (618531119 : ℝ)/100000000 := by
  have hm : A*B ≤ (137763314792 : ℝ)/100000000000 *
      ((44898100711 : ℝ)/10000000000) := by gcongr
  linarith

theorem purification {S L C : ℝ} (hs : 0 < S) (hl : 0 ≤ L)
    (hc : 0 ≤ C) (h : S^3 ≤ C^3 * (S*L))
    (hu : C ≤ (618531119 : ℝ)/100000000) :
    (42258622 : ℝ)/10000000000 * S^2 ≤ L := by
  have h1 : C^3 * (S*L) ≤ ((618531119 : ℝ)/100000000)^3 * (S*L) := by gcongr
  have h2 : S^2 ≤ ((618531119 : ℝ)/100000000)^3 * L := by
    apply le_of_mul_le_mul_left _ hs
    linarith
  linarith

theorem photonCount {n S x : ℝ} (hn : 0 < n) (h : S ≤ 3*n*x/2) :
    2*S/(3*n) ≤ x := by rw [div_le_iff₀ (by positivity)]; linarith

theorem numbers :
    (618531119 : ℚ)/133862654 < 462064/100000 ∧
    ((1103295168 : ℚ)/61853111.9)^3 > 5675 ∧
    (1 : ℚ)/((618531119 : ℚ)/100000000)^3 > 42258622/10000000000 := by
  norm_num

theorem paritySubgrid (x y : ℤ) :
    (∃ i j : ℤ, x = i-j ∧ y = i+j) ↔ (x+y)%2 = 0 := by
  constructor
  · rintro ⟨i,j,h₁,h₂⟩
    omega
  · intro h
    exact ⟨(x+y)/2,(y-x)/2,by omega,by omega⟩

theorem subgridDistance (i j : ℝ) :
    (i-j)^2 + (i+j)^2 = 2*(i^2+j^2) := by ring

theorem finiteBracket {c r : ℝ} (hc : 1 < c) (hr : r ≤ c)
    (hu : c ≤ 106/100 * r + 1/10) :
    r ≤ c ∧ c < 3/2 * r := by constructor <;> linarith

theorem mellinSquare (n : ℕ) {t : ℝ} (ht : 0 < t) :
    4 / (1 + t) *
      ∏ j ∈ Finset.range n, (((j : ℝ)^2+t)/(((j : ℝ)+2)^2+t)) =
    4*t/(((n : ℝ)^2+t)*(((n : ℝ)+1)^2+t)) := by
  induction n with
  | zero =>
    simp only [Finset.range_zero, Finset.prod_empty, Nat.cast_zero]
    field_simp
    ring
  | succ n ih =>
    rw [Finset.prod_range_succ, ← mul_assoc, ih, Nat.cast_succ]
    rw [show (n : ℝ)+1+1 = (n : ℝ)+2 by ring]
    field_simp

theorem scalarGibbs {ι : Type} (s : Finset ι) (p E : ι → ℝ)
    {β Z : ℝ} (hp : ∀ i ∈ s, 0 < p i)
    (hn : ∑ i ∈ s, p i = 1) (hz : 0 < Z)
    (hZ : ∑ i ∈ s, Real.exp (-β * E i) ≤ Z) :
    ∑ i ∈ s, -(p i * Real.log (p i)) ≤
      β * (∑ i ∈ s, p i * E i) + Real.log Z := by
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

theorem testSeparation {V : Type} [NormedAddCommGroup V] [NormedSpace ℝ V]
    (f : V →L[ℝ] ℝ) (v w : V) {d : ℝ}
    (hd : 0 < d) (hv : f v = 1) (hw : f w = 0)
    (hf : ‖f‖ ≤ 1 / d) : d ≤ ‖v-w‖ := by
  have h := (f.le_opNorm (v-w)).trans (mul_le_mul_of_nonneg_right hf (norm_nonneg _))
  rw [map_sub, hv, hw, sub_zero, norm_one, div_mul_eq_mul_div, one_mul,
    le_div_iff₀ hd, one_mul] at h
  exact h

theorem finiteWindow {S F X R : ℝ} (hs : 0 < S)
    (hu : F ≤ (6185311182 : ℝ)/1000000000 * X + R)
    (hr : R ≤ S/1000000000) (hd : S ≤ F) :
    S ≤ (618531119 : ℝ)/100000000 * X := by
  linarith

#print axioms mellinSquare
#print axioms scalarGibbs
#print axioms testSeparation
#print axioms finiteWindow
#print axioms paritySubgrid
#print axioms subgridDistance
#print axioms finiteBracket
#print axioms frameDefect
#print axioms affineCost
#print axioms dualBound
#print axioms contact
#print axioms packing
#print axioms pivot
#print axioms layeredPacking
#print axioms decimalDual
#print axioms purification
#print axioms photonCount
#print axioms numbers
end SoftMemory
