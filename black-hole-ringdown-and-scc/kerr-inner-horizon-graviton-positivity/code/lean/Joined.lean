import Half
import Finite
open Set
namespace FiniteSpin
set_option maxHeartbeats 5000000
set_option maxRecDepth 8192

def cells : List Row := [
  ⟨8420000, 8560000, 784545, 302451, 107460, 50522, 1721, 322391⟩,
  ⟨8280000, 8420000, 761324, 276080, 66014, 41895, 1668, 375667⟩,
  ⟨8140000, 8280000, 738279, 251275, 40449, 34144, 1615, 410796⟩,
  ⟨8000000, 8140000, 715388, 261037, 24496, 29013, 1563, 399279⟩,
  ⟨7866025, 8000000, 541304, 211350, 22597, 25133, 1522, 280702⟩,
  ⟨7732050, 7866025, 525933, 194290, 12508, 21418, 1474, 296243⟩,
  ⟨7598075, 7732050, 510556, 179095, 7325, 18394, 1427, 304315⟩,
  ⟨7464100, 7598075, 495844, 192522, 3989, 15722, 1380, 282231⟩]

theorem arithmetic : tiles 280702 7464100 8560000 cells = true := by decide
theorem count : cells.length = 8 ∧ HalfSpin.entire.length = 270 := by decide
theorem leftEndpoint : spin 8560000 = 2675/6037 := by norm_num [spin]
theorem rightEndpoint : (1/2:ℝ) < spin 7464100 := by norm_num [spin]
theorem overlap : (1/2:ℝ) - 18700/37469 = 69/74938 := by norm_num

theorem newCover (C : ℝ → ℝ → ℝ) (e : Inputs C cells) (a : ℝ)
    (ha : a ∈ Icc (2675/6037:ℝ) (1/2)) (θ : ℝ) (ht : θ ∈ Icc 0 (Real.pi/2)) :
    0 < (280702:ℝ)/1000000 ∧ (280702:ℝ)/1000000 ≤ C a θ := by
  refine ⟨by norm_num, uniform arithmetic (by decide) C e a ?_ ha.2 θ ht⟩
  exact ⟨by rw [leftEndpoint]; exact ha.1, ha.2.trans rightEndpoint.le⟩

theorem joinedDomains :
    Icc (2675/6037:ℝ) (1/2) ∪ Icc (18700/37469:ℝ) (1300/1301) =
    Icc (2675/6037:ℝ) (1300/1301) := by
  ext a
  simp only [mem_union,mem_Icc]
  constructor
  · rintro (⟨h,k⟩ | ⟨h,k⟩) <;> constructor <;> linarith
  · rintro ⟨h,k⟩
    rcases le_total a (1/2) with h' | h'
    · exact Or.inl ⟨h,h'⟩
    · exact Or.inr ⟨by linarith,k⟩

theorem unified (C : ℝ → ℝ → ℝ) (e : Inputs C cells)
    (prior : Merger.Inputs C HalfSpin.entire)
    (a : ℝ) (ha : a ∈ Icc (2675/6037:ℝ) (1300/1301))
    (θ : ℝ) (ht : θ ∈ Icc 0 (Real.pi/2)) :
    0 < (10739:ℝ)/1000000 ∧ (10739:ℝ)/1000000 ≤ C a θ := by
  rw [← FiniteSpin.joinedDomains] at ha
  refine ⟨by norm_num, ?_⟩
  rcases ha with h | h
  · exact (show (10739:ℝ)/1000000 ≤ 280702/1000000 by norm_num).trans
      (newCover C e a h θ ht).2
  · exact (show (10739:ℝ)/1000000 ≤ 0.010739 by norm_num).trans
      (HalfSpin.oneChain C prior a h θ ht)

#print axioms arithmetic
#print axioms count
#print axioms leftEndpoint
#print axioms rightEndpoint
#print axioms overlap
#print axioms newCover
#print axioms FiniteSpin.joinedDomains
#print axioms FiniteSpin.unified
end FiniteSpin
