import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.Prod
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

namespace Wall
set_option maxHeartbeats 600000
-- For a projector e and a covariant derivative d of e.
theorem projected {R : Type} [Ring R] (e d : R) (he : e*e=e) (hd : d*e+e*d=d) :
    d+(e*d-d*e)*e-e*(e*d-d*e)=0 := by
  have t := congrArg (fun x => e*x) hd
  change e*(d*e+e*d)=e*d at t
  rw [mul_add, ← mul_assoc e e, he, add_eq_right] at t
  have q : e*d*e = 0 := by rw [mul_assoc, t]
  calc
    _ = d-(d*(e*e)+e*e*d)+2*(e*d*e) := by noncomm_ring
    _ = 0 := by rw [he, hd, q]; simp

-- Eigenvalue differences of a unitary in its diagonal basis.
theorem eig (a b c d : ℝ) :
    (a-c)^2+(b-d)^2 ≤ 2*((a-1)^2+b^2+(c-1)^2+d^2) := by
  nlinarith [sq_nonneg (a+c-2), sq_nonneg (b+d)]
theorem diagBound {ι : Type} [Fintype ι] (z : ι → ℝ) (gap weight : ι → ι → ℝ)
    (hz : ∀ i, 0 ≤ z i) (hw : ∀ i j, 0 ≤ weight i j)
    (hgap : ∀ i j, gap i j ≤ 2*(z i+z j)) (hd : ∀ i, gap i i = 0) :
    (∑ i, ∑ j, gap i j * weight i j) ≤ 2*(∑ i, z i)*(∑ i, ∑ j, weight i j) := by
  classical
  rw [Finset.mul_sum _ _ _]
  apply Finset.sum_le_sum
  intro i _
  rw [Finset.mul_sum _ _ _]
  apply Finset.sum_le_sum
  intro j _
  apply mul_le_mul_of_nonneg_right _ (hw i j)
  by_cases h : i = j
  · subst j; rw [hd]; exact mul_nonneg (by norm_num) (Finset.sum_nonneg fun i _ => hz i)
  have q := Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ ({i,j} : Finset ι))
    (f := z) (fun k _ _ => hz k)
  rw [Finset.sum_pair h] at q
  linarith [hgap i j]

-- Quaternion real part product and the two-pair estimate.
theorem lagrange (x y z u v w : ℝ) :
    (x*u+y*v+z*w)^2 ≤ (x^2+y^2+z^2)*(u^2+v^2+w^2) := by
  nlinarith [sq_nonneg (x*v-y*u), sq_nonneg (y*w-z*v), sq_nonneg (x*w-z*u)]

theorem joinPairs (a b d x y : ℝ) (ha : 1-a ≤ x) (hb : 1-b ≤ y)
    (hd : d^2 ≤ (1-a^2)*(1-b^2)) (ha' : a^2 ≤ 1) (hb' : b^2 ≤ 1) :
    2 ≤ 1+(a*b-d)+2*(x+y) := by
  have h : 2*d ≤ (1-a^2)+(1-b^2) := by
    nlinarith [sq_nonneg ((1-a^2)-(1-b^2))]
  nlinarith [sq_nonneg (2-a-b)]

theorem roundedLink (b c d : ℝ) :
    2*(b^2+c^2+d^2) ≤ 2*(c^2+d^2)+2*(b^2+d^2) := by nlinarith [sq_nonneg d]

theorem triangleCross (u v w : ℝ) (hw : 0 < w) :
    (u+v)^2 ≤ (1+w)*u^2+(1+1/w)*v^2 := by
  rw [add_mul, add_mul, one_mul, one_mul, div_mul_eq_mul_div, one_mul]
  have e : 2*u*v-w*u^2 ≤ v^2/w := by
    rw [le_div_iff₀ hw]; nlinarith [sq_nonneg (w*u-v)]
  nlinarith

theorem su3Gain (a b c : ℝ) (ha : 0 < a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hab : b ≤ a) :
    a^2+b^2+c^2-a*b-b*c-c*a ≤ (a+b+c-3*b/4)^2 := by
  nlinarith [mul_le_mul_of_nonneg_right hab hb]

end Wall
#print axioms Wall.projected
#print axioms Wall.eig
#print axioms Wall.diagBound
#print axioms Wall.lagrange
#print axioms Wall.joinPairs
#print axioms Wall.roundedLink
#print axioms Wall.triangleCross
#print axioms Wall.su3Gain
