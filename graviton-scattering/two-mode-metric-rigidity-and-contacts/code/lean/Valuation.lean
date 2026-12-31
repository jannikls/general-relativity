import Mathlib.Algebra.Polynomial.Monic
import Mathlib.RingTheory.Coprime.Lemmas
import Mathlib.Tactic.Ring

open Polynomial
namespace SpinorDegree
variable {K : Type*} [Field K]

-- Restrict lambda_j to a generic affine line over the spectator field.
-- Normalize each distinct bracket factor to be monic.
theorem remove_dotted (f p q : K[X]) (r : ℕ) (nf : f ≠ 0)
    (mp : p.Monic) (mq : q.Monic) (dp : p.natDegree = 1) (dq : q.natDegree = 1)
    (cop : IsCoprime p q) (deg : f.natDegree ≤ r+4)
    (u : p^(r+2) ∣ f) (v : q^(r+2) ∣ f) : r = 0 := by
  have div := cop.pow.mul_dvd u v
  have key := ((mp.pow (r+2)).mul (mq.pow (r+2))).natDegree_le_of_dvd nf div
  rw [(mp.pow (r+2)).natDegree_mul (mq.pow (r+2)), mp.natDegree_pow,
    mq.natDegree_pow, dp, dq, mul_one] at key
  omega

theorem three_partners (f p q s : K[X])
    (mp : p.Monic) (mq : q.Monic) (ms : s.Monic)
    (dp : p.natDegree=1) (dq : q.natDegree=1) (ds : s.natDegree=1)
    (pq : IsCoprime p q) (ps : IsCoprime p s) (qs : IsCoprime q s)
    (deg : f.natDegree ≤ 4) (u : p^2 ∣ f) (v : q^2 ∣ f) (w : s^2 ∣ f) : f = 0 := by
  by_contra nf
  have div := (ps.pow.mul_left qs.pow).mul_dvd (pq.pow.mul_dvd u v) w
  have a := (mp.pow 2).mul (mq.pow 2)
  have key := (a.mul (ms.pow 2)).natDegree_le_of_dvd nf div
  rw [a.natDegree_mul (ms.pow 2), (mp.pow 2).natDegree_mul (mq.pow 2),
    mp.natDegree_pow, mq.natDegree_pow, ms.natDegree_pow, dp, dq, ds] at key
  omega

-- Third finite difference kernel used by the rational witness program.
theorem diff3 (a b c t : K) :
    let f := fun z => a*z^2+b*z+c
    f t - 3*f (t+1) + 3*f (t+2) - f (t+3) = 0 := by
  dsimp
  ring

end SpinorDegree
#print axioms SpinorDegree.remove_dotted
#print axioms SpinorDegree.three_partners
#print axioms SpinorDegree.diff3
