import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

namespace Wall
set_option maxHeartbeats 500000

theorem tail (k C L β p : ℝ) (hC : C ≤ 14500000)
    (hL : 0 < L) (hb' : 0 < β)
    (hc : 0 < C) (hk : 100000000*L ≤ k^2)
    (hp : p ≤ Real.exp (-(k^2)*(3*β/(C*L)))) :
    p ≤ Real.exp (-20*β) := by
  apply hp.trans
  rw [Real.exp_le_exp, ← mul_div_assoc, div_le_iff₀ (by positivity)]
  nlinarith only [mul_le_mul_of_nonneg_right hk hb'.le,
    mul_le_mul_of_nonneg_right hC (mul_nonneg hb'.le hL.le), mul_pos hb' hL]

theorem floor (A β k N σ r p : ℝ) (hk : 0 < k)
    (hr : 0 < r) (hr' : r < 1) (hp : 0 ≤ p) (hpr : 12*p ≤ r)
    (hσ : -Real.log (1-r+6*p) ≤ σ * (8*k*N)^2)
    (hgain : Real.exp (-(A-0.001)*β) ≤ 8*k^2*r)
    (hsize : 1024*k^4 ≤ Real.exp (0.001*β)) :
    Real.exp (-A*β) ≤ N^2*σ := by
  have g := Real.log_le_sub_one_of_pos (show 0 < 1-r+6*p by linarith)
  have f : r ≤ 128*k^2*(N^2*σ) := by nlinarith
  have a : Real.exp (-(A-0.001)*β) ≤ 1024*k^4*(N^2*σ) := by
    nlinarith only [hgain, mul_le_mul_of_nonneg_left f (show 0 ≤ 8*k^2 by positivity)]
  have b : 0 ≤ N^2*σ := by
    by_contra! h
    linarith [mul_neg_of_pos_of_neg (show 0 < 128*k^2 by positivity) h]
  have c := a.trans (mul_le_mul_of_nonneg_right hsize b)
  rw [show -(A-0.001)*β = 0.001*β + -A*β by ring, Real.exp_add] at c
  exact le_of_mul_le_mul_left c (Real.exp_pos _)
-- Given the two analytic cell inequalities, close the entire exponential budget.
theorem growing (A β k N C a e σ r p : ℝ)
    (hN : 2 ≤ N) (hC : 625000 ≤ C) (hC' : C ≤ 14500000)
    (hb : C*N^4*(1+Real.log N) ≤ β) (hA : A ≤ 11)
    (he : 0 ≤ e) (hc : e+3 ≤ (4/5)*C*a)
    (hk : 0 < k) (hk0 : 100000000*(1+Real.log N) ≤ k^2)
    (hk1 : k^2 ≤ 10001^2*(1+Real.log N))
    (hr : 0 < r) (hr' : r < 1) (hp : 0 ≤ p)
    (hbad : p ≤ Real.exp (k^2*(e*N^4-(4/5)*β*(a/(1+Real.log N)))))
    (hσ : -Real.log (1-r+6*p) ≤ σ * (8*k*N)^2)
    (hgain : Real.exp (-(A-0.001)*β) ≤ 8*k^2*r) :
    Real.exp (-A*β) ≤ N^2*σ := by
  let L := 1+Real.log N
  have l : 1 ≤ L := by
    unfold L; linarith [Real.log_nonneg (show 1 ≤ N by linarith)]
  have l0 : 0 < L := by linarith
  have cp : 0 < C := by linarith
  have n4 : 1 ≤ N^4 := one_le_pow₀ (by linarith)
  have b : 625000*L ≤ β := le_trans
    (mul_le_mul_of_nonneg_right (show 625000 ≤ C*N^4 by nlinarith) l0.le) hb
  have bp : 0 < β := by linarith
  have bound : p ≤ Real.exp (-20*β) := by
    apply tail k C L β p hC' l0 bp cp hk0
    apply hbad.trans
    rw [Real.exp_le_exp, neg_mul, ← mul_neg]
    apply mul_le_mul_of_nonneg_left _ (sq_nonneg _)
    change e*N^4-4/5*β*(a/L) ≤ -(3*β/(C*L))
    have ep : 0 ≤ e := he
    have d : 3*β/(C*L) ≤ (4/5)*β*(a/L) - e*N^4 := by
      rw [le_sub_iff_add_le, ← mul_div_assoc, le_div_iff₀ l0, add_mul]
      rw [← le_sub_iff_add_le, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
      nlinarith only [mul_le_mul_of_nonneg_right hc (mul_nonneg bp.le l0.le),
        mul_le_mul_of_nonneg_right (show C*N^4*L ≤ β from hb) (mul_nonneg ep l0.le)]
    linarith
  have size : 1024*k^4 ≤ Real.exp (0.001*β) := by
    have h : (2:ℝ) ≤ Real.exp 1 := by linarith [Real.add_one_le_exp 1]
    have w : (2:ℝ)^80 ≤ Real.exp 80 := by
      convert pow_le_pow_left₀ (by norm_num) h 80 using 1
      rw [← Real.exp_natCast_mul]; norm_num
    have v : L^2 ≤ Real.exp (L+L) := by
      rw [Real.exp_add, sq]
      have m : L ≤ Real.exp L := by linarith [Real.add_one_le_exp L]
      exact mul_self_le_mul_self l0.le m
    have y : 1024*k^4 ≤ (2:ℝ)^80*L^2 := by
      have m : k^2 ≤ 10001^2*L := hk1
      nlinarith only [pow_le_pow_left₀ (sq_nonneg k) m 2, sq_nonneg L]
    apply y.trans
    apply (mul_le_mul w v (sq_nonneg L) (Real.exp_pos _).le).trans
    rw [← Real.exp_add, Real.exp_le_exp]; linarith
  have small : 12*p ≤ r := by
    have s : 96*k^2 ≤ Real.exp (0.001*β) := by
      have l1 : 1 ≤ k^2 := by change 100000000*L ≤ k^2 at hk0; linarith
      nlinarith [sq_nonneg (k^2-1)]
    have d := mul_le_mul s bound hp (Real.exp_pos _).le
    rw [← Real.exp_add] at d
    have x : Real.exp (0.001*β + -20*β) ≤ Real.exp (-(A-0.001)*β) := by
      rw [Real.exp_le_exp]; nlinarith
    apply le_of_mul_le_mul_left _ (show 0 < 8*k^2 by positivity)
    linarith
  exact floor A β k N σ r p hk hr hr' hp small hσ hgain size
end Wall
#print axioms Wall.tail
#print axioms Wall.floor
#print axioms Wall.growing
