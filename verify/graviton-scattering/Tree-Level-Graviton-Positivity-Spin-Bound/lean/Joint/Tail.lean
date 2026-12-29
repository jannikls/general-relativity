import Joint.Series
noncomputable section
namespace QG
open Finset MeasureTheory
set_option linter.concreteInstances false
set_option maxHeartbeats 1500000
namespace Series

theorem ord_first (L : ℝ) (n : ℕ) :
    ordered false L 0 (n+1) + ordered false L 0 n = jac L 0 (n+1) := by
  simp only [ordered,Bool.false_eq_true,↓reduceIte,Nat.zero_add,Nat.choose_zero_right,Nat.cast_one,mul_one]
  rw [sum_range_succ _ (n+1)]
  have he : (∑ k ∈ range (n+1), (-1:ℝ)^(n+1-k)*jac L 0 k) =
    -(∑ k ∈ range (n+1), (-1:ℝ)^(n-k)*jac L 0 k) := by
    rw [← sum_neg_distrib]
    apply sum_congr rfl
    intro k hk
    have := mem_range.mp hk
    rw [show n+1-k=n-k+1 by omega,pow_succ]
    ring
  rw [he,Nat.sub_self,pow_zero,one_mul]
  ring

theorem ord_second (L : ℝ) (n : ℕ) :
    ordered false L 1 (n+1) + ordered false L 1 n = -ordered false L 0 (n+1) := by
  simp only [ordered,Bool.false_eq_true,↓reduceIte,Nat.zero_add,Nat.choose_zero_right,Nat.cast_one,
    mul_one,Nat.choose_one_right]
  rw [sum_range_succ _ (n+1),sum_range_succ _ (n+1),add_right_comm,← sum_add_distrib,
    neg_add,←sum_neg_distrib]
  congr 1
  · apply sum_congr rfl
    intro k hk
    have := mem_range.mp hk
    rw [show 1+(n+1)-k=(n+1-k)+1 by omega,show 1+n-k=n+1-k by omega,pow_succ,Nat.cast_add,Nat.cast_one]
    ring
  · simp

theorem ord_transpose (L : ℝ) (j : ℕ) :
    ordered false L j 1 = (-1:ℝ)^(j+1)*(j+1) + (-1:ℝ)^j*L := by
  simp [ordered,jac,sum_range_succ, Nat.choose_succ_self_right]

def anti (L : ℝ) (n : ℕ) := ordered false L 1 n - ordered false L n 1

theorem anti_rec (L : ℝ) (n : ℕ) :
    anti L (n+2) + 2*anti L (n+1) + anti L n = -jac L 0 (n+2) := by
  have ht : ordered false L (n+2) 1 + 2*ordered false L (n+1) 1 + ordered false L n 1 = 0 := by
    rw [ord_transpose,ord_transpose,ord_transpose]
    simp only [pow_succ, Nat.cast_add,Nat.cast_one, Nat.cast_ofNat]
    ring
  unfold anti
  linarith only [ht,ord_second L n,ord_second L (n+1),ord_first L (n+1)]

theorem anti_eq (L : ℝ) (n : ℕ) :
    anti L (n+2) = -seq (fun i => A L (i+2)) n := by
  induction n using Nat.twoStepInduction with
  | zero =>
    norm_num [anti,ordered,seq,A,c,jac,sum_range_succ,prod_range_succ,Nat.factorial,Nat.choose]
    ring
  | one =>
    norm_num [anti,ordered,seq,A,c,jac,sum_range_succ,prod_range_succ,Nat.factorial,Nat.choose]
    ring
  | more n h1 h2 =>
    have h := anti_rec L (n+2)
    rw [double_shift] at h
    linarith only [h,h1,h2]
end Series

def bCoeff (j k : ℕ) : ℝ := (Nat.choose (j-4) k : ℝ) * Nat.choose (j+4+k) k

def aCoeff (j r : ℕ) : ℝ :=
  (Nat.choose (j/2) r : ℝ) * (∏ t ∈ range r, (2*(j:ℝ)+2+4*t)) / Nat.factorial r

def tailRow (n : ℕ) (a : Atom) : ℝ :=
  a.x ^ n * (if a.B then bCoeff a.J (n-1) - bCoeff a.J 1 else
    -(∑ k ∈ Finset.range (n-2), aCoeff a.J (k+2) * (Nat.choose k (n-k-3) : ℝ)))

theorem tail_eq_diff {n : ℕ} (hn : 3 ≤ n) {a : Atom} (ha : Admiss a) :
    tailRow n a = diff 1 (n-1) a.B (cas a.J) a.x := by
  unfold diff tailRow
  rw [show 1+(n-1)=n by omega]
  cases hb : a.B
  · have hj : a.J%2 = 0 := by simpa [hb] using ha.1
    simp only [Bool.false_eq_true,↓reduceIte]
    have he := Series.anti_eq (cas a.J) (n-3)
    rw [show n-3+2 = n-1 by omega] at he
    unfold Series.anti Series.seq at he
    rw [he,show n-3+1=n-2 by omega]
    congr 2
    apply sum_congr rfl
    intro k hk
    have := mem_range.mp hk
    dsimp only
    rw [Series.A_binomial hj,Series.c,ite_eq_left (show k ≤ n-3 by omega),
        show n-3-k=n-k-3 by omega]
    rfl
  · have hj : 4 ≤ a.J := by simpa [hb] using ha.1
    simp [ordered,bCoeff,jac_choose hj]

theorem Joint.tail [MeasurableSpace Atom] {μ : Measure Atom} {q h w : ℝ} {N n : ℕ}
    (H : Joint μ q h w N) (hn : 3 ≤ n) (hu : n ≤ N) : Mean μ (tailRow n) 0 := by
  have r := H.rows 1 (n-1) (by omega) (by omega) (by omega)
  have he : tailRow n =ᵐ[μ] row (diff 1 (n-1)) := H.support.mono fun _ ha => tail_eq_diff hn ha
  exact ⟨r.integrable.congr he.symm, (integral_congr_ae he).trans r.value⟩
end QG
