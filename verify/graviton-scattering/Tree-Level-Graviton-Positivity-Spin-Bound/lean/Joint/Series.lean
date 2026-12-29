import Joint.Angular
noncomputable section
namespace QG.Series
open Finset
set_option maxHeartbeats 2000000

def A (L : ℝ) (r : ℕ) :=
  (∏ i ∈ range r, (L - (2*i:ℝ)*(2*i+1))) / (Nat.factorial r : ℝ)^2

theorem Arec (L : ℝ) (r : ℕ) : A L (r+1)*((r:ℝ)+1)^2 =
    A L r * (L - (2*r:ℝ)*(2*r+1)) := by
  rw [A,A,prod_range_succ,Nat.factorial_succ]
  push_cast
  have hp := Nat.factorial_pos r
  field_simp

theorem A_binomial {j : ℕ} (hj : j%2 = 0) (r : ℕ) :
    A (cas j) r = (Nat.choose (j/2) r : ℝ) *
      (∏ t ∈ range r, (2*(j:ℝ)+2+4*t)) / Nat.factorial r := by
  induction r with
  | zero => simp [A]
  | succ r ih =>
    apply mul_right_cancel₀ (by positivity : ((r:ℝ)+1)^2 ≠ 0)
    rw [Arec, ih, prod_range_succ,Nat.factorial_succ]
    have he : ((j/2 : ℕ) : ℝ) = j/2 := by rw [eq_div_iff (by norm_num : (2:ℝ) ≠ 0)]; exact_mod_cast (show j/2*2=j by omega)
    have h := ch1 (j/2) r
    rw [he] at h
    have hp := Nat.factorial_pos r
    push_cast
    field_simp
    unfold cas
    linear_combination -(2*(j:ℝ)+2+4*r)*h

theorem A_nonneg {j : ℕ} (hj : j%2 = 0) (r : ℕ) : 0 ≤ A (cas j) r := by
  rw [A_binomial hj]
  exact div_nonneg (mul_nonneg (by positivity) (prod_nonneg fun _ _ => by positivity)) (by positivity)

def c (r n : ℕ) : ℝ := if r ≤ n then Nat.choose r (n-r) else 0
def seq (a : ℕ → ℝ) (n : ℕ) := ∑ r ∈ range (n+1), a r * c r n

theorem c0 (n : ℕ) : c 0 (n+1) = 0 := by simp [c,Nat.choose_eq_zero_of_lt]
theorem clast (n : ℕ) : c (n+1) n = 0 := by simp [c]

theorem pascal (r n : ℕ) : c (r+1) (n+2) = c r (n+1) + c r n := by
  by_cases h : r ≤ n
  · have hh : r+1 ≤ n+2 := by omega
    simp only [c,hh,h,show r ≤ n+1 by omega,↓reduceIte,
      show n+2-(r+1) = (n-r)+1 by omega,show n+1-r=n-r+1 by omega]
    rw [Nat.choose_succ_succ,Nat.cast_add,add_comm]
  · by_cases g : r=n+1
    · subst r; simp [c]
    · simp [c,show ¬r+1 ≤ n+2 by omega,show ¬r ≤ n+1 by omega,h]

theorem c_ode (r n : ℕ) :
    ((n:ℝ)+1)^2*c (r+1) (n+1) + n*((n:ℝ)+1)*c (r+1) n =
      ((r:ℝ)+1)^2*c r n + 2*((r:ℝ)+1)*(2*(r+1)+1)*c (r+1) n := by
  by_cases h : r ≤ n
  · obtain ⟨m,rfl⟩ := Nat.exists_eq_add_of_le h
    have he : c (r+1) (r+m+1) = ((r+1).choose m : ℝ) := by
      simp [c, show r+1 ≤ r+m+1 by omega]
    have hg : c (r+1) (r+m) * ((r:ℝ)+2-m) = ((r+1).choose m : ℝ) * m := by
      cases m with
      | zero => simp [c]
      | succ k =>
        have e : c (r+1) (r+(k+1)) = ((r+1).choose k : ℝ) := by
          simp [c,show r+1 ≤ r+(k+1) by omega,show r+(k+1)-(r+1)=k by omega]
        rw [e]
        have := ch1 (r+1) k
        push_cast at this ⊢
        linarith only [this]
    have hl := congrArg (Nat.cast : ℕ → ℝ) (Nat.choose_mul_succ_eq r m)
    have hu : ((r+1).choose m : ℝ) * ((r:ℝ)+1-m) = (r.choose m : ℝ) * (r+1) := by
      by_cases hm : m ≤ r+1
      · rw [Nat.cast_mul,Nat.cast_mul,Nat.cast_sub hm,Nat.cast_add,Nat.cast_one] at hl
        exact hl.symm
      · simp [Nat.choose_eq_zero_of_lt (by omega : r+1<m), Nat.choose_eq_zero_of_lt (by omega : r<m)]
    rw [he,show c r (r+m) = (r.choose m : ℝ) by simp [c]]
    push_cast
    linear_combination -(3*(r:ℝ)+3+m)*hg + ((r:ℝ)+1)*hu
  · simp [c,h,show ¬r+1 ≤ n+1 by omega,show ¬r+1 ≤ n by omega]

theorem seq_rec (L : ℝ) (n : ℕ) :
    seq (A L) (n+1) * ((n:ℝ)+1)^2 =
      seq (A L) n * (L - n*((n:ℝ)+1)) := by
  let G := fun r : ℕ => A L r * c r n * (2*r) * (2*r+1)
  have f (r : ℕ) : A L (r+1)*c (r+1) (n+1)*((n:ℝ)+1)^2 +
      A L (r+1)*c (r+1) n*(n*((n:ℝ)+1)) =
      A L r*c r n*L + (G (r+1)-G r) := by
    unfold G
    push_cast
    linear_combination A L (r+1) * c_ode r n + c r n * Arec L r
  have s := sum_congr (s₁ := range (n+1)) rfl (fun r _ => f r)
  rw [sum_add_distrib, sum_add_distrib,sum_range_sub,←sum_mul,←sum_mul,←sum_mul] at s
  unfold seq
  have z : A L 0 * c 0 (n+1) = 0 := by simp [c0]
  have ez : (∑ r ∈ range (n+1), A L (r+1)*c (r+1) n) =
      (∑ r ∈ range (n+1), A L r*c r n) - A L 0*c 0 n := by
    rw [eq_sub_iff_add_eq,← sum_range_succ' (fun r => A L r * c r n),sum_range_succ,clast,mul_zero,add_zero]
  have zm : A L 0 * c 0 n * (n*((n:ℝ)+1)) = 0 := by cases n <;> simp [c0]
  have g : G (n+1)-G 0 = 0 := by simp [G,clast]
  rw [sum_range_succ' (fun r => A L r * c r (n+1)),z,add_zero]
  rw [ez,g] at s
  linarith only [s,zm]

theorem angular (L : ℝ) (n : ℕ) : seq (A L) n = jac L 0 n := by
  induction n with
  | zero => simp [seq,A,c,jac]
  | succ n ih =>
    apply mul_right_cancel₀ (by positivity : ((n:ℝ)+1)^2 ≠ 0)
    rw [seq_rec,jac_rec,ih]
    simp

theorem shift (a : ℕ → ℝ) (n : ℕ) :
    seq a (n+2) = seq (fun i => a (i+1)) (n+1) + seq (fun i => a (i+1)) n := by
  unfold seq
  rw [sum_range_succ' (fun r => a r * c r (n+2)),c0,mul_zero,add_zero]
  simp_rw [pascal,mul_add]
  rw [sum_add_distrib,sum_range_succ (fun i => a (i+1)*c i n),clast,mul_zero,add_zero]

theorem double_shift (L : ℝ) (n : ℕ) :
    jac L 0 (n+4) = seq (fun i => A L (i+2)) (n+2) +
      2*seq (fun i => A L (i+2)) (n+1) + seq (fun i => A L (i+2)) n := by
  rw [← angular,shift _ (n+2),shift _ (n+1),shift (fun i => A L (i+1)) n]
  ring

end QG.Series
