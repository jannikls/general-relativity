import Mathlib
open Matrix Polynomial

namespace Audit
set_option maxHeartbeats 1200000

/- The list is highest coefficient first. This encoding avoids evaluating
   100-digit rational quotients when checking the degree of a pencil. -/
noncomputable def horner (a : ℤ) (l : List ℤ) : ℤ[X] :=
  l.foldl (fun p c => p * X + C c) (C a)

theorem horner_step (p : ℤ[X]) (c : ℤ) (hp : p ≠ 0) :
    (p * X + C c).natDegree = p.natDegree + 1 := by
  have hd : (p * X).natDegree = p.natDegree + 1 := by
    rw [natDegree_mul hp X_ne_zero, natDegree_X]
  rw [natDegree_add_eq_left_of_natDegree_lt (by simp [hd]), hd]

theorem horner_nonzero (p : ℤ[X]) (c : ℤ) (hp : p ≠ 0) : p * X + C c ≠ 0 := by
  intro h
  have := horner_step p c hp
  rw [h, natDegree_zero] at this
  omega

theorem fold_degree (l : List ℤ) (p : ℤ[X]) (hp : p ≠ 0) :
    (l.foldl (fun q c => q * X + C c) p).natDegree = p.natDegree + l.length := by
  induction l generalizing p with
  | nil => simp
  | cons a t ih =>
    rw [List.foldl_cons, ih _ (horner_nonzero _ a hp), horner_step _ _ hp, List.length_cons]
    omega

theorem horner_degree (a : ℤ) (l : List ℤ) (ha : a ≠ 0) :
    (horner a l).natDegree = l.length := by
  rw [horner, fold_degree _ _ (by simpa using ha), natDegree_C, zero_add]

theorem fold_nonzero (l : List ℤ) (p : ℤ[X]) (hp : p ≠ 0) :
    l.foldl (fun q c => q * X + C c) p ≠ 0 := by
  induction l generalizing p with
  | nil => exact hp
  | cons a t ih => exact ih _ (horner_nonzero _ _ hp)

theorem horner_comp_ne (a : ℤ) (l : List ℤ) (k : ℕ) (ha : a ≠ 0) (hk : k ≠ 0) :
    (horner a l).comp (X^k) ≠ 0 := by
  cases l with
  | nil => simp [horner, ha]
  | cons c t =>
    intro h
    have d := natDegree_comp (p := horner a (c::t)) (q := (X:ℤ[X])^k)
    rw [h, natDegree_zero, horner_degree _ _ ha, natDegree_X_pow] at d
    exact (Nat.mul_ne_zero (by simp) hk) d.symm

noncomputable def rayData (D k : ℕ) (a : ℤ) (l : List ℤ) :=
  ((X^(D*(D-1)) * (horner a l).comp (X^k) : ℤ[X]).natDegree) - 2*D

theorem count_rule (D k : ℕ) (a : ℤ) (l : List ℤ) (ha : a ≠ 0) (hk : k ≠ 0) :
    rayData D k a l = D*(D-1) + l.length*k - 2*D := by
  rw [rayData, natDegree_mul (pow_ne_zero _ X_ne_zero) (horner_comp_ne _ _ _ ha hk),
    natDegree_X_pow, natDegree_comp, horner_degree _ _ ha, natDegree_X_pow]

theorem gr_formula (D : ℤ) : D*(D-1)-2*D = D*(D-3) := by ring

theorem fourth_trace (D N : ℤ) (h : 2*N = D*(D-1)) :
    2*N + 2*(N-1) - 2*D = 2*D*(D-2)-2 := by nlinarith

theorem trace_saving (D : ℤ) : 2*D*(D-2)-2-D*(D-3) = (D+1)*(D-2) := by ring

theorem extra_data (D : ℤ) (hd : 4 ≤ D) : D*(D-3) < 2*D*(D-2)-2 := by nlinarith

theorem full_rank_wave (D : ℤ) : D*(D-3)+2*(D-2) = D*(D-1)-4 := by ring

theorem one_vs_two (D r : ℤ) (h : 0 < r) : D*(D-3) < D*(D-3)+2*r := by omega

theorem skew_limit (n m : ℕ) (h : 2*m ≤ n) : 2*m ≤ 2*(n/2) := by omega

theorem skew_even {ι : Type} [Fintype ι] [DecidableEq ι] (A B : Matrix ι ι ℚ)
    (s : Aᵀ = A) (v : Bᵀ = -B) (t : ℚ) :
    (A + t • B).det = (A - t • B).det := by
  rw [← det_transpose, transpose_add, transpose_smul, s, v, smul_neg, sub_eq_add_neg]

theorem odd_singular {ι : Type} [Fintype ι] [DecidableEq ι] (V : Matrix ι ι ℚ)
    (v : Vᵀ = -V) (o : Odd (Fintype.card ι)) : V.det = 0 := by
  have h := congrArg Matrix.det v
  rw [det_transpose, det_neg, o.neg_one_pow] at h
  linarith

theorem trace_kernel {ι : Type} [Fintype ι] [DecidableEq ι] (B : Matrix ι ι ℚ)
    (v : ι → ℚ) (hv : v ≠ 0) (h : B *ᵥ v = 0) : B.det = 0 :=
  Matrix.exists_mulVec_eq_zero_iff.mp ⟨v,hv,h⟩

theorem rank_update {ι : Type} [Fintype ι] [DecidableEq ι] (v w : ι → ℚ)
    (t : ℚ) : (1 + t • vecMulVec v w).det = 1 + t*(w ⬝ᵥ v) := by
  have e : t • vecMulVec v w = replicateCol Unit (t • v) * replicateRow Unit w := by
    ext i j
    simp [vecMulVec_apply, Matrix.mul_apply, mul_assoc]
  rw [e, det_one_add_replicateCol_mul_replicateRow, dotProduct_smul, smul_eq_mul]

theorem blind_update {ι : Type} [Fintype ι] [DecidableEq ι] (v w : ι → ℚ)
    (h : w ⬝ᵥ v = 0) (t : ℚ) : (1 + t • vecMulVec v w).det = 1 := by
  rw [rank_update, h, mul_zero, add_zero]

theorem visible_update {ι : Type} [Fintype ι] [DecidableEq ι] (v w : ι → ℚ)
    (h : w ⬝ᵥ v ≠ 0) : (1 + (-(w ⬝ᵥ v)⁻¹) • vecMulVec v w).det = 0 := by
  rw [rank_update, neg_mul, inv_mul_cancel₀ h, add_neg_cancel]

theorem rank_one_square {ι : Type} [Fintype ι] (v w : ι → ℚ) (h : w ⬝ᵥ v = 0) :
    vecMulVec v w * vecMulVec v w = 0 := by
  rw [vecMulVec_mul_vecMulVec,h]
  simp

theorem rank_two_cube {ι : Type} [Fintype ι] [DecidableEq ι] (v w f g : ι → ℚ)
    (a : f ⬝ᵥ v = 0) (b : f ⬝ᵥ w = 0) (c : g ⬝ᵥ v = 0) :
    (vecMulVec v g + vecMulVec w f)^3 = 0 := by
  rw [pow_succ, sq]
  simp only [add_mul, mul_add, vecMulVec_mul_vecMulVec, a,b,c]
  simp [a,b]

theorem coupled_block {m n : Type} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]
    (T : Matrix m n ℚ) (u : ℚ) :
    (fromBlocks (1 : Matrix n n ℚ) ((24*u) • Tᵀ) ((-12*u) • T) (1 : Matrix m m ℚ)).det =
    (1 + (288*u^2) • (T*Tᵀ)).det := by
  rw [det_fromBlocks_one₁₁, Matrix.smul_mul, Matrix.mul_smul, smul_smul,
    show (-12*u)*(24*u) = -(288*u^2) by ring, neg_smul, sub_neg_eq_add]

theorem gram_dual {m n : Type} [Fintype m] [Fintype n] [DecidableEq m] [DecidableEq n]
    (T : Matrix m n ℚ) (c : ℚ) :
    (1 + c • (T*Tᵀ)).det = (1 + c • (Tᵀ*T)).det := by
  rw [← Matrix.smul_mul, det_one_add_mul_comm, Matrix.mul_smul]

theorem trace_gram {m n : Type} [Fintype m] [Fintype n] (T : Matrix m n ℝ) :
    (T*Tᵀ).trace = ∑ i, ∑ j, (T i j)^2 := by
  simp [Matrix.trace, Matrix.mul_apply, sq]

theorem gram_detect {m n : Type} [Fintype m] [Fintype n] (T : Matrix m n ℝ)
    (h : (T*Tᵀ).trace = 0) : T = 0 := by
  rw [trace_gram] at h
  ext i j
  have r := (Finset.sum_eq_zero_iff_of_nonneg
    (fun i _ => Finset.sum_nonneg (fun j _ => sq_nonneg (T i j)))).mp h i (Finset.mem_univ _)
  have e := (Finset.sum_eq_zero_iff_of_nonneg (fun j _ => sq_nonneg (T i j))).mp r j (Finset.mem_univ _)
  simpa using e

theorem pure_longitudinal (b c s t z : ℚ) :
    (!![0,b,0; b,c,s; 0,-s,t] : Matrix (Fin 3) (Fin 3) ℚ).det =
    (!![0,b,0; b,c,z; 0,-z,t] : Matrix (Fin 3) (Fin 3) ℚ).det := by
  simp [Matrix.det_fin_three]

theorem effective_zero (a b : ℝ) : 288*(a+b/2)^2 = 0 ↔ b = -2*a := by
  constructor
  · intro h
    have q : (a+b/2)^2 = 0 := by linarith
    have r := pow_eq_zero_iff (by decide : 2 ≠ 0) |>.mp q
    linarith
  · intro h
    rw [h]
    ring

theorem lovelock_split (i j k l m r : ℚ) :
    (4*i-8*j+24*k+3*l-24*m+r) =
    4*(i-6*m+3*l/2)-8*(j-3*k+3*l/8)+r := by ring

theorem tilted_scaling (w a : ℚ) (h : w ≠ 0) :
    -(288:ℚ)*(a*w)^4/(-(w^2)) = 288*a^4*w^2 := by field_simp

theorem four_match (a b : ℚ) :
    288*(2*a^2+2*b^2) = 576*(a^2+b^2) := by ring

theorem two_only (b : ℚ) : 288*(b/2)^2 = 72*b^2 := by ring

theorem rank_sensitive (N r : ℕ) (s : ℝ) (q : Fin r → ℝ)
    (hn : ∀ i, q i ≠ 0) :
    ((X^N) * ∏ i, (C s * X^2 - C (q i) * X^4) : ℝ[X]).natDegree = N + 4*r := by
  have h : ∀ i, (C s * X^2 - C (q i) * X^4 : ℝ[X]).natDegree = 4 := by
    intro i
    have hh := hn i
    generalize q i = k at hh ⊢
    compute_degree!
  have nz : ∀ i, (C s * X^2 - C (q i) * X^4 : ℝ[X]) ≠ 0 := by
    intro i he
    have hi := h i
    rw [he, natDegree_zero] at hi
    omega
  rw [natDegree_mul (pow_ne_zero _ X_ne_zero) (Finset.prod_ne_zero_iff.mpr fun i _ => nz i),
    natDegree_X_pow, natDegree_prod _ _ (fun i _ => nz i), Finset.sum_congr rfl fun i _ => h i]
  simp [Nat.mul_comm]

end Audit
