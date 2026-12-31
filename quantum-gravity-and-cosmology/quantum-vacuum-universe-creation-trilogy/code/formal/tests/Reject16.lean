module
public import Wronskian

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

theorem reject16_calibrated (F : ℝ)
    (hF : F ∈ Icc (-(195634794739129/10^18)) (-(195634794739046/10^18))) :
    Calibration (F / (10^38)^2) := by
  constructor <;> linarith only [hF.1,hF.2]

theorem reject17_parameters (N A ε β : ℝ) (hn : 1 ≤ N) (ha : 1 ≤ A)
    (he : 0 < ε) (he' : ε ≤ 1) (hb : Calibration β) :
    0 < N ∧ 0 < A*β ∧ 0 < 4*ε*L^2 ∧
    (4*ε*L^2/N)*(1/10^80)^2 ≤ N*(A*β) ∧
    N*(A+β)*(4*ε*L^2/N) = A*ε*(4*β*L^2) := by
  obtain ⟨hl,lp,hh,_⟩ := scale β hb
  have n : 0 < N := by linarith
  have a : 0 < A := by linarith
  have b : 0 < β := by linarith
  have hK : 4*ε*L^2/N ≤ 10^72 := by
    apply (div_le_iff₀ n).mpr
    linarith only [hh,hn,mul_le_mul_of_nonneg_right he' (sq_nonneg L)]
  have hB := mul_le_mul_of_nonneg_right hn (mul_pos a b).le
  have hB' := mul_le_mul_of_nonneg_right ha b.le
  refine ⟨n,by positivity,by positivity,?_,by field_simp⟩
  linarith only [hB,hB',hl,hK]

theorem reject18_threshold (A ε β : ℝ) (ha : 1 ≤ A) (he : 0 < ε) (hb : Calibration β) :
    (A*ε ≤ 1172503/10^4 → 2 * √(A*ε*(4*β*L^2)) < 68417663936/10^14) ∧
    (A*ε ≤ 25098407/10^5 → 2 * √(A*ε*(4*β*L^2)) < 1/999) := by
  obtain ⟨hl,lp,_,_,hu⟩ := scale β hb
  have a : 0 < A := by linarith
  have b : 0 < β := by linarith
  constructor
  · intro h
    have le := mul_le_mul h hu (by positivity) (by norm_num)
    have h' : √(A*ε*(4*β*L^2)) < 68417663936/(2*10^14) := by
      apply (Real.sqrt_lt (by positivity) (by norm_num)).mpr
      exact le.trans_lt (by norm_num)
    linarith only [h']
  · intro h
    have le := mul_le_mul h hu (by positivity) (by norm_num)
    have h' : √(A*ε*(4*β*L^2)) < 1/1998 := by
      apply (Real.sqrt_lt (by positivity) (by norm_num)).mpr
      exact le.trans_lt (by norm_num)
    linarith only [h']

theorem reject19_threshold (A ε β : ℝ) (ha : 1 ≤ A) (he : 0 < ε) (hb : Calibration β) :
    (A*ε ≤ 1172502/10^4 → 2 * √(A*ε*(4*β*L^2)) < 68417663936/10^14) ∧
    (A*ε ≤ 25098408/10^5 → 2 * √(A*ε*(4*β*L^2)) < 1/999) := by
  obtain ⟨hl,lp,_,_,hu⟩ := scale β hb
  have a : 0 < A := by linarith
  have b : 0 < β := by linarith
  constructor
  · intro h
    have le := mul_le_mul h hu (by positivity) (by norm_num)
    have h' : √(A*ε*(4*β*L^2)) < 68417663936/(2*10^14) := by
      apply (Real.sqrt_lt (by positivity) (by norm_num)).mpr
      exact le.trans_lt (by norm_num)
    linarith only [h']
  · intro h
    have le := mul_le_mul h hu (by positivity) (by norm_num)
    have h' : √(A*ε*(4*β*L^2)) < 1/1998 := by
      apply (Real.sqrt_lt (by positivity) (by norm_num)).mpr
      exact le.trans_lt (by norm_num)
    linarith only [h']

theorem reject20_signed_all (N A ε β T : ℝ) (f E : ℝ → ℝ)
    (hn : 1 ≤ N) (ha : 1 ≤ A) (he : 0 < ε) (he' : ε ≤ 1) (hb : Calibration β)
    (hT : T ≤ 1) (hA : A*ε ≤ 1172503/10^4)
    (hc : ContinuousOn (fun t => f t - E t) (Icc 0 T))
    (hE : ∀ t ∈ Icc 0 T, 0 ≤ E t)
    (hf : Early (N*(A*β)) (4*ε*L^2/N) T f) :
    ∀ t ∈ Icc 0 T, (∫ x in (0 : ℝ)..t, f x - E x) < 68417663936 / 10^14 := by
  obtain ⟨n,ab,k,_,_⟩ := parameters N A ε β hn ha he he' hb
  have dom := domination _ _ _ _ (mul_pos n ab) (div_pos k n) hT hf
  have hs := (threshold A ε β ha he hb).1 hA
  rw [show A*ε*(4*β*L^2) = A*β*(4*ε*L^2) by ring] at hs
  intro t ht
  have hsub : Icc 0 t ⊆ Icc 0 T := Icc_subset_Icc le_rfl ht.2
  have hi := ContinuousOn.intervalIntegrable_of_Icc (μ := volume) ht.1 (hc.mono hsub)
  exact lt_trans (prefix_bound N (A*β) _ t _ n ab k ht.1 (ht.2.trans hT) hi
    (fun x hx => (sub_le_self _ (hE x (hsub hx))).trans (dom x (hsub hx)))) hs

theorem reject21_signed_all (N A ε β T : ℝ) (f E : ℝ → ℝ)
    (hn : 1 ≤ N) (ha : 1 ≤ A) (he : 0 < ε) (he' : ε ≤ 1) (hb : Calibration β)
    (hT : T ≤ 1) (hA : A*ε ≤ 1172502/10^4)
    (hc : ContinuousOn (fun t => f t - E t) (Icc 0 T))
    (hE : ∀ t ∈ Icc 0 T, 0 ≤ E t)
    (hf : Early (N*(A*β)) (4*ε*L^2/N) T f) :
    ∀ t ∈ Icc 0 T, (∫ x in (0 : ℝ)..t, f x - E x) < 6841766 / 10^14 := by
  obtain ⟨n,ab,k,_,_⟩ := parameters N A ε β hn ha he he' hb
  have dom := domination _ _ _ _ (mul_pos n ab) (div_pos k n) hT hf
  have hs := (threshold A ε β ha he hb).1 hA
  rw [show A*ε*(4*β*L^2) = A*β*(4*ε*L^2) by ring] at hs
  intro t ht
  have hsub : Icc 0 t ⊆ Icc 0 T := Icc_subset_Icc le_rfl ht.2
  have hi := ContinuousOn.intervalIntegrable_of_Icc (μ := volume) ht.1 (hc.mono hsub)
  exact lt_trans (prefix_bound N (A*β) _ t _ n ab k ht.1 (ht.2.trans hT) hi
    (fun x hx => (sub_le_self _ (hE x (hsub hx))).trans (dom x (hsub hx)))) hs

theorem reject22_G_deriv (B t : ℝ) (ht : t ≤ 1) : HasDerivAt (G B) (-g B t) t := by
  have hn : 0 < 1+c-t := by linarith only [ht,cpos]
  unfold G g
  convert ((((hasDerivAt_id' t).const_sub (1+c)).log hn.ne').const_mul (-(2*B))) using 1
  ring

theorem reject23_G_bound (B t : ℝ) (hb : 0 < B) (ht : t ≤ 1) : G B t - G B 0 ≤ 40*B := by
  have hx : 0 < 1+c-t := by linarith only [ht,cpos]
  have hc : 0 < 1+c := by linarith only [cpos]
  have hex : (27/10 : ℝ)^200 ≤ exp 200 := by
    have e := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 27/10)
      (by linarith only [exp_one_gt_d9] : (27/10:ℝ) ≤ exp 1) 200
    simpa using e.trans_eq (exp_natCast_mul 200 1).symm
  have h : log (1+c) - log (1+c-t) ≤ 200 := by
    rw [← log_div hc.ne' hx.ne', log_le_iff_le_exp (div_pos hc hx)]
    apply le_trans _ hex
    exact (div_le_div_of_nonneg_left hc.le cpos (by linarith : c ≤ 1+c-t)).trans
      (by norm_num [c])
  unfold G
  rw [sub_zero]
  linarith only [mul_le_mul_of_nonneg_right h hb.le]

end Polar
