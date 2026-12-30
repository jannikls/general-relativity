module
public import Coverage.Charts
public import Mathlib.Analysis.Complex.ExponentialBounds

/-! A rational test for the exponential cost of a weighted ordinary step.
The two inputs bound the growth rate and the ratio of extreme weights. -/
@[expose] public section
namespace Coverage

open Charts Set

structure Charge where
  rateNum : ℕ
  rateDen : ℕ
  ratioNum : ℕ
  ratioDen : ℕ
  shift : ℕ

def permits (q : Charge) (b : ℕ) : Bool := decide (
  0 < q.rateDen ∧ 0 < q.ratioDen ∧ q.shift ≤ b ∧
  q.ratioNum ≤ 2^q.shift*q.ratioDen ∧
  10000000000*q.rateNum ≤ 6931471803*(b-q.shift)*q.rateDen)

theorem permits_exp {q : Charge} {b : ℕ} (h : permits q b = true)
    {x y : ℝ} (hx : x ≤ q.rateNum/(q.rateDen:ℝ)) (hy : y ≤ q.ratioNum/(q.ratioDen:ℝ)) :
    y * Real.exp x ≤ (2:ℝ)^b := by
  obtain ⟨hd,hD,hs,hy',hx'⟩ := of_decide_eq_true h
  have h1 : y ≤ (2:ℝ)^q.shift :=
    hy.trans ((div_le_iff₀ (by positivity)).mpr (by exact_mod_cast hy'))
  have h2 : x ≤ ((b-q.shift:ℕ):ℝ) * Real.log 2 := by
    have hh : 10000000000*(q.rateNum:ℝ) ≤
        6931471803*((b-q.shift:ℕ):ℝ)*q.rateDen := by exact_mod_cast hx'
    apply hx.trans
    apply (div_le_iff₀ (by positivity)).mpr
    have hlog := Real.log_two_gt_d9.le
    linarith only [hh,mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left hlog (Nat.cast_nonneg (b-q.shift))) (Nat.cast_nonneg q.rateDen)]
  have he := mul_le_mul h1 (Real.exp_le_exp.mpr h2) (Real.exp_pos _).le (by positivity)
  rwa [Real.exp_natCast_mul,Real.exp_log (by norm_num : (0:ℝ) < 2),← pow_add,
       Nat.add_sub_of_le hs] at he

theorem charged_growth {ι E : Type*} [Fintype ι] [Nonempty ι]
    [NormedAddCommGroup E] [NormedSpace ℝ E] {g : Chart}
    {q : Charge} (ok : permits q g.b = true)
    {f d : ℝ → ι → E} {G : ι → ι → ℝ} {w : ι → ℝ}
    {L U b : ℝ} (hL : 0 < L) (hl : ∀ i, L ≤ w i) (hu : ∀ i, w i ≤ U)
    (hg : ∀ i j, 0 ≤ G i j) (hw : ∀ i, act G w i ≤ b * w i)
    (hf : ∀ i, ContinuousOn (fun x ↦ f x i) (Icc 0 1))
    (hd : ∀ x ∈ Ico (0:ℝ) 1, ∀ i, HasDerivAt (fun t ↦ f t i) (d x i) x)
    (ha : ∀ i, ‖f 0 i‖ ≤ 1) (hm : ∀ x ∈ Ico (0:ℝ) 1, ∀ i,
      ‖d x i‖ ≤ act G (fun j ↦ ‖f x j‖) i)
    (hx : b ≤ q.rateNum/(q.rateDen:ℝ)) (hy : U/L ≤ q.ratioNum/(q.ratioDen:ℝ)) :
    ∀ i, ‖f 1 i‖ ≤ (2:ℝ)^g.b :=
  fun i ↦ (weighted_growth hL hl hu hg hw hf hd ha hm i).trans (permits_exp ok hx hy)

end Coverage
